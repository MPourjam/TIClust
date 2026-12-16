# pylint: disable=missing-docstring,missing-class-docstring,missing-function-docstring
# pylint: disable=too-few-public-methods,no-method-argument,too-many-lines
# Description: This is a simple version of the TIC module.
import re
import tempfile
import shutil
import pathlib as pl
from logging import Logger
from os import cpu_count
from .logger import ticlust_logger
from collections import defaultdict, OrderedDict
from typing import List, Dict, Set, Tuple, Optional, Union
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
from .ticlust_helper.utils import system_sub
from .ticlust_helper.config import tic_configs

DEFAULT_THREADS = max(1, int((cpu_count() or 1) * 0.75))
# A rank filled in by TIClust while clustering, e.g. 'NA_phylum__Bacteria'
NA_FILLER_REGEX = re.compile(r"^NA_(?P<level>[A-Za-z]+)__.*$")
# SILVA >= 144 Kingdom names end in '-ati' (e.g. 'Bacillati', 'Pseudomonadati--other')
SILVA_KINGDOM_REGEX = re.compile(r"^[A-Za-z]+ati(?:--other)?$")
# Prefixes of the names TIClust makes up for unknown ranks
MADE_UP_PREFIX = {'family': 'FOTU', 'genus': 'GOTU', 'species': 'SOTU'}


def id_sort_key(seq_id: str) -> tuple:
    """
    Natural order of sequence IDs: numbers inside the ID are compared as numbers
    ('Zotu2' before 'Zotu10'). IDs that compare equal that way ('Zotu5', 'zotu5')
    are ordered by their full text, so the order is always complete.
    """
    seq_id = str(seq_id)
    parts = tuple(
        (0, int(part)) if part.isdigit() else (1, part.lower())
        for part in re.split(r"(\d+)", seq_id) if part
    )
    return parts, seq_id


def na_filler_to_placeholder(rank_value: str) -> str:
    """'NA_phylum__Bacteria' -> 'NA-Phylum'; any other value is returned unchanged."""
    match = NA_FILLER_REGEX.match(rank_value)
    return f"NA-{match.group('level').capitalize()}" if match else rank_value


class Taxonomy:
    """
    Taxonomy with 7 ranks: domain;phylum;class;order;family;genus;species
    (SILVA 138 and older). See Taxonomy8 for SILVA >= 144.
    """

    output_delimiter = '___'
    delimiter = ';'  # Default delimiter for taxonomy
    # TODO tax_tag could be defined at initialization level for more flexibility.
    # Add regex template and update the tax_regex to include the user-given tax_tag.
    tax_tag = 'tax='
    tax_regex = re.compile(r"(?P<tax_tag>tax=)(?P<tax>([^;]*;)*[^;]*;?)$", re.IGNORECASE)
    level_tax_map = [
        'domain',
        'phylum',
        'class',
        'order',
        'family',
        'genus',
        'species'
    ]
    complete_taxonomy_length = len(level_tax_map)
    # 'Incertae Sedis' (unplaced) is a valid rank when a known name follows it (see is_valid_rank)
    incertae_rgx = re.compile(r"incertae", re.IGNORECASE)
    invalid_tax_rgx = [
        re.compile(r"uncultured", re.IGNORECASE),
        re.compile(r"unclassified", re.IGNORECASE),
        re.compile(r"metagenome", re.IGNORECASE),
        re.compile(r"unidentified", re.IGNORECASE),
        re.compile(r"unknown", re.IGNORECASE),
        re.compile(r"unidentified", re.IGNORECASE),
        re.compile(r"unking", re.IGNORECASE),
        re.compile(r"unphyl", re.IGNORECASE),
        re.compile(r"unorder", re.IGNORECASE),
        re.compile(r"unclass", re.IGNORECASE),
        re.compile(r"unfamily", re.IGNORECASE),
        re.compile(r"ungenus", re.IGNORECASE),
        re.compile(r"unspec", re.IGNORECASE),
        incertae_rgx,
    ]
    # 'NA-Kingdom' is also how TIClust < 2.0 wrote an unknown Domain
    unknown_tax_reg = re.compile(
        r"NA-(Domain|Kingdom|Phylum|Class|Order|Family|Genus|Species|ZOTU)+",
        re.IGNORECASE
    )

    hypo_full_tax_list = [f"NA-{level.capitalize()}" for level in level_tax_map]

    def __init__(self, tax_str: str, delimiter: str = None):
        """
        self.__tax_str: is string representation of taxnomoy without implicit NA-levels and
        any invalid taxonomies from kingdom to farthest continuous known level.
        self.__full_tax: is the full taxonomy string with all levels and implicit NA-levels.

        NOTE: if a taxonomy has several invalid or missed levels between known levels, then
        these taxonomies are considered as invalid. We assume if at any level a taxonomy is
        known, its parents should also be known. Thus a taxonomy like
        tax=kingdom;phylum;unclass;unorder;;genus;species;
        should be considered as invalid and only longest continuous known taxonomy should be
        considered which is tax=kingdom;phylum;
        Exception: 'Incertae Sedis' followed by a known name is kept as a name
        (e.g. ...;Lachnospirales;Incertae Sedis;Blautia), see is_valid_rank.
        """
        self.delimiter = delimiter if delimiter else self.delimiter
        tax_reg_match = self.tax_regex.search(tax_str)
        # NOTE self.__tax_str is the cleaned original taxonomy string without implicit NA-levels.
        self.__tax_str = ''
        self.__full_tax = ''
        self.__orig_tax = ''
        if tax_reg_match:
            tax_str = tax_reg_match.group('tax')
            self.tax_tag = tax_reg_match.group('tax_tag') if tax_reg_match.group('tax_tag') else ''
            self.__orig_tax = tax_str
            self.full_tax = tax_str

    @property
    def full_tax(self) -> str:
        return self.delimiter.join(self.full_tax_list)

    @full_tax.setter
    def full_tax(self, full_tax: str, delimiter: str = None):
        # new full-level tax should not have any invalid taxonomies
        self.delimiter = delimiter if delimiter else self.delimiter
        full_tax_ = self.get_clean_taxonomy(full_tax, self.delimiter, force_full_path=True)
        tax_str_ = self.get_clean_taxonomy(full_tax, self.delimiter, force_full_path=False)
        self.__full_tax = full_tax_
        self.__tax_str = tax_str_

    @property
    def tax_str(self) -> str:
        return self.delimiter.join(self.tax_list)

    @tax_str.setter
    def tax_str(self, tax_str: str):
        self.__tax_str = self.get_clean_taxonomy(tax_str, self.delimiter, force_full_path=False)
        self.__full_tax = self.get_clean_taxonomy(tax_str, self.delimiter, force_full_path=True)

    @property
    def orig_tax(self) -> str:
        return self.__orig_tax

    @property
    def tax_list(self) -> List[str]:
        """
        It returns the taxonomy as a list of strings based on self.__tax_str.
        NOTE self.__tax_str is the cleaned original taxonomy string without implicit NA-levels.
        NOTE if there is not valid taxonomy, self.tax_list[0] is ''
        """
        return self._get_tax_list(self.delimiter)

    @property
    def full_tax_list(self) -> List[str]:
        """
        It returns the full taxonomy as a list of strings based on self.__full_tax.
        NOTE self.__full_tax is the full taxonomy string with all levels and implicit NA-levels.
        """
        return self._get_tax_list(self.delimiter, full_level=True)

    def _get_tax_list(self, delimiter: str = None, full_level: bool = False) -> List[str]:
        delimiter = delimiter if delimiter else self.delimiter
        # Any taxonomy with more than complete_taxonomy_length levels is truncated
        if full_level:
            return self.__full_tax.split(delimiter)[:self.complete_taxonomy_length]

        return self.__tax_str.split(delimiter)[:self.complete_taxonomy_length]

    @classmethod
    def get_clean_taxonomy(
            cls,
            tax_str: str,
            delimiter: str = None,
            force_full_path: bool = False) -> str:
        delimiter = delimiter if delimiter else cls.delimiter
        clean_full_path = cls.hypo_full_tax_list.copy()
        tax_list_ = tax_str.split(delimiter)
        for ind, _ in enumerate(clean_full_path):
            if cls.is_valid_rank(tax_list_, ind):
                clean_full_path[ind] = tax_list_[ind]

        clean_longest_continuous_path = []
        for hypo_tax in clean_full_path:
            if cls.unknown_tax_reg.match(hypo_tax):
                break
            clean_longest_continuous_path.append(hypo_tax)
        if not force_full_path:
            return delimiter.join(clean_longest_continuous_path)

        return delimiter.join(clean_full_path)

    @classmethod
    def is_valid_name(cls, name: str) -> bool:
        """
        A rank value is a usable name unless it is empty, matches one of the
        invalid patterns (e.g. 'uncultured') or is a placeholder like 'NA-Phylum'.
        """
        if not name:
            return False
        if any(invalid_tax.search(name) for invalid_tax in cls.invalid_tax_rgx):
            return False
        return not cls.unknown_tax_reg.match(name)

    @classmethod
    def is_valid_rank(cls, ranks: List[str], ind: int) -> bool:
        """
        Like is_valid_name for ranks[ind], but an 'Incertae Sedis' rank counts as a name when the
        next rank that is not 'Incertae Sedis' is a valid name: in
        'Bacteria;Bacillota;Clostridia;Lachnospirales;Incertae Sedis;Blautia' the genus is kept.
        As the last known rank it stays unknown, so TIC clusters that rank as usual.
        """
        ranks = ranks[:cls.complete_taxonomy_length]
        name = ranks[ind] if ind < len(ranks) else ''
        if cls.is_valid_name(name):
            return True
        if not cls.incertae_rgx.search(name):
            return False
        nxt = ind + 1
        while nxt < len(ranks) and cls.incertae_rgx.search(ranks[nxt]):
            nxt += 1
        return nxt < len(ranks) and cls.is_valid_name(ranks[nxt])

    def _rank(self, level: str) -> str:
        return self.full_tax_list[self.level_tax_map.index(level)]

    @property
    def domain(self):
        return self._rank('domain')

    @property
    def phylum(self):
        return self._rank('phylum')

    @property
    def class_(self):
        return self._rank('class')

    @property
    def order(self):
        return self._rank('order')

    @property
    def family(self):
        return self._rank('family')

    @property
    def genus(self):
        return self._rank('genus')

    @property
    def species(self):
        return self._rank('species')

    def full_level(self, level: str) -> str:
        """
        The name at `level` in the full path, also after an unknown rank, e.g. 'SOTU3' in
        'Bacteria;NA-Phylum;NA-Class;NA-Order;FOTU1;GOTU2;SOTU3' (TIClust's output style);
        '' if that rank is unknown. get_level() instead stops at the first unknown rank.
        """
        full_path = self.full_tax_list
        level_ind = self.level_tax_map.index(level)
        name = full_path[level_ind] if level_ind < len(full_path) else ''
        # the full path is already cleaned: every rank is a kept name or an NA- placeholder
        return name if name and not self.unknown_tax_reg.match(name) else ''

    def get_level(self, level: str) -> str:
        tax_level_ind = self.level_tax_map.index(level)
        # if taxonomy is empty, self.tax_list[0] is ''
        if len(self.tax_list) > tax_level_ind and self.tax_list[0]:
            return self.tax_list[tax_level_ind]
        return f"NA-{str(level).capitalize()}"

    def set_level(self, level: str, value: str):
        # NOTE This is not consistent with the rest of the code
        # It is setting self.__tax_str with NA-levels which is not
        # supposed throughout the code.
        try:
            tax_level_ind = self.level_tax_map.index(level)
        except IndexError as ind_exc:
            raise IndexError(
                f'{ind_exc}: Taxonomy level {level} is not available for {self.__tax_str}'
            ) from ind_exc
        except Exception as e:
            raise e
        cur_tax_list = self.full_tax_list
        cur_tax_list[tax_level_ind] = value
        self.full_tax = self.delimiter.join(cur_tax_list)

    def is_known_upto(self, level: str) -> bool:
        """
        It gets the level and checks if the taxonomy is known up to the given level.
        """
        tax_level_ind = self.level_tax_map.index(level)
        return len(self.tax_list) > tax_level_ind and self.tax_list[0]

    def get_tax_upto(
            self,
            level: str,
            only_knowns: bool = False,
            top_down: bool = True,
            ret_type: str = 'Taxonomy') -> Union['Taxonomy', str]:
        """
        It returns taxonomy up to the given level.
            e.g: Kingdom;Phylum;Class;Order;Family;Genus;Species;ZOTU

        :param level: The taxonomy level up to which the taxonomy is needed.
        :param only_knowns: If True, only known taxonomies will be returned.
        :param top_down: If True, the taxonomy will be returned from Kingdom to ZOTU.
        """
        tax_lv_ind = self.level_tax_map.index(level)
        sliced_tax = []
        tax_range = range(tax_lv_ind + 1)
        if not top_down:
            tax_range = range(-1, tax_lv_ind - self.complete_taxonomy_length - 1, -1)
        for lev in tax_range:
            cur_level = self.level_tax_map[lev]
            cur_level = self.get_level(cur_level)
            if not only_knowns:
                sliced_tax.append(cur_level)
            elif only_knowns:
                unknown_tax_match = self.unknown_tax_reg.match(cur_level)
                if not unknown_tax_match:
                    sliced_tax.append(cur_level)
                else:
                    break
            elif not cur_level:
                raise ValueError(
                    f"Taxonomy level {cur_level} is not available for {self.__tax_str}"
                )
        tax_ = ""

        if top_down:
            tax_ += self.delimiter.join(sliced_tax)
        else:
            tax_ += self.delimiter.join(sliced_tax[::-1])
        if ret_type == 'Taxonomy':
            # NOTE tax_ is a string without tax_tag. Thus we add tax_tag to it.
            return type(self)("tax=" + tax_)
        if ret_type == 'str':
            return tax_
        raise ValueError(f"Invalid return type {ret_type}")

    def _is_tax_complete(self) -> bool:
        # When 'ToBeDone' is in the taxonomy, it is not complete and set for completion by TIC
        to_be_done = any(True for tax in self.full_tax_list if 'NA-' in tax)
        complete_tax_levels = len(self.tax_list) == self.complete_taxonomy_length
        return complete_tax_levels and not to_be_done

    @property
    def last_known_level(self) -> str:
        known_tax = self.get_tax_upto('species', only_knowns=True)
        # NOTE if the known taxonomy is continuous, the last known level is the last level.
        # Otherwise it is the level before the first unknown level.
        known_tax_levels = known_tax.tax_list
        if len(known_tax_levels) > 0 and known_tax_levels[0]:
            return self.level_tax_map[len(known_tax_levels) - 1]
        return ''

    @property
    def last_known_tax(self) -> str:
        known_tax = self.get_tax_upto('species', only_knowns=True)
        return known_tax.get_level(self.last_known_level)

    def __repr__(self):
        return f'<{self.__class__.__name__}>{self.tax_str}'

    def __str__(self):
        if self.domain.lower() == 'bacteria'.lower():
            tax_str_ = f'{self.tax_tag}{self.tax_str}'
        elif self.tax_str == '':
            tax_str_ = ''
        else:
            tax_str_ = f'{self.tax_tag}{self.orig_tax}'
        return tax_str_

    def __hash__(self):
        # case-insensitive, like __eq__
        return hash(self.tax_str.lower())

    def __bool__(self):
        return bool(self.tax_str)

    def __eq__(self, other):
        # NOTE taxonomy should not be case-sensitive
        tax_str_eq = self.tax_str.lower() == other.tax_str.lower()
        return tax_str_eq


class Taxonomy8(Taxonomy):
    """
    Taxonomy with 8 ranks, as SILVA >= 144 writes it:
    domain;kingdom;phylum;class;order;family;genus;species
    """

    level_tax_map = [
        'domain',
        'kingdom',
        'phylum',
        'class',
        'order',
        'family',
        'genus',
        'species'
    ]
    complete_taxonomy_length = len(level_tax_map)
    hypo_full_tax_list = [f"NA-{level.capitalize()}" for level in level_tax_map]

    @property
    def kingdom(self):
        return self._rank('kingdom')


class SeqID:

    seq_id_regex = re.compile(r"^>(?P<seq_id>[^\s;]+)", re.IGNORECASE)

    def __init__(self, header: str):
        seq_id_match = self.seq_id_regex.match(header)
        if not seq_id_match:
            raise ValueError(f"Incorrect header format for {seq_id_match}")
        self.id_str = str(seq_id_match.group('seq_id'))

    def __repr__(self):
        return f">{self.id_str}"

    def __str__(self):
        return f"{self.id_str}"

    def __eq__(self, other):
        return str(self.id_str) == str(other)

    def __hash__(self):
        return hash(self.id_str)


class SeqHeader:

    header_regex = re.compile(r"^>.*$", re.IGNORECASE)

    def __init__(self, header: str, tax_cls: type = Taxonomy):
        if not self.header_regex.match(header):
            raise ValueError(f"Incorrect header format for {header}")
        self.seq_id = SeqID(header)
        self.taxonomy = tax_cls(header)
        self.orig_header = header

    @property
    def header(self) -> str:
        seq_header = '>' + str(self.seq_id)
        seq_header += ' ' + str(self.taxonomy)
        return seq_header

    def __repr__(self):
        return self.header

    def __str__(self):
        return self.__repr__()

    def __hash__(self):
        return hash(self.header)

    def __eq__(self, other):
        return self.orig_header == other.orig_header


class Sequence:

    seq_header_regex = re.compile(r"^>")
    # NOTE in some SILVA entries there are 'K' 'M', and 'N' characters in the sequence
    seq_content_regex = re.compile(r"^[A-Z]+$", re.IGNORECASE)

    def __init__(self, header: str, sequence: str, tax_cls: type = Taxonomy):
        self.header = SeqHeader(header, tax_cls)
        self.sequence = sequence
        if not self.is_sequence_correct():
            raise ValueError(f"Incorrect sequence format for \n{self.header}\n{self.sequence}\n")

    def is_header_correct(self, header_regex: re.Pattern = None) -> bool:
        header_regex_to_check = header_regex if header_regex else self.seq_header_regex
        return bool(header_regex_to_check.match(str(self.header)))

    def is_sequence_correct(self) -> bool:
        return bool(self.seq_content_regex.match(self.sequence))

    def get_tax_seq_map(self) -> Dict[Taxonomy, 'Sequence']:
        return {self.header.taxonomy: self}

    def __hash__(self):
        return hash((str(self.header.orig_header), self.sequence.lower()))

    def __repr__(self):
        return f">{self.header.seq_id} {self.sequence[:7]}...{self.sequence[-7:]}"

    def __str__(self):
        return f"{self.header}\n{self.sequence}"

    def __eq__(self, other):
        return self.__hash__() == other.__hash__()


class SequenceCluster:
    """
    Collection of sequences with the same taxonomy.
    """
    __centroid: Optional[Sequence] = None
    __sequences: List[Sequence] = []
    homogenous_tax_group: bool = True
    homogeneity_level: str = 'species'

    @property
    def tax_cls(self) -> type:
        """The taxonomy class (7 or 8 ranks) of the sequences in the group."""
        return type(self.sequences[0].header.taxonomy) if self.sequences else Taxonomy

    @property
    def tax_levels(self) -> List[str]:
        return self.tax_cls.level_tax_map

    def __init__(
            self,
            sequences: List[Sequence],
            centroid: Sequence = None,
            homogeneity_level: str = 'species',
            force_homogeneity: bool = True):
        self.force_homogeneity = force_homogeneity
        self.homogeneity_level = homogeneity_level
        will_be_homogenous = self.__class__.is_homogenous_group(sequences, self.homogeneity_level)
        if self.force_homogeneity and not will_be_homogenous:
            raise ValueError("Forcing homogeneity but the sequences are not homogenous.")
        self.homogenous_tax_group = will_be_homogenous
        self.__sequences = sequences
        if not centroid and will_be_homogenous:
            self.__centroid = sequences[0]
        else:
            self.__centroid = centroid

    @property
    def sequences(self) -> List[Sequence]:
        return self.__sequences

    @sequences.setter
    def sequences(self, sequences: List[Sequence], centroid: Sequence = None):
        will_be_homogenous = self.__class__.is_homogenous_group(
            sequences, self.homogeneity_level
        )
        if self.force_homogeneity and not will_be_homogenous:
            raise ValueError("All sequences should have the same taxonomy.")
        self.homogenous_tax_group = will_be_homogenous
        self.__sequences = sequences
        self.centroid = centroid

    @property
    def centroid(self) -> Sequence:
        return self.__centroid

    @centroid.setter
    def centroid(self, centroid: Sequence):
        self.__set_centroid(centroid)

    def __set_centroid(self, centroid: Sequence):
        if centroid not in self.sequences:
            # if centroid is None then we do not end up here as None is element of all lists
            raise ValueError("The centroid should be one of the sequences in the group.")
        self.__centroid = centroid

    @property
    def taxas(self) -> List[Taxonomy]:
        return [seq.header.taxonomy for seq in self.sequences]

    @property
    def closest_common_ancestor(self) -> Taxonomy:
        """
        It returns the common ancestor of the sequences' taxonomies in the group.
        """
        return self.get_closest_common_ancestor()

    def get_closest_common_ancestor(self) -> Taxonomy:
        """
        It returns the closest common ancestor of the sequences' taxonomies in the group.
        # NOTE what if the sequences have different taxonomies even from kingdom level?
        # TIC does not work with non-bacterial sequences.
        """
        common_ancestor = []
        for tax_level in self.tax_levels:
            taxs_list = [
                seq.header.taxonomy.get_tax_upto(tax_level, only_knowns=True, ret_type='str')
                # if tax_level='Bacteria' and is unknown, we get ''
                for seq in self.sequences if seq.header.taxonomy.is_known_upto('domain')
            ]
            if len(set(taxs_list)) == 1:
                common_ancestor = taxs_list[0]
            else:
                break
        return self.tax_cls('tax=' + common_ancestor)

    @property
    def tax(self) -> Taxonomy:
        is_homogenous_group = self.__class__.is_homogenous_group(
            self.sequences,
            upto_level=self.homogeneity_level
        )
        tax_ = self.tax_cls('tax=')
        if len(self.sequences) == 0:
            return tax_
        if is_homogenous_group:
            tax_ = self.sequences[0].header.taxonomy.get_tax_upto('species', only_knowns=True)
        elif not is_homogenous_group:
            tax_ = self.closest_common_ancestor
        return tax_

    def add_sequence(self, sequence: Sequence):
        """
        It checks if the given sequence has the same taxonomy as the other members of the group.
        """
        will_be_homogenous = self.__class__.is_homogenous_group(
            [sequence] + self.sequences,
            upto_level=self.homogeneity_level
        )
        if self.force_homogeneity and not will_be_homogenous:
            raise ValueError(
                "The sequence does not have the same taxonomy as the other members of the group."
            )
        self.homogenous_tax_group = will_be_homogenous
        self.__sequences.append(sequence)
        self.__centroid = None

    @property
    def cluster_size(self) -> int:
        return len(self.sequences)

    def __str__(self):
        return f"<{self.__class__.__name__}>{self.tax}|size={len(self.sequences)}"

    def __repr__(self):
        return self.__str__()

    @staticmethod
    def is_homogenous_group(sequences: List[Sequence], upto_level: str = "species") -> bool:
        """
        It checks if all sequences in the group have the same taxonomy up to the given level.

        :param sequences: The list of sequences to be checked.
        :param upto_level: The taxonomy level up to which the taxonomy should be checked.
            default: species
        """
        taxs_list = [
            str(seq.header.taxonomy.get_tax_upto(upto_level))
            for seq in sequences if seq.header.taxonomy
        ]
        taxs_set = set(taxs_list)
        return len(taxs_set) == 1

    def set_level(self, level: str, value: str):
        # NOTE taxonomy.set_level is not logically consistent with the rest of the code
        if len(self.sequences) == 0:
            print("No sequences in the group.")
        for seq in self.sequences:
            seq.header.taxonomy.set_level(level, value)

    def get_tax_upto(self, level: str, only_knowns: bool = False, top_down: bool = True) -> str:
        if len(self.sequences) == 0:
            return ''
        return self.sequences[0].header.taxonomy.get_tax_upto(level, only_knowns, top_down)

    @property
    def min_len(self) -> int:
        return min(len(seq.sequence) for seq in self.sequences)

    @property
    def max_len(self) -> int:
        return max(len(seq.sequence) for seq in self.sequences)

    def __hash__(self):
        return hash([seq.__hash__ for seq in self.sequences])

    def __eq__(self, other):
        return self.__hash__() == other.__hash__()

    def __len__(self):
        return len(self.sequences)

    def __iter__(self):
        # iter over sequences. First sequence is the centroid.
        yield from self.sequences

    def __bool__(self):
        return bool(self.sequences)

    def write_to_fasta(self, output_file_path: pl.Path, mode: str = 'w'):
        with open(output_file_path, mode, encoding='utf-8') as fasta:
            if self.centroid:
                fasta.write(f"{str(self.centroid)}\n")
            for seq in self.sequences:
                if seq == self.centroid:
                    continue
                fasta.write(str(seq) + '\n')


class SpeciesCluster(SequenceCluster):

    def __init__(self, sequences: List[Sequence], centroid: Sequence = None):
        if not self.is_homogenous_group(sequences, upto_level='species'):
            raise ValueError(
                "All sequences should have the same taxonomy up to species level."
            )
        super().__init__(
            sequences,
            centroid,
            force_homogeneity=True,
            homogeneity_level='species'
        )


class GenusCluster(SequenceCluster):

    def __init__(self, sequences: List[Sequence], centroid: Sequence = None):
        if not self.is_homogenous_group(sequences, upto_level='genus'):
            raise ValueError(
                "All sequences should have the same taxonomy up to genus level."
            )
        super().__init__(
            sequences,
            centroid,
            force_homogeneity=True,
            homogeneity_level='genus'
        )


class FamilyCluster(SequenceCluster):

    def __init__(self, sequences: List[Sequence], centroid: Sequence = None):
        if not self.is_homogenous_group(sequences, upto_level='family'):
            raise ValueError(
                "All sequences should have the same taxonomy up to genus level."
            )
        super().__init__(
            sequences,
            centroid,
            force_homogeneity=True,
            homogeneity_level='family'
        )


class OrderCluster(SequenceCluster):

    def __init__(self, sequences: List[Sequence], centroid: Sequence = None):
        if not self.is_homogenous_group(sequences, upto_level='order'):
            raise ValueError(
                "All sequences should have the same taxonomy up to genus level."
            )
        super().__init__(
            sequences,
            centroid,
            force_homogeneity=True,
            homogeneity_level='order'
        )


class ClassCluster(SequenceCluster):

    def __init__(self, sequences: List[Sequence], centroid: Sequence = None):
        if not self.is_homogenous_group(sequences, upto_level='class'):
            raise ValueError(
                "All sequences should have the same taxonomy up to genus level."
            )
        super().__init__(
            sequences,
            centroid,
            force_homogeneity=True,
            homogeneity_level='class'
        )


class PhylumCluster(SequenceCluster):

    def __init__(self, sequences: List[Sequence], centroid: Sequence = None):
        if not self.is_homogenous_group(sequences, upto_level='phylum'):
            raise ValueError(
                "All sequences should have the same taxonomy up to genus level."
            )
        super().__init__(
            sequences,
            centroid,
            force_homogeneity=True,
            homogeneity_level='phylum'
        )


class DomainCluster(SequenceCluster):

    def __init__(self, sequences: List[Sequence], centroid: Sequence = None):
        if not self.is_homogenous_group(sequences, upto_level='domain'):
            raise ValueError(
                "All sequences should have the same taxonomy up to domain level."
            )
        super().__init__(
            sequences,
            centroid,
            force_homogeneity=True,
            homogeneity_level='domain'
        )


class FastaFile:

    # TODO: If there are sequences with duplicate SeqHeaders, but with different sequences,
    # some methods return inconsistent results (espesially filtering methods). We rely for now
    # on the fact that SeqHeaders are unique in the fasta file.

    def __init__(self, fasta_file_path: pl.Path, tax_cls: type = Taxonomy):
        self.fasta_file_path = pl.Path(fasta_file_path).absolute()
        # Taxonomy (7 ranks) or Taxonomy8 (8 ranks, SILVA >= 144)
        self.tax_cls = tax_cls

    def get_hash_table(self) -> Dict[int, str]:
        # NOTE suprisingly, this does not help reduce memory footprint
        # as compared to get_sequences()
        hash_table = {}
        with open(self.fasta_file_path, 'r', encoding='utf-8') as fasta:
            curr_line = fasta.readline().strip()
            seq_str = ''
            seq_header = ''
            header_no = 0
            while curr_line:
                if curr_line.startswith('>'):
                    if seq_str:
                        seq_obj = Sequence(seq_header, seq_str, self.tax_cls)
                        seq_obj_hash = hash(seq_obj)
                        hash_table[seq_obj_hash] = seq_obj.header
                        seq_str = ''
                    seq_header = curr_line
                    header_no += 1
                else:
                    seq_str += curr_line
                curr_line = fasta.readline().strip()
            if seq_str:
                seq_obj = Sequence(seq_header, seq_str, self.tax_cls)
                seq_obj_hash = hash(seq_obj)
                hash_table[seq_obj_hash] = seq_obj.header
        return hash_table

    def get_seq_headers(self) -> List[SeqHeader]:
        headers = []
        with open(self.fasta_file_path, 'r', encoding='utf-8') as fasta:
            curr_line = fasta.readline().strip()
            while curr_line:
                if curr_line.startswith('>'):
                    headers.append(SeqHeader(curr_line, self.tax_cls))
                curr_line = fasta.readline().strip()
        return headers

    def get_sequences(self) -> List[Sequence]:
        """
        It parses pairs of lines in the fasta file and returns a list of sequence objects.
        """
        sequences = []
        with open(self.fasta_file_path, 'r', encoding='utf-8') as fasta:
            curr_line = fasta.readline().strip()
            seq_str = ''
            seq_header = ''
            while curr_line:
                if curr_line.startswith('>'):
                    if seq_str:
                        seq_obj = Sequence(seq_header, seq_str, self.tax_cls)
                        sequences.append(seq_obj)
                        seq_str = ''
                    seq_header = curr_line
                else:
                    seq_str += curr_line
                curr_line = fasta.readline().strip()
            if seq_str:
                seq_obj = Sequence(seq_header, seq_str, self.tax_cls)
                sequences.append(seq_obj)
        return sequences

    def filter_seq_by_hash(self, hash_list: List[int]) -> List[Sequence]:
        """
        It returns a list of sequence objects whose hash values are in the hash_list.
        """
        sequences = []
        with open(self.fasta_file_path, 'r', encoding='utf-8') as fasta:
            curr_line = fasta.readline().strip()
            seq_str = ''
            seq_header = ''
            while curr_line:
                if curr_line.startswith('>'):
                    if seq_str:
                        seq_obj = Sequence(seq_header, seq_str, self.tax_cls)
                        seq_obj_hash = hash(seq_obj)
                        if seq_obj_hash in hash_list:
                            sequences.append(seq_obj)
                        seq_str = ''
                    seq_header = curr_line
                else:
                    seq_str += curr_line
                curr_line = fasta.readline().strip()
            if seq_str:
                seq_obj = Sequence(seq_header, seq_str, self.tax_cls)
                seq_obj_hash = hash(seq_obj)
                if seq_obj_hash in hash_list:
                    sequences.append(seq_obj)
        return sequences

    def write_to_fasta_file(
            self,
            output_file_path: pl.Path = None,
            sequences: List[Sequence] = None,
            mode: str = 'w'):
        if not output_file_path:
            output_file_path = self.fasta_file_path
        with open(output_file_path, mode, encoding='utf-8') as fasta:
            for seq in sequences:
                fasta.write(str(seq) + '\n')

    def get_seq_by_seq_id(self, seq_ids_list: list = []) -> List[Sequence]:
        output_list = []
        if not seq_ids_list:
            return output_list
        with open(self.fasta_file_path, 'r', encoding='utf-8') as fasta_fio:
            curr_line = fasta_fio.readline().strip()
            seq_str = ''
            seq_header = ''
            while curr_line:
                if curr_line.startswith('>'):
                    if seq_str:
                        seq_obj = Sequence(seq_header, seq_str, self.tax_cls)
                        if str(seq_obj.header.seq_id) in seq_ids_list:
                            output_list.append(seq_obj)
                        seq_str = ''
                    seq_header = curr_line
                else:
                    seq_str += curr_line
                curr_line = fasta_fio.readline().strip()
            if seq_str:
                seq_obj = Sequence(seq_header, seq_str, self.tax_cls)
                if str(seq_obj.header.seq_id) in seq_ids_list:
                    output_list.append(seq_obj)

        return output_list

    def get_seq_ids(self) -> List[str]:
        seq_ids = []
        with open(self.fasta_file_path, 'r', encoding='utf-8') as fasta:
            curr_line = fasta.readline().strip()
            while curr_line:
                if curr_line.startswith('>'):
                    seq_id = SeqID(curr_line)
                    seq_ids.append(str(seq_id))
                curr_line = fasta.readline().strip()
        return seq_ids

    def get_seq_count(self) -> int:
        """
        It returns the number of sequences in the fasta file.
        """
        seq_count = 0
        with open(self.fasta_file_path, 'r', encoding='utf-8') as fasta:
            curr_line = fasta.readline().strip()
            while curr_line:
                if curr_line.startswith('>'):
                    seq_count += 1
                curr_line = fasta.readline().strip()
        return seq_count


class TaxedFastaFile(FastaFile):

    @property
    def tax_obj_list(self) -> List[Taxonomy]:
        return self.__get_seq_taxonomies(uniq=False)

    @property
    def tax_obj_set(self) -> Set[Taxonomy]:
        return self.__get_seq_taxonomies(uniq=True)

    def __get_seq_taxonomies(self, uniq=True) -> List[Taxonomy]:
        headers = self.get_seq_headers()
        # NOTE we might need to omit the check for tax as sequences without
        # taxnomoies are planned to be written to output file untouched
        taxonomies = []
        for header in headers:
            tax = header.taxonomy
            taxonomies.append(tax)
        if uniq:
            return set(taxonomies)
        return taxonomies

    def filter_seq_by_tax(self, taxonomy: Taxonomy) -> List[Sequence]:
        sequences = []
        ticlust_logger.debug("Filtering sequences by %s", taxonomy)
        with open(self.fasta_file_path, 'r', encoding='utf-8') as fasta:
            curr_line = fasta.readline().strip()
            seq_str = ''
            seq_header = ''
            while curr_line:
                if curr_line.startswith('>'):
                    if seq_str:
                        seq_obj = Sequence(seq_header, seq_str, self.tax_cls)
                        if seq_obj.header.taxonomy == taxonomy:
                            sequences.append(seq_obj)
                        seq_str = ''
                    seq_header = curr_line
                else:
                    seq_str += curr_line
                curr_line = fasta.readline().strip()
            if seq_str:
                seq_obj = Sequence(seq_header, seq_str, self.tax_cls)
                if seq_obj.header.taxonomy == taxonomy:
                    sequences.append(seq_obj)
        return sequences

    def get_tax_seq_map(self) -> Dict[Taxonomy, Sequence]:
        tax_seq_map = defaultdict(list)
        with open(self.fasta_file_path, 'r', encoding='utf-8') as fasta:
            curr_line = fasta.readline().strip()
            seq_str = ''
            seq_header = ''
            while curr_line:
                if curr_line.startswith('>'):
                    if seq_str:
                        seq_obj = Sequence(seq_header, seq_str, self.tax_cls)
                        seq_list = tax_seq_map[seq_obj.header.taxonomy]
                        seq_list.append(seq_obj)
                        tax_seq_map[seq_obj.header.taxonomy] = seq_list
                        seq_str = ''
                    seq_header = curr_line
                else:
                    seq_str += curr_line
                curr_line = fasta.readline().strip()
            if seq_str:
                seq_obj = Sequence(seq_header, seq_str, self.tax_cls)
                seq_list = tax_seq_map[seq_obj.header.taxonomy]
                seq_list.append(seq_obj)
                tax_seq_map[seq_obj.header.taxonomy] = seq_list
        return tax_seq_map

    def filter_tax_set_at_last_known_level(self, level: str) -> List[Taxonomy]:
        """
        It returns a list of sequences that their knwon taxonomy is known up to the given level.

        :param level: The taxonomy level up to which the taxonomy is needed.
        :param only_knowns: If True, only known taxonomies will be returned.
        """
        taxs = self.tax_obj_set
        tax_list = []
        for tax in taxs:
            if tax.last_known_level == level:
                tax_list.append(tax)
        return sorted(tax_list, key=lambda x: x.tax_str.lower())

    def write_seqs_last_known_at(self, level: str, dest_fasta_path: pl.Path, mode: str = 'w'):
        """
        It writes sequences whose last known level is the given level to the destination fasta file.

        :param level: The taxonomy level up to which the taxonomy is needed.
        :param only_knowns: If True, only known taxonomies will be returned.
        :param dest_fasta_path: The path to the destination fasta file.
        """
        taxs = self.filter_tax_set_at_last_known_level(level)
        with open(dest_fasta_path, mode, encoding='utf-8') as fasta:
            for tax in taxs:
                seqs = self.filter_seq_by_tax(tax)
                for seq in seqs:
                    fasta.write(str(seq) + '\n')

    def get_map_to_parent(
            self,
            parent_level: str,
            child_level: str) -> List[Tuple[str, str]]:
        """
        It returns a list of tuples of parent and child taxonomies.
        It works upto child_level = 'species'.

        :param parent_level: The parent taxonomy level.
        :param child_level: The child taxonomy level.

        :return: List[Tuple[str, str]]
        """
        # every taxonomy, not tax_obj_set: in output files, lineages that differ only after an
        # unknown rank (e.g. ';NA-Phylum;...;FOTU1' vs ';NA-Phylum;...;FOTU2') compare equal
        map_list = []
        for tax in self.tax_obj_list:
            child_tax = tax.full_level(child_level)
            if child_tax:
                map_list.append((tax.full_level(parent_level), child_tax))
        return sorted(set(map_list), key=lambda pair: (id_sort_key(pair[0]), id_sort_key(pair[1])))

    def filter_seq_by_level_value(self, level: str, value: str) -> List[Sequence]:
        """
        It returns a list of sequences that have the given value at the given level.

        :param level: The taxonomy level to be checked.
        :param value: The value to be checked.

        :return: List[Sequence]
        """
        taxs = self.tax_obj_set
        seqs = []
        for tax in taxs:
            if tax.get_level(level) == value:
                ticlust_logger.debug("Checking %s", tax)
                seqs += self.filter_seq_by_tax(tax)
        return seqs

    def get_seq_id_tax_map(self) -> Dict[SeqID, Taxonomy]:
        """
        It returns a dictionary where keys are SeqID objects and values are Taxonomy objects.
        """
        seq_id_tax_map = {}
        with open(self.fasta_file_path, 'r', encoding='utf-8') as fasta:
            curr_line = fasta.readline().strip()
            seq_str = ''
            seq_header = ''
            while curr_line:
                if curr_line.startswith('>'):
                    if seq_str:
                        seq_obj = Sequence(seq_header, seq_str, self.tax_cls)
                        seq_id_tax_map[seq_obj.header.seq_id] = seq_obj.header.taxonomy
                        seq_str = ''
                    seq_header = curr_line
                else:
                    seq_str += curr_line
                curr_line = fasta.readline().strip()
            if seq_str:
                seq_obj = Sequence(seq_header, seq_str, self.tax_cls)
                seq_id_tax_map[seq_obj.header.seq_id] = seq_obj.header.taxonomy
        return seq_id_tax_map


class TreeNode:

    def __init__(self, node_name: str, parent_name: 'TreeNode' = None):
        self.node_name = node_name
        self.parent_name = parent_name
        self.children = set()

    def add_child(self, child: 'TreeNode'):
        self.children.add(child)

    def get_parents(self) -> Tuple['TreeNode']:
        parents = []
        parent = self.parent_name
        while parent:
            parents.append(parent)
            parent = parent.parent_name
        return tuple(parents)

    def __repr__(self):
        return self.node_name

    def __str__(self):
        return self.__repr__()

    def __hash__(self):
        return hash(self.node_name)

    def __eq__(self, other):
        return self.node_name == other.node_name


class TaxononomyTree:

    delimiter = ';'

    def __init__(self, taxonomies: List[Taxonomy]):
        self.tree_lineages = list(set(taxonomies))
        self.root = self.plant_tree()

    def plant_tree(self) -> TreeNode:
        root = TreeNode('root')
        for tax in self.tree_lineages:
            tax_levels = tax.tax_list
            parent = root
            for level in tax_levels:
                child = TreeNode(level, parent)
                parent.add_child(child)
                parent = child
        return root

    def _get_nodes(self) -> Set[TreeNode]:
        nodes = set()

        def get_nodes(node: TreeNode):
            nodes.add(node)
            for child in node.children:
                get_nodes(child)
        get_nodes(self.root)
        return nodes

    def find_node(self, node_name: str) -> TreeNode:
        pass

    def traverse_tree(self, node: TreeNode = None) -> List[List[TreeNode]]:
        node = node if node else self.root
        result = [[node]]
        if not node.children:
            return result
        for child in node.children:
            for path in self.traverse_tree(child):
                result.append([node] + path)
        return result

    def get_lineages(self) -> List[Taxonomy]:
        lineages_list = self.traverse_tree()
        lineages_tax = []
        for lineage in lineages_list:
            tax_str = self.delimiter.join([node.node_name for node in lineage])
            tax = Taxonomy(tax_str)
            lineages_tax.append(tax)
        return lineages_tax

    def add_lineage(self, taxonomy: Taxonomy):
        if taxonomy not in self.tree_lineages:
            self.tree_lineages.append(taxonomy)

        for level in taxonomy.tax_list:
            if not level:
                continue
            if not any(True for node in self._get_nodes() if node.node_name == level):
                parent = self.root
                for node_name in taxonomy.tax_list:
                    child = TreeNode(node_name, parent)
                    parent.add_child(child)
                    parent = child

    def node_exist(self, node_obj: TreeNode) -> bool:
        nodes = self._get_nodes()
        return any(True for node in nodes if node.node_name == node_obj.node_name)


class ZOTUTable:

    def __init__(self, zotu_table_file: pl.Path, sep: str = '\t'):
        self.zotu_table_file = pl.Path(zotu_table_file).resolve()
        self.sep = sep
        self.table_df = pd.read_csv(self.zotu_table_file, sep=sep, index_col=0)
        self.full_tax_zotu_file = self.zotu_table_file
        self.full_tax_zotu_df = pd.DataFrame()

    @property
    def tax_col_ind(self) -> int:
        cols_list = list(self.table_df.columns)
        for i, col in enumerate(cols_list):
            if 'taxonomy' in col.lower():
                return i
        return -1

    @property
    def zotus_ids(self) -> List[str]:
        return self.table_df.index.tolist()

    @property
    def sample_ids(self) -> List[str]:
        columns = list(self.table_df.columns)
        # tax column could be at any position
        if self.tax_col_ind != -1:
            columns.pop(self.tax_col_ind)
        return columns

    def get_zotu_counts(self, otu_id: str) -> List[int]:
        samples_ids = self.sample_ids
        counts = self.table_df.loc[otu_id, samples_ids].tolist()
        return counts

    def get_zotu_tax(self, otu_id: str) -> str:
        if self.tax_col_ind == -1:
            return ''
        otu_id_row_ind = self.table_df.index.get_loc(otu_id)
        return self.table_df.iloc[otu_id_row_ind, self.tax_col_ind]

    def collapse_zotu_groups(self, zotu_group: List[str]) -> Tuple[str, List[int], str]:
        """
        It combines the counts of the given zotus and returns the combined counts.
        The centroid (main zOTU) is the one with the most reads; ties go to the
        lowest zOTU ID (see id_sort_key).
        """
        group_counts = [0 for _ in range(len(self.sample_ids))]
        for zotu in zotu_group:
            group_counts = [sum(x) for x in zip(group_counts, self.get_zotu_counts(zotu))]
        centroid = min(zotu_group, key=self.abundance_key) if zotu_group else ''
        group_tax = self.get_zotu_tax(centroid) if centroid else ''
        return centroid, group_counts, group_tax

    def abundance_key(self, zotu_id: str) -> tuple:
        """Sort key: most reads first, ties by the zOTU ID."""
        return -sum(self.get_zotu_counts(zotu_id)), id_sort_key(zotu_id)

    def sort_zotus_by_abundance(self, zotu_ids: list = None, reverse: bool = True) -> List[str]:
        """Most reads first (reverse=True) or last; ties are ordered by zOTU ID."""
        if not zotu_ids:
            zotu_ids = self.zotus_ids
        ordered = sorted(zotu_ids, key=self.abundance_key)
        return ordered if reverse else ordered[::-1]

    def total_count(self, zotu_ids: list = None) -> int:
        # We drop the taxonomy column. It could be at any position
        sampel_ids = self.sample_ids
        if zotu_ids is None:
            zotu_ids = self.zotus_ids
        else:
            assert all(zotu in self.zotus_ids for zotu in zotu_ids)
        total_count = self.table_df.loc[zotu_ids, sampel_ids].sum().sum()
        return int(total_count)

    def update_taxonomy(
            self,
            zotu_tax_map: List[Tuple[str, str]] = [],
            dest_file: pl.Path = None,
            tax_cls: type = Taxonomy,
            ) -> Tuple[pd.DataFrame, pl.Path]:
        """
        It updates the taxonomy of the zOTUs in the zotu table.
        :param zotu_tax_map: List of tuples with (zotu_id, taxonomy)
        :param tax_cls: Taxonomy (7 ranks) or Taxonomy8 (8 ranks)
        :return: pd.DataFrame with updated taxonomy
        """
        table_copy = self.table_df.copy()
        if self.tax_col_ind == -1:
            # adding a new column for taxonomy
            table_copy['Taxonomy'] = ''
        tax_col_ind = table_copy.columns.get_loc('Taxonomy')

        # We place taxonomy for each zotu in the taxonomy column
        was_in_map = []
        for zotu_table_row in table_copy.itertuples():
            zotu_id = zotu_table_row.Index
            for tax_pair in zotu_tax_map:
                if tax_pair[0] == zotu_id:
                    was_in_map.append(zotu_id)
                    zotu_tax = tax_cls("tax=" + str(tax_pair[1]))
                    table_copy.at[zotu_id, table_copy.columns[tax_col_ind]] = zotu_tax.full_tax
                    break
        # only keeping the zotus that were in the map (none when, e.g., no bacteria were found)
        updated_filterd_table = table_copy.loc[was_in_map]

        if isinstance(dest_file, str):
            dest_file = pl.Path(dest_file).resolve()
        elif dest_file is not None and not isinstance(dest_file, pl.Path):
            dest_file = self.zotu_table_file.parent.joinpath(
                self.zotu_table_file.stem + "_updated_tax.tab"
            )
            dest_file = pl.Path(dest_file).resolve()
            ticlust_logger.info(
                "No destination file provided for updated ZOTU"
                " table file. Using default: %s", dest_file
            )
        if dest_file:
            dest_file = pl.Path(dest_file).resolve()
            dest_file.parent.mkdir(parents=True, exist_ok=True)
            if dest_file.exists():
                ticlust_logger.info("ZOTU table with updated taxonomy "
                "already exists at %s. Overwriting it.", dest_file
                )
                dest_file.unlink()
            dest_file.touch()  # create the file if it does not exist
            updated_filterd_table.to_csv(dest_file, sep=self.sep, index=True)
        # only when all zotu_ids from the original table are in the map
        # updated the self attributes
        if zotu_tax_map and len(was_in_map) == len(self.zotus_ids):
            self.full_tax_zotu_file = dest_file
            self.full_tax_zotu_df = updated_filterd_table
            ticlust_logger.info("ZOTU table taxonomy updated successfully.")

        ticlust_logger.info(
            "%d ZOTUs' taxonomies were updated.",
            len(was_in_map)
        )

        # returning
        return updated_filterd_table, dest_file


class TICUClust:
    """
    Objects of this class will take zOTUs and cluster them using UClust.
    """
    vsearch_bin = pl.Path(tic_configs["VSEARCH_BIN_PATH"]).resolve()

    def __init__(
            self,
            uclust_work_pd: pl.Path,
            vsearch_bin: pl.Path = None):
        if vsearch_bin is None:
            self.vsearch_bin = pl.Path(tic_configs["VSEARCH_BIN_PATH"]).resolve()
        else:
            self.vsearch_bin = pl.Path(pl.PurePath(vsearch_bin)).absolute().resolve()

        if not self.vsearch_bin.exists() or not self.vsearch_bin.is_file():
            raise FileNotFoundError(f"Vsearch binary not found at {self.vsearch_bin}")
        if uclust_work_pd.is_file():
            raise FileNotFoundError(f"Vsearch work directory is a file at {uclust_work_pd}")
        uclust_work_pd.mkdir(parents=True, exist_ok=True)
        self.uclust_work_dir = uclust_work_pd

    def run_uclust(
            self,
            sequences: List[Sequence],
            cluster_threshold: float = 0.987,
            cut_tax: bool = False) -> Tuple[pl.Path, dict]:
        """
        It runs uclust_smallmem on the input fasta file and
        returns the uc file path and the centroids fasta file path

        :param input_fasta: str
            The path to the input fasta file
        :return: str
        """
        # create a temporary directory for UClust in the uclust_work_dir
        with tempfile.TemporaryDirectory(dir=self.uclust_work_dir) as temp_cluster_dir:
            run_dir = pl.Path(temp_cluster_dir).absolute().resolve()
        run_dir.mkdir(parents=True, exist_ok=True)
        sequence_cluster = SequenceCluster(sequences, force_homogeneity=False)
        # sequences with length below 32 will be discarded by vsearch
        if sequence_cluster.min_len < 32:
            ticlust_logger.warning("Vsearch will discard sequences shorter than 32 nt.")
        input_fasta_path = run_dir.joinpath("input.fasta").absolute()
        sequence_cluster.write_to_fasta(input_fasta_path)
        sorted_seq_file = self.sort_seqs(str(input_fasta_path), by="length")
        centroids_file = input_fasta_path.parent.joinpath("cluster_centroids.fasta")
        uc_file = input_fasta_path.parent.joinpath("otu_clusters.uc")
        cmd_to_call = [
            str(self.vsearch_bin),
            "--cluster_smallmem",
            str(sorted_seq_file),
            "--centroids",
            str(centroids_file),
            "--uc",
            str(uc_file),
            "--id",
            str(cluster_threshold),
            "--strand",
            "both",
            "--fasta_width",
            "0",
        ]
        system_sub(cmd_to_call, force_log=False, quiet=True)
        centroid_cluster_dict = self.parse_uc_file(str(uc_file), cut_tax=cut_tax)
        return input_fasta_path, centroid_cluster_dict

    @staticmethod
    def parse_uc_file(
            uc_file: str,
            cut_tax: bool = False) -> dict:
        """
        It parsed uc files from -uclust_smallmem. It returns a dictionary with
        the centroid as the key and the members as the values. The centroid is
        always the first element in the list of members

        :param uc_file: str
            The path to the uc file
        :return: dict
        """
        uc_file = pl.Path(pl.PurePath(uc_file)).absolute()
        tax_reg = re.compile(r"\s+(?P<tax_tag>tax=)?(?P<tax>(?:[^;\t]*(?:;|$))+)", re.IGNORECASE)

        uc_dict = {}
        with open(uc_file, 'r', encoding='utf-8') as uc_h:
            line = uc_h.readline().strip()
            while line:
                if line.startswith("H"):
                    line_tokens = line.split("\t")
                    query = line_tokens[8]
                    target_centroid = line_tokens[9]
                    sim_ = round(float(line_tokens[3]), 5)
                    # omitting the taxonomic information
                    if cut_tax:
                        query = tax_reg.sub("", query).strip()
                        target_centroid = tax_reg.sub("", target_centroid).strip()
                    # prepending '>' to the centroid and query.
                    # As uclust removes the '>' from the query
                    target_centroid = '>' + target_centroid
                    query = '>' + query
                    matched_clusters = uc_dict.get(query, [])
                    matched_clusters.append((target_centroid, sim_))
                    uc_dict[query] = matched_clusters
                elif line.startswith("S"):
                    # case for singletons
                    line_tokens = line.split("\t")
                    centroid = line_tokens[8]
                    sim_ = round(float(100), 5)
                    # omitting the taxonomic information
                    if cut_tax:
                        centroid = tax_reg.sub("", centroid).strip()
                    # prepending '>' to the centroid
                    centroid = '>' + centroid
                    query = centroid
                    matched_clusters = uc_dict.get(query, [])
                    matched_clusters.append((centroid, sim_))
                    uc_dict[query] = matched_clusters
                line = uc_h.readline().strip()
        # some sequences might match more than one more centers
        # we will keep the one with the highest similarity
        cent_members_dict = {}
        for member, cent_matches in uc_dict.items():
            cent_matches = sorted(cent_matches, key=lambda x: x[1], reverse=True)
            cent_id = cent_matches[0][0]
            mems_list = cent_members_dict.get(cent_id, [])
            mems_list.append(member)
            cent_members_dict[cent_id] = mems_list

        return cent_members_dict

    def get_sequences_clusters(
            self,
            sequences: List[Sequence],
            cluster_threshold: float) -> List[SequenceCluster]:
        clusters = []
        input_fasta_path, cent_clust_dict = self.run_uclust(
            sequences,
            cluster_threshold,
            cut_tax=True
        )
        tax_cls = type(sequences[0].header.taxonomy) if sequences else Taxonomy
        input_fasta = TaxedFastaFile(input_fasta_path, tax_cls)
        for _, seqs_id in cent_clust_dict.items():
            # First element in the seqs_id is the centroid
            seqs_to_get = [str(SeqHeader(seq_id).seq_id) for seq_id in seqs_id]
            seq_objs = input_fasta.get_seq_by_seq_id(seqs_to_get)
            if not seq_objs:
                raise ValueError(f"No sequence found for {seqs_to_get}")
            # pop the centroid
            centroid = seq_objs[0]
            last_knwon_tax_level = centroid.header.taxonomy.last_known_level
            cluster = SequenceCluster(seq_objs, centroid, last_knwon_tax_level)
            clusters.append(cluster)
        # deleting the intermediate files
        shutil.rmtree(input_fasta_path.parent)
        return clusters

    def sort_seqs(self, to_sort_fasta: str, by: str = 'size') -> str:
        to_sort_path = pl.Path(to_sort_fasta).resolve()
        dir_path = to_sort_path.parent
        sorted_fasta_file = dir_path / f"sorted_{by}.fasta"
        if by == 'size':
            cmd_to_call_list = [
                str(self.vsearch_bin),
                "--sortbysize",
                str(to_sort_path),
                "--output",  # vsearch equivalent of usearch --fastaout
                str(sorted_fasta_file),
                "--fasta_width",
                "0",
            ]
            system_sub(cmd_to_call_list, force_log=False, quiet=True)
        elif by == 'length':
            cmd_to_call_list = [
                str(self.vsearch_bin),
                "--sortbylength",
                str(to_sort_path),
                "--output",  # vsearch equivalent of usearch --fastaout
                str(sorted_fasta_file),
                "--fasta_width",
                "0",
            ]
            system_sub(cmd_to_call_list, force_log=False, quiet=True)
        else:
            raise ValueError("Sorting should be by either 'size' or 'length'")
        return sorted_fasta_file

    def search_best_hits(
            self,
            queries: List[Sequence],
            references: List[Sequence],
            identity: float) -> Dict[str, List[Tuple[str, float]]]:
        """
        Compares every query with every reference (vsearch --usearch_global, no
        heuristic cut-off) and returns, per query ID, all references with at least
        `identity` as (reference ID, % identity). Queries without such a hit are absent.
        """
        run_dir = pl.Path(tempfile.mkdtemp(dir=self.uclust_work_dir))
        try:
            query_fasta = run_dir / "queries.fasta"
            reference_fasta = run_dir / "references.fasta"
            hits_file = run_dir / "hits.tsv"
            for fasta_path, seqs in ((query_fasta, queries), (reference_fasta, references)):
                with open(fasta_path, 'w', encoding='utf-8') as fasta:
                    for seq in seqs:
                        fasta.write(f">{seq.header.seq_id}\n{seq.sequence}\n")
            system_sub(
                [
                    str(self.vsearch_bin),
                    "--usearch_global", str(query_fasta),
                    "--db", str(reference_fasta),
                    "--id", str(identity),
                    "--strand", "both",
                    "--maxaccepts", "0",
                    "--maxrejects", "0",
                    "--userout", str(hits_file),
                    "--userfields", "query+target+ids+alnlen+qlo+qhi+ql+tlo+thi+tl",
                    "--threads", "1",
                ],
                force_log=False,
                quiet=True
            )
            hits = defaultdict(list)
            if hits_file.exists():
                with open(hits_file, 'r', encoding='utf-8') as hits_fio:
                    for line in hits_fio:
                        query, target, *counts = line.rstrip("\n").split("\t")
                        matches, aln_len, q_lo, q_hi, q_len, t_lo, t_hi, t_len = map(int, counts)
                        # vsearch's identity (--iddef 2): matching columns / columns without terminal gaps
                        terminal_gaps = (q_lo - 1) + (q_len - q_hi) + (t_lo - 1) + (t_len - t_hi)
                        hits[query].append((target, 100.0 * matches / (aln_len - terminal_gaps)))
            return dict(hits)
        finally:
            shutil.rmtree(run_dir, ignore_errors=True)


class TICAnalysis:

    threads = 1
    default_thresholds = OrderedDict({
        'domain': None,
        'phylum': None,
        'class': None,
        'order': None,
        'family': 0.90,
        'genus': 0.95,
        'species': 0.987,
    })
    default_output_fasta_name = "TIC-FullTaxonomy-Sequences.fasta"
    default_non_bact_fasta_name = "Non-Bacteria-Sequences.fasta"
    default_fotu_gotu_file_name = "Map-FOTU-GOTU.tab"
    default_gotu_sotu_file_name = "Map-GOTU-SOTU.tab"
    default_sotu_zotu_file_name = "Map-SOTU-ZOTU.tab"
    default_assigned_file_name = "Map-Assigned-By-TIC.tab"
    default_sotu_table_file_name = "SOTUs-Table.tab"
    default_sotu_fasta_file_name = "SOTUs-Seq.fasta"
    default_work_dir_name = "TIC-WD"
    default_uclust_work_dir_name = "Uclust-WD"
    default_zotu_table_bact_file_name = "ZOTUs-Table-OnlyBacteria-FullTaxonomy.tab"
    default_zotu_table_full_tax = "ZOTUs-Table-All-FullTaxonomy.tab"

    def __init__(
            self,
            taxed_fasta_file_path: pl.Path,
            zotu_table_file: pl.Path = None,
            logger_obj: Logger = None,
            silva_144_taxonomy: bool = False,
            assign_to_known: bool = False,
            bottom_up: bool = False):
        """
        :param silva_144_taxonomy: the tax= values are exactly what SINA/SILVA >= 144 writes,
            Domain;Kingdom;Phylum;Class;Order;Family;Genus[;Source]. TIClust then works with
            8 ranks (the Kingdom is part of every lineage) and also writes '-8Levels' files.
            Leave it off for SILVA 138 and older (7 ranks).
        :param assign_to_known: before making new FOTUs/GOTUs/SOTUs, give zOTUs whose family,
            genus or species is unknown the name of a similar enough known taxon of the same
            lineage (see assign_known).
        :param bottom_up: cluster from species up to family instead of from family down to
            species (see cluster_bottom_up).
        """
        if isinstance(logger_obj, Logger):
            global ticlust_logger
            ticlust_logger = logger_obj
        self.tax_cls = Taxonomy8 if silva_144_taxonomy else Taxonomy
        self.assign_to_known = assign_to_known
        self.bottom_up = bottom_up
        self.input_fasta_path = pl.Path(taxed_fasta_file_path).resolve()
        self.fasta_file = TaxedFastaFile(self.input_fasta_path, self.tax_cls)
        seq_ids = self.fasta_file.get_seq_ids()
        duplicates = sorted({seq_id for seq_id in seq_ids if seq_ids.count(seq_id) > 1}, key=id_sort_key) \
            if len(set(seq_ids)) != len(seq_ids) else []
        if duplicates:
            raise ValueError(f"Sequence IDs must be unique; repeated: {', '.join(duplicates[:10])}")
        self.zotu_table_file = pl.Path(zotu_table_file).resolve() if zotu_table_file else None
        self.zotu_table: ZOTUTable = ZOTUTable(self.zotu_table_file) if zotu_table_file else None
        if self.zotu_table and not self.table_fasta_ids_match:
            raise ValueError("Sequence IDs in zOTU table and the fasta file do not match.")
        self.tic_wd = self.input_fasta_path.parent / self.default_work_dir_name
        if self.tic_wd.exists():
            ticlust_logger.warning(
                "TIC work directory already exists. Running TIC overwrites it."
            )
            shutil.rmtree(self.tic_wd)
        self.uclust_wd = self.tic_wd / self.default_uclust_work_dir_name

        # creating the directories
        self.tic_wd.mkdir(parents=True, exist_ok=True)
        self.uclust_wd.mkdir(parents=True, exist_ok=True)
        # creating the file paths
        self.non_bact_fasta_path = self.tic_wd / self.default_non_bact_fasta_name
        self.fotu_gotu_file_path = self.tic_wd / self.default_fotu_gotu_file_name
        self.gotu_sotu_file_path = self.tic_wd / self.default_gotu_sotu_file_name
        self.sotu_zotu_file_path = self.tic_wd / self.default_sotu_zotu_file_name
        self.assigned_file_path = self.tic_wd / self.default_assigned_file_name
        self.tic_output_fasta_path = self.tic_wd / self.default_output_fasta_name
        self.zotu_table_bact_file = self.tic_wd / self.default_zotu_table_bact_file_name
        self.zotu_table_full_tax_file = self.tic_wd / self.default_zotu_table_full_tax
        self.sotu_table_path = self.tic_wd / self.default_sotu_table_file_name
        self.sotu_fasta_path = self.tic_wd / self.default_sotu_fasta_file_name
        if self.zotu_table_file and \
            self.zotu_table_file.exists() \
            and self.zotu_table_file.is_file():
            zotu_table_file_stem = self.zotu_table_file.stem
            zotu_table_bact_file = zotu_table_file_stem + "_OnlyBacteria-FullTaxonomy.tab"
            self.zotu_table_bact_file = self.tic_wd / zotu_table_bact_file
            zotu_table_full_tax_file = zotu_table_file_stem + "_All-FullTaxonomy.tab"
            self.zotu_table_full_tax_file = self.tic_wd / zotu_table_full_tax_file

        # SILVA >= 144: read the taxonomy from a copy without the 'source' entry. It lives
        # outside TIC-WD so it never ends up among the results; cleanup() removes it.
        self._input_copy_dir = None
        if silva_144_taxonomy:
            self._input_copy_dir = pl.Path(tempfile.mkdtemp(prefix="ticlust-input-"))
            self.fasta_file = self._drop_silva_source(self._input_copy_dir / self.input_fasta_path.name)
        input_taxonomies = self.fasta_file.tax_obj_list
        self._check_input_taxonomy(input_taxonomies)
        self.id_offsets = self._existing_id_offsets(input_taxonomies)

        # creating the lists
        self.fotu_gotu_list: List[Tuple[str, str]] = []
        self.gotu_sotu_list: List[Tuple[str, str]] = []
        self.sotu_zotu_list: List[Tuple[str, str]] = []
        # zOTUs that assign_known gave a known name: (zOTU, rank, name, best hit, % identity)
        self.assigned_records: List[Tuple[str, str, str, str, float]] = []
        # setting the default thresholds
        self.cluster_thresholds = self.default_thresholds.copy()

    def _drop_silva_source(self, copy_path: pl.Path) -> TaxedFastaFile:
        """
        SILVA >= 144 writes Domain;Kingdom;Phylum;Class;Order;Family;Genus and then a 'source'
        entry (e.g. 'metagenome'), which is not a rank. Writes a copy of the input with only
        the first 7 entries; the species place stays empty for TIClust to fill.
        """
        kept_entries = len(Taxonomy8.level_tax_map) - 1  # domain .. genus
        with open(self.input_fasta_path, 'r', encoding='utf-8') as in_fio, \
                open(copy_path, 'w', encoding='utf-8') as out_fio:
            for line in in_fio:
                match = Taxonomy8.tax_regex.search(line.rstrip("\n")) if line.startswith(">") else None
                if match:
                    entries = match.group('tax').rstrip(';').split(';')[:kept_entries]
                    header = line.rstrip("\n")
                    line = header[:match.start('tax')] + ';'.join(entries) + "\n"
                out_fio.write(line)
        return TaxedFastaFile(copy_path, Taxonomy8)

    def _check_input_taxonomy(self, taxonomies: List[Taxonomy]) -> None:
        """Warns (never stops) when the input doesn't look like the chosen rank scheme."""
        raw_ranks = [tax.orig_tax.split(';') for tax in taxonomies if tax.orig_tax]
        looks_silva_144 = any(
            len(ranks) > 1 and SILVA_KINGDOM_REGEX.match(ranks[1].strip()) for ranks in raw_ranks
        )
        if self.tax_cls is Taxonomy and looks_silva_144:
            ticlust_logger.warning(
                "The input looks like SILVA >= 144 taxonomy (a 2nd rank ending in '-ati'). "
                "If it is, pass silva_144_taxonomy=True (--silva-144); otherwise every rank "
                "is read one place too low."
            )
        if self.tax_cls is Taxonomy8:
            if not looks_silva_144:
                ticlust_logger.warning(
                    "silva_144_taxonomy=True, but no SILVA >= 144 Kingdom (a 2nd rank ending "
                    "in '-ati') was found in the input."
                )
            stripped = [[rank.strip() for rank in ranks] for ranks in raw_ranks]
            gaps = sum(
                1 for ranks in stripped
                if len(ranks) > 2 and self.tax_cls.is_valid_name(ranks[0])
                and not self.tax_cls.is_valid_rank(ranks, 1)
                and self.tax_cls.is_valid_name(ranks[2])
            )
            if gaps:
                ticlust_logger.warning(
                    "%d sequences have a known phylum but no Kingdom; they are treated as "
                    "known only to Domain.", gaps
                )

    def _existing_id_offsets(self, taxonomies: List[Taxonomy]) -> Dict[str, int]:
        """
        For family, genus and species: the highest number among input names that look like
        TIClust's own (e.g. a genus called 'GOTU12'). New numbers start after them.
        """
        offsets = {}
        for level, prefix in MADE_UP_PREFIX.items():
            numbers = []
            for tax in taxonomies:
                match = re.fullmatch(prefix + r"(\d+)", tax.get_level(level), re.IGNORECASE)
                if match:
                    numbers.append(int(match.group(1)))
            offsets[level] = max(numbers, default=0)
            if numbers:
                ticlust_logger.warning(
                    "The input already contains %s names like %s (up to %s%d). They are kept "
                    "as real names, and new %ss are numbered after them.",
                    level, prefix + "<n>", prefix, offsets[level], prefix
                )
        return offsets

    def filter_tax_set_at_last_known_level(self, level: str) -> List[Taxonomy]:
        return [
            tax for tax in self.fasta_file.filter_tax_set_at_last_known_level(level)
            if tax.domain == 'Bacteria'
        ]

    def _check_thresholds(self) -> None:
        thr = self.cluster_thresholds
        if not thr['species'] >= thr['genus'] >= thr['family']:
            raise ValueError(
                "Clustering thresholds must not get looser at lower ranks "
                f"(species >= genus >= family); got species {thr['species']}, "
                f"genus {thr['genus']}, family {thr['family']}."
            )

    def run(
            self,
            threads: int = DEFAULT_THREADS,
            cluster_thresholds_d: Dict[str, float] = None,
            logger_obj: Logger = None) -> pl.Path:
        self.threads = max(1, int(threads))
        if cluster_thresholds_d:
            self.cluster_thresholds.update(cluster_thresholds_d)
        self._check_thresholds()
        ticlust_logger.debug(
            "Running TIC with the following thresholds: %s",
            self.cluster_thresholds
        )
        self.assigned_records = []
        all_known_order_fasta_path = self.fill_upto_order()
        intermediate_files = [all_known_order_fasta_path]
        if self.assign_to_known:
            all_known_order_fasta_path = self.assign_known(all_known_order_fasta_path)
            intermediate_files.append(all_known_order_fasta_path)
        if self.bottom_up:
            all_known_species_fasta_path = self.cluster_bottom_up(all_known_order_fasta_path)
        else:
            all_known_family_fasta_path = self.complete_family_level(all_known_order_fasta_path)
            all_known_genus_fasta_path = self.complete_genus_level(all_known_family_fasta_path)
            intermediate_files += [all_known_family_fasta_path, all_known_genus_fasta_path]
            all_known_species_fasta_path = self.complete_species_level(all_known_genus_fasta_path)
        # completing maps
        self.fotu_gotu_list = self.get_fotu_gotu_map(all_known_species_fasta_path, self.tax_cls)
        self.sotu_zotu_list = self.get_sotu_zotu_map(all_known_species_fasta_path, tax_cls=self.tax_cls)
        self.write_fotu_gotu_map_to_file(all_known_species_fasta_path)
        self.gotu_sotu_list = self.write_gotu_sotu_map_to_file(all_known_species_fasta_path)
        self.write_sotu_zotu_map_to_file(all_known_species_fasta_path)
        if self.assign_to_known:
            self.write_assigned_map_to_file()
        # writing non-bacteria sequences to the output fasta
        self.append_non_bacteria_seqs(self.non_bact_fasta_path)
        # writing the sotu table to file. Also SOTU to ZOTU map
        if self.zotu_table:
            # We rely on ZOTU table to infer the centroids
            # and the members of the SOTUs
            self.deflate_zotu_table(all_known_species_fasta_path)
            self.update_zotu_table_taxonomy(
                all_known_species_fasta_path,
                self.non_bact_fasta_path
            )
            # writing the sotu fasta to file
            self.extract_sotu_fasta_file(all_known_species_fasta_path)
        # deleting the intermediate files
        for intermediate_file in intermediate_files:
            intermediate_file.unlink(missing_ok=True)
        self.finalize_outputs()
        # log the output fasta file path
        ticlust_logger.info("Output fasta wrote to %s", all_known_species_fasta_path)

        shutil.rmtree(self.uclust_wd, ignore_errors=True)
        return all_known_species_fasta_path

    def _cluster_seqs(self, seqs: List[Sequence], threshold: float) -> List[List[Sequence]]:
        """
        Clusters the given sequences with vsearch. Returns the clusters as lists of the given
        Sequence objects, in input order. A sequence vsearch leaves out (shorter than 32 nt)
        becomes a cluster of its own instead of being lost.
        """
        if not seqs:
            return []
        uclust = TICUClust(uclust_work_pd=self.uclust_wd)
        input_fasta_path, centroid_members = uclust.run_uclust(seqs, threshold, cut_tax=True)
        shutil.rmtree(input_fasta_path.parent, ignore_errors=True)
        position = {seq.header.seq_id.id_str: ind for ind, seq in enumerate(seqs)}
        clusters = []
        clustered = set()
        for members in centroid_members.values():
            inds = sorted(position[SeqID(member).id_str] for member in members)
            clusters.append([seqs[ind] for ind in inds])
            clustered.update(inds)
        left_out = [ind for ind in range(len(seqs)) if ind not in clustered]
        if left_out:
            ticlust_logger.warning(
                "vsearch left out %d sequences (shorter than 32 nt?); each gets a cluster of its own.",
                len(left_out)
            )
            clusters.extend([seqs[ind]] for ind in left_out)
        return clusters

    def _name_clusters(self, clusters: List[List[Sequence]], level: str) -> None:
        """
        Gives the clusters TIClust made at `level` running numbers (e.g. FOTU1, FOTU2, ...),
        ordered by the lowest zOTU ID each contains, after any such names in the input.
        The numbers depend only on which zOTUs are clustered together.
        """
        prefix = MADE_UP_PREFIX[level]
        ordered = sorted(
            clusters,
            key=lambda cluster: min(id_sort_key(seq.header.seq_id.id_str) for seq in cluster)
        )
        for number, cluster in enumerate(ordered, start=self.id_offsets[level] + 1):
            for seq in cluster:
                seq.header.taxonomy.set_level(level, f"{prefix}{number}")

    def __get_fasta_file(self, file_stem_name: str, make_unique: bool = True) -> TaxedFastaFile:
        # Add some random parts to file_stem_name so that it does not overwrite other file
        if make_unique:
            file_stem_name = next(tempfile._get_candidate_names()) + "_" + file_stem_name
        target_fasta_file_path = self.tic_wd / f"{str(file_stem_name)}.fasta"
        # deleting the file if it exists
        if target_fasta_file_path.exists():
            target_fasta_file_path.unlink()
        target_fasta_file_path.touch()
        target_fasta_file_obj = TaxedFastaFile(target_fasta_file_path, self.tax_cls)
        return target_fasta_file_obj

    @property
    def table_fasta_ids_match(self):
        if self.zotu_table:
            # zotus in zotu_table and sequence IDs in fasta file should match
            zotu_ids = set(self.zotu_table.zotus_ids)
            fasta_ids = set(self.fasta_file.get_seq_ids())
            if zotu_ids == fasta_ids:
                return True
        return False

    def filter_bac_seq_last_kown_at(self, level: str, flatten: bool = False) -> List[Sequence]:
        seqs = [
            self.fasta_file.filter_seq_by_tax(tax)
            for tax in self.filter_tax_set_at_last_known_level(level)
        ]
        seqs = [seq_list for seq_list in seqs if seq_list]
        if flatten:
            seqs = [seq for seq_list in seqs for seq in seq_list]
        return seqs

    def _group_by_lineage(
            self,
            fasta_path: pl.Path,
            in_group) -> Tuple[Dict[str, List[Sequence]], List[Sequence]]:
        """
        Reads a FASTA file once. Sequences for which in_group(taxonomy) is true are grouped
        by their lineage (case-insensitive); all others are returned unchanged. Groups and
        sequences inside a group keep the file order.
        """
        groups = defaultdict(list)
        others = []
        for seq in TaxedFastaFile(fasta_path, self.tax_cls).get_sequences():
            tax = seq.header.taxonomy
            if in_group(tax):
                groups[tax.tax_str.lower()].append(seq)
            else:
                others.append(seq)
        return groups, others

    def fill_upto_order(self) -> pl.Path:
        """
        Writes all bacterial sequences into one file. In sequences not known down to order,
        every unknown rank down to order is filled in as 'NA_<rank>__<last known name>'
        (e.g. NA_phylum__Bacteria, or NA_phylum__Bacillati with 8 ranks). Sequences known
        to order or deeper are copied unchanged.
        """
        levels = self.tax_cls.level_tax_map
        order_ind = levels.index('order')
        groups, _ = self._group_by_lineage(
            self.fasta_file.fasta_file_path,
            lambda tax: tax.domain == 'Bacteria'
        )
        seqs_to_write = []
        for lineage in sorted(groups):
            seqs = groups[lineage]
            last_ind = levels.index(seqs[0].header.taxonomy.last_known_level)
            parent_name = seqs[0].header.taxonomy.get_level(levels[last_ind])
            for seq in seqs:
                if last_ind < order_ind:
                    # The lineage stops at its first unknown rank. Drop any names after that gap
                    # (e.g. 'Roseburia' in 'Bacteria;uncultured;...;Roseburia', or the FOTU/GOTU/SOTU
                    # of a TIClust output file), or set_level would bring them back.
                    seq.header.taxonomy.full_tax = seq.header.taxonomy.tax_str
                for level in levels[last_ind + 1:order_ind + 1]:
                    seq.header.taxonomy.set_level(level, f"NA_{level}__{parent_name}")
            seqs_to_write += seqs
        all_known_order_fasta = self.__get_fasta_file("All-Known-Order")
        all_known_order_fasta.write_to_fasta_file(sequences=seqs_to_write, mode='a')
        return all_known_order_fasta.fasta_file_path

    def _complete_level(self, in_fasta_path: pl.Path, level: str, out_fasta_path: pl.Path) -> pl.Path:
        """
        One top-down step: zOTUs whose last known rank is the one above `level` are clustered
        at the `level` threshold, inside groups with the same lineage (Kingdom included with
        8 ranks). Each new cluster gets a made-up name (FOTU/GOTU/SOTU). All other sequences
        are copied unchanged.
        """
        levels = self.tax_cls.level_tax_map
        parent_level = levels[levels.index(level) - 1]
        groups, carried = self._group_by_lineage(
            in_fasta_path,
            lambda tax: tax.last_known_level == parent_level
        )
        threshold = self.cluster_thresholds[level]
        lineages = sorted(groups)
        with ThreadPoolExecutor(max_workers=self.threads) as executor:
            results = list(
                executor.map(lambda lineage: self._cluster_seqs(groups[lineage], threshold), lineages)
            )
        clusters = [cluster for group_clusters in results for cluster in group_clusters]
        self._name_clusters(clusters, level)
        out_fasta = TaxedFastaFile(out_fasta_path, self.tax_cls)
        out_fasta.write_to_fasta_file(
            sequences=[seq for cluster in clusters for seq in cluster] + carried,
            mode='w'
        )
        ticlust_logger.info("Completed %s level for %s groups.", level, len(lineages))
        return out_fasta.fasta_file_path

    def complete_family_level(self, all_known_order_fasta_path: pl.Path) -> pl.Path:
        """
        Top-down: zOTUs known to order (family unknown) are clustered into FOTUs.
        """
        out_path = self.__get_fasta_file("All-Known-Family").fasta_file_path
        return self._complete_level(all_known_order_fasta_path, 'family', out_path)

    def complete_genus_level(self, all_known_family_fasta_path: pl.Path) -> pl.Path:
        """
        Top-down: zOTUs known to family (genus unknown) are clustered into GOTUs.
        """
        out_path = self.__get_fasta_file("All-Known-Genus").fasta_file_path
        return self._complete_level(all_known_family_fasta_path, 'genus', out_path)

    def complete_species_level(self, all_known_genus_fasta_path: pl.Path) -> pl.Path:
        """
        Top-down: zOTUs known to genus (species unknown) are clustered into SOTUs.
        The result is the full-taxonomy output file.
        """
        return self._complete_level(all_known_genus_fasta_path, 'species', self.tic_output_fasta_path)

    def _representative(self, seqs: List[Sequence]) -> Sequence:
        """
        The zOTU that stands for a SOTU or GOTU in bottom-up clustering: the one with the
        most reads in the zOTU table; without a table, the longest sequence. Ties go to the
        lowest zOTU ID.
        """
        if self.zotu_table is not None:
            return min(seqs, key=lambda seq: self.zotu_table.abundance_key(seq.header.seq_id.id_str))
        return min(seqs, key=lambda seq: (-len(seq.sequence), id_sort_key(seq.header.seq_id.id_str)))

    def _merge_units(self, units: List[List[Sequence]], threshold: float) -> List[List[Sequence]]:
        """
        Clusters one representative per unit (a SOTU or a GOTU) at `threshold`. Every unit
        joins the cluster of its representative, so whole units move together.
        """
        representatives = [self._representative(unit) for unit in units]
        unit_of = {rep.header.seq_id.id_str: unit for rep, unit in zip(representatives, units)}
        return [
            [seq for rep in rep_cluster for seq in unit_of[rep.header.seq_id.id_str]]
            for rep_cluster in self._cluster_seqs(representatives, threshold)
        ]

    def _bottom_up_group(self, seqs: List[Sequence]) -> Dict[str, List[List[Sequence]]]:
        """
        Bottom-up clustering of one group (same lineage, species unknown): SOTUs first, then
        GOTUs if the genus is unknown, then FOTUs if the family is unknown. Returns the
        clusters made at each rank.
        """
        levels = self.tax_cls.level_tax_map
        last_ind = levels.index(seqs[0].header.taxonomy.last_known_level)
        made = {'species': self._cluster_seqs(seqs, self.cluster_thresholds['species'])}
        units = made['species']
        for level in ('genus', 'family'):
            if last_ind >= levels.index(level):
                break
            units = self._merge_units(units, self.cluster_thresholds[level])
            made[level] = units
        return made

    def cluster_bottom_up(self, all_known_order_fasta_path: pl.Path) -> pl.Path:
        """
        Bottom-up clustering (--bottom-up). Inside each group of zOTUs with the same lineage
        down to their last known rank (Kingdom included with 8 ranks): SOTUs at the species
        threshold first, then GOTUs from one representative per SOTU, then FOTUs from one
        representative per GOTU. A whole SOTU always goes into one GOTU and a whole GOTU
        into one FOTU, so the clusters are nested. Nearly identical zOTUs are therefore
        always compared at species level; the genus and family thresholds hold between
        representatives (a single zOTU can be a little further from them).
        The result is the full-taxonomy output file.
        """
        levels = self.tax_cls.level_tax_map
        species_ind = levels.index('species')
        groups, carried = self._group_by_lineage(
            all_known_order_fasta_path,
            lambda tax: levels.index(tax.last_known_level) < species_ind
        )
        lineages = sorted(groups)
        with ThreadPoolExecutor(max_workers=self.threads) as executor:
            made_per_group = list(executor.map(lambda lineage: self._bottom_up_group(groups[lineage]), lineages))
        for level in ('family', 'genus', 'species'):
            self._name_clusters(
                [cluster for made in made_per_group for cluster in made.get(level, [])],
                level
            )
        out_fasta = TaxedFastaFile(self.tic_output_fasta_path, self.tax_cls)
        out_fasta.write_to_fasta_file(
            sequences=[seq for lineage in lineages for seq in groups[lineage]] + carried,
            mode='w'
        )
        ticlust_logger.info("Completed bottom-up clustering for %s groups.", len(lineages))
        return out_fasta.fasta_file_path

    def assign_known(self, all_known_order_fasta_path: pl.Path) -> pl.Path:
        """
        "Classify before inventing" (--assign-to-known). Before new FOTUs/GOTUs/SOTUs are made,
        every zOTU whose family, genus or species is unknown is compared with the zOTUs of the
        same lineage (Kingdom included with 8 ranks) whose rank is known. If its best hit
        reaches that rank's threshold, it takes the hit's name (ties: the alphabetically first
        name) and is listed in Map-Assigned-By-TIC.tab. Done for family, then genus, then
        species, so a zOTU that gets a family can also get a genus.
        """
        levels = self.tax_cls.level_tax_map
        seqs = TaxedFastaFile(all_known_order_fasta_path, self.tax_cls).get_sequences()
        uclust = TICUClust(uclust_work_pd=self.uclust_wd)
        for level in ('family', 'genus', 'species'):
            level_ind = levels.index(level)
            parent_level = levels[level_ind - 1]
            queries = defaultdict(list)
            references = defaultdict(list)
            for seq in seqs:
                tax = seq.header.taxonomy
                last_ind = levels.index(tax.last_known_level)
                lineage = tax.get_tax_upto(parent_level, ret_type='str').lower()
                if last_ind == level_ind - 1:
                    queries[lineage].append(seq)
                elif last_ind >= level_ind:
                    references[lineage].append(seq)
            for lineage in sorted(queries):
                if not references.get(lineage):
                    continue
                ref_by_id = {ref.header.seq_id.id_str: ref for ref in references[lineage]}
                hits = uclust.search_best_hits(
                    queries[lineage], references[lineage], self.cluster_thresholds[level]
                )
                for query in queries[lineage]:
                    query_hits = hits.get(query.header.seq_id.id_str)
                    if not query_hits:
                        continue
                    best_identity = max(identity for _, identity in query_hits)
                    # ties: the alphabetically first name, then the lowest reference ID
                    name, best_hit = min(
                        (
                            (ref_by_id[target].header.taxonomy.get_level(level), target)
                            for target, identity in query_hits if identity == best_identity
                        ),
                        key=lambda hit: (hit[0].lower(), hit[0], id_sort_key(hit[1]))
                    )
                    query.header.taxonomy.set_level(level, name)
                    self.assigned_records.append(
                        (query.header.seq_id.id_str, level, name, best_hit, round(best_identity, 2))
                    )
        assigned_fasta = self.__get_fasta_file("All-Known-Order-Assigned")
        assigned_fasta.write_to_fasta_file(sequences=seqs, mode='a')
        ticlust_logger.info("Assigned %d zOTU ranks to known taxa.", len(self.assigned_records))
        return assigned_fasta.fasta_file_path

    def write_assigned_map_to_file(self) -> None:
        levels = self.tax_cls.level_tax_map
        records = sorted(
            self.assigned_records,
            key=lambda record: (id_sort_key(record[0]), levels.index(record[1]))
        )
        with open(self.assigned_file_path, 'w', encoding='utf-8') as map_file_io:
            map_file_io.write("ZOTU\tRank\tAssignedName\tBestHit\tIdentity\n")
            for zotu, level, name, best_hit, identity in records:
                map_file_io.write(f"{zotu}\t{level}\t{name}\t{best_hit}\t{identity}\n")

    def write_fotu_gotu_map_to_file(self, fasta_file_path: pl.Path) -> None:
        map_list = self.get_fotu_gotu_map(fasta_file_path, self.tax_cls)
        with open(self.fotu_gotu_file_path, 'w', encoding='utf-8') as map_file_io:
            map_file_io.write("FOTU\tGOTU\n")
            for fotu, gotu in map_list:
                map_file_io.write(f"{fotu}\t{gotu}\n")

    def write_gotu_sotu_map_to_file(self, fasta_file_path: pl.Path) -> List[Tuple[str, str]]:
        """
        (genus, SOTU ID) pairs, with the same SOTU IDs as Map-SOTU-ZOTU.tab and the SOTU table
        (a species named in the input appears under its SOTU<n> ID, not its name).
        """
        sotu_zotus = self.__species_zotus_pair_to_dict(self.get_sotu_zotu_map(fasta_file_path, tax_cls=self.tax_cls))
        sotu_of_zotu = {zotu: sotu for sotu, zotus in sotu_zotus.items() for zotu in zotus}
        map_list = sorted(
            {
                (tax.full_level('genus'), sotu_of_zotu[seq_id.id_str])
                for seq_id, tax in TaxedFastaFile(fasta_file_path, self.tax_cls).get_seq_id_tax_map().items()
                if seq_id.id_str in sotu_of_zotu
            },
            key=lambda pair: (id_sort_key(pair[0]), id_sort_key(pair[1]))
        )
        with open(self.gotu_sotu_file_path, 'w', encoding='utf-8') as map_file_io:
            map_file_io.write("GOTU\tSOTU\n")
            for gotu, sotu in map_list:
                map_file_io.write(f"{gotu}\t{sotu}\n")
        return map_list

    def write_sotu_zotu_map_to_file(self, fasta_file_path: pl.Path) -> None:
        """
        One row per SOTU and zOTU. The first zOTU of each SOTU is its main zOTU: the one with
        the most reads (ties: lowest zOTU ID), the same one the SOTU table and the SOTU
        sequence file use. Without a zOTU table, the zOTUs are in ID order.
        """
        map_list = self.get_sotu_zotu_map(fasta_file_path, tax_cls=self.tax_cls)
        map_dict = self.__species_zotus_pair_to_dict(map_list)
        with open(self.sotu_zotu_file_path, 'w', encoding='utf-8') as map_file_io:
            map_file_io.write("SOTU\tZOTU\n")
            for sotu in sorted(map_dict, key=id_sort_key):
                zotus = map_dict[sotu]
                if self.zotu_table:
                    zotus = self.zotu_table.sort_zotus_by_abundance(zotus)
                else:
                    zotus = sorted(zotus, key=id_sort_key)
                for zotu in zotus:
                    map_file_io.write(f"{sotu}\t{zotu}\n")

    @staticmethod
    def get_fotu_gotu_map(taxed_fasta_path: pl.Path, tax_cls: type = Taxonomy) -> List[Tuple[str, str]]:
        taxed_fasta_obj = TaxedFastaFile(taxed_fasta_path, tax_cls)
        return taxed_fasta_obj.get_map_to_parent('family', 'genus')

    @staticmethod
    def get_gotu_sotu_map(taxed_fasta_path: pl.Path, tax_cls: type = Taxonomy) -> List[Tuple[str, str]]:
        taxed_fasta_obj = TaxedFastaFile(taxed_fasta_path, tax_cls)
        return taxed_fasta_obj.get_map_to_parent('genus', 'species')

    @staticmethod
    def get_sotu_zotu_map(
        taxed_fasta_path: pl.Path,
        complete_sotu_tax: bool = False,
        tax_cls: type = Taxonomy) -> List[Tuple[str, str]]:
        """
        Given a fasta file path, it returns a sorted list of (species, zOTU) pairs. The species is
        the SOTU ID TIClust made, or, for a species named in the input, its whole lineage (lowercase).
        NOTE if value at species level is not uniuqe, in the whole taxonomic
        tree then we end of with multiple ZOTUs for a single SOTU. For example,
        if there are two species with the same name but different genus, then
        we will have two ZOTUs for a single species.
        """
        map_set = set()
        with open(taxed_fasta_path, 'r', encoding='utf-8') as fasta:
            curr_line = fasta.readline().strip()
            while curr_line:
                if curr_line.startswith('>'):
                    seq_header = SeqHeader(curr_line, tax_cls)
                    sotu = seq_header.taxonomy.full_level('species')
                    if sotu:
                        sotu_comp_tax = sotu
                        if complete_sotu_tax:
                            sotu_comp_tax = seq_header.taxonomy.full_tax
                        elif not re.fullmatch(MADE_UP_PREFIX['species'] + r"\d+", sotu, re.IGNORECASE):
                            # a real species name (e.g. 'Lachnospiraceae bacterium') can occur under
                            # several genera; only name and lineage together are one species
                            sotu_comp_tax = seq_header.taxonomy.full_tax.lower()

                        map_set.add((str(sotu_comp_tax), str(seq_header.seq_id)))
                    else:
                        ticlust_logger.warning(
                            "Sequence %s is not known upto species level."
                            " It won't be included in SOTU/ZOTU map.",
                            str(seq_header.seq_id)
                        )
                curr_line = fasta.readline().strip()
        return sorted(map_set, key=lambda pair: (id_sort_key(pair[0]), id_sort_key(pair[1])))

    def append_non_bacteria_seqs(self, fasta_file_path: pl.Path) -> None:
        """
        Writes every input sequence whose Domain is not exactly 'Bacteria' (Archaea, Eukaryota,
        unclassified, ...), so each sequence ends up either here or among the clustered bacteria.
        """
        non_bacteria_seqs = [
            seq for seq in self.fasta_file.get_sequences() if seq.header.taxonomy.domain != 'Bacteria'
        ]
        ticlust_logger.info(
            "Appending %s non-bacteria sequences to the output fasta.", str(len(non_bacteria_seqs))
        )
        with open(fasta_file_path, 'a', encoding='utf-8') as fasta:
            for seq in non_bacteria_seqs:
                fasta.write(str(seq) + '\n')

    def __species_zotus_pair_to_dict(self, sotu_zotu_map_pairs: List[Tuple[str, str]]) -> dict:
        """
        Groups the zOTUs by species and returns {SOTU ID: [zOTU, ...]}. SOTUs made by TIClust
        keep their ID. A species that already had a real name in the input (e.g.
        'Escherichia coli', one per lineage) gets the next free SOTU<n> ID, ordered by its lowest zOTU.
        """
        species_zotus = defaultdict(list)
        for species, zotu in sotu_zotu_map_pairs:
            species_zotus[species].append(zotu)
        made_up = re.compile(MADE_UP_PREFIX['species'] + r"(\d+)", re.IGNORECASE)
        used_numbers = [
            int(match.group(1)) for match in (made_up.fullmatch(name) for name in species_zotus) if match
        ]
        next_number = max(used_numbers + [self.id_offsets['species']], default=0) + 1
        named = sorted(
            (name for name in species_zotus if not made_up.fullmatch(name)),
            key=lambda name: min(id_sort_key(zotu) for zotu in species_zotus[name])
        )
        sotu_ids = {name: f"{MADE_UP_PREFIX['species']}{number}" for number, name in enumerate(named, next_number)}
        return {sotu_ids.get(name, name): zotus for name, zotus in species_zotus.items()}

    def get_sotu_table_lines(
            self,
            sotu_zotu_map: List[Tuple[str, str]],
            known_species_fasta: pl.Path) -> Dict[str, Tuple[str, List[int], str]]:
        """
        It returns the lines of the SOTU table. Each line is a tuple of
         SOTU, (centroid ZOTU, counts, taxonomy)
        """
        if self.zotu_table is None:
            ticlust_logger.warning(
                "ZOTU table is not provided."
                "Skipping the SOTU table generation."
            )
            return {}

        known_species_fasta = pl.Path(known_species_fasta).resolve()
        known_species_fasta = TaxedFastaFile(known_species_fasta, self.tax_cls)
        sotu_to_zotu_map = self.__species_zotus_pair_to_dict(sotu_zotu_map)
        sotu_to_line_map = {}
        for sotu, zotus in sotu_to_zotu_map.items():
            collapsed_zotu_line = self.zotu_table.collapse_zotu_groups(zotus)
            sotu_to_line_map[sotu] = collapsed_zotu_line
        new_sotu_to_line_map = {}
        for sotu, (cent_z, counts, _) in sotu_to_line_map.items():
            new_sotu_to_line_map[cent_z] = (
                sotu,
                counts,
                known_species_fasta.get_seq_by_seq_id([cent_z])[0].header.taxonomy.full_tax
            )
        sotu_to_line_map = new_sotu_to_line_map
        return sotu_to_line_map

    def deflate_zotu_table(
            self,
            known_species_fasta: pl.Path) -> None:
        """
        It deflates the zOTU table to the SOTU table. SOTUs might be actual species or SOTUs
        """
        known_species_fasta = pl.Path(known_species_fasta).resolve()
        if self.zotu_table is None or not known_species_fasta.is_file():
            ticlust_logger.warning(
                "ZOTU table or known species fasta file is not provided. Skipping the deflation."
            )
            return None

        species_zotus_map: List[Tuple[str, str]] = self.get_sotu_zotu_map(
            known_species_fasta, tax_cls=self.tax_cls
        )
        sotu_zotu_map = species_zotus_map
        sotu_to_line_map = self.get_sotu_table_lines(sotu_zotu_map, known_species_fasta)
        sotu_df = pd.DataFrame(
            columns=["#SOTU"] + self.zotu_table.sample_ids + ["Taxonomy"]
        )
        for sotu, counts, tax in sorted(sotu_to_line_map.values(), key=lambda line: id_sort_key(line[0])):
            # write the line to the dataframe
            sotu_df.loc[sotu] = [sotu] + counts + [tax]
        if not sotu_df.empty:
            sotu_df.to_csv(self.sotu_table_path, sep='\t', index=False)
        else:
            ticlust_logger.warning("No SOTUs found. The SOTU table won't be generated.")

        return None

    def update_zotu_table_taxonomy(
        self,
        known_species_fasta: pl.Path,
        non_bact_fasta: pl.Path
        ) -> None:
        """
        It updates the ZOTU table with the taxonomy of the SOTUs.
        """
        if self.zotu_table is None or not known_species_fasta.is_file():
            ticlust_logger.info(
                "ZOTU table or known species fasta file is not provided."
                " Skipping the ZOTU table taxonomy update."
            )
            return None
        all_known_species_fasta_obj = TaxedFastaFile(known_species_fasta, self.tax_cls)
        seq_id_tax_map = all_known_species_fasta_obj.get_seq_id_tax_map()
        seq_id_str_tax_map = {
            seq_id.id_str: tax.full_tax for seq_id, tax in seq_id_tax_map.items()
        }
        # non_bact_fasta
        non_bact_fasta = TaxedFastaFile(non_bact_fasta, self.tax_cls)
        non_bact_seq_id_tax_map = non_bact_fasta.get_seq_id_tax_map()
        non_bact_seq_id_str_tax_map = {
            # NOTE: full_tax forces the taxonomy to all ranks (7, or 8 with SILVA >= 144)
            seq_id.id_str: tax.full_tax for seq_id, tax in non_bact_seq_id_tax_map.items()
        }
        # only bacterial ZOTU table
        self.zotu_table.update_taxonomy(
            list(seq_id_str_tax_map.items()),
            self.zotu_table_bact_file,
            tax_cls=self.tax_cls
        )
        # all zotus with full taxonomy
        if len(non_bact_seq_id_str_tax_map) > 0:
            non_bact_seq_id_str_tax_map.update(seq_id_str_tax_map)
            self.zotu_table.update_taxonomy(
                list(non_bact_seq_id_str_tax_map.items()),
                self.zotu_table_full_tax_file,
                tax_cls=self.tax_cls
            )
        return None

    def extract_sotu_fasta_file(
            self,
            known_species_fasta: pl.Path) -> None:
        """
        It extracts the sequences of the SOTUs from the source fasta file and
         writes them to a new file.
        """
        known_species_fasta = pl.Path(known_species_fasta).resolve()
        known_species_fasta_obj = TaxedFastaFile(known_species_fasta, self.tax_cls)
        species_zotus_map: List[Tuple[str, str]] = self.get_sotu_zotu_map(
            known_species_fasta, tax_cls=self.tax_cls
        )
        sotu_zotu_map = species_zotus_map
        sotu_to_line_map = self.get_sotu_table_lines(sotu_zotu_map, known_species_fasta)
        with open(self.sotu_fasta_path, 'w', encoding='utf-8') as sotu_fasta:
            for cent_z, (sotu, _, tax) in sorted(sotu_to_line_map.items(), key=lambda item: id_sort_key(item[1][0])):
                curr_seq = known_species_fasta_obj.get_seq_by_seq_id([cent_z])[0]
                # the full path, so a finished output file (with NA-Phylum etc.) gives the same result
                sotu_fasta.write(f">{sotu} {Taxonomy.tax_tag}{tax}\n{curr_seq.sequence}\n")

    def finalize_outputs(self) -> None:
        """
        Last step of run(), after all clustering. In every output file with taxonomy:
        placeholders like 'NA_phylum__Bacteria' (needed while clustering) become 'NA-Phylum',
        every taxonomy gets exactly 7 ranks, and records are sorted by ID. With 8 ranks
        (SILVA >= 144) the full result is also written as '<name>-8Levels.<ext>'
        (exactly 8 ranks), and the normal files get the Kingdom taken out.
        """
        eight_ranks = self.tax_cls is Taxonomy8
        for path in (
                self.tic_output_fasta_path,
                self.sotu_fasta_path,
                self.non_bact_fasta_path,
                self.sotu_table_path,
                self.zotu_table_bact_file,
                self.zotu_table_full_tax_file):
            if not path.is_file():
                continue
            if eight_ranks:
                eight_level_path = path.with_name(f"{path.stem}-8Levels{path.suffix}")
                self._rewrite_taxonomies(path, eight_level_path, drop_kingdom=False)
            self._rewrite_taxonomies(path, path, drop_kingdom=eight_ranks)

    def _format_taxonomy(self, tax_str: str, drop_kingdom: bool) -> str:
        n_ranks = self.tax_cls.complete_taxonomy_length
        ranks = [na_filler_to_placeholder(rank.strip()) for rank in tax_str.strip().rstrip(';').split(';')]
        ranks = (ranks + [''] * n_ranks)[:n_ranks]
        if drop_kingdom:
            del ranks[self.tax_cls.level_tax_map.index('kingdom')]
        return ';'.join(ranks)

    def _rewrite_taxonomies(self, src_path: pl.Path, dest_path: pl.Path, drop_kingdom: bool) -> None:
        with open(src_path, 'r', encoding='utf-8') as src_fio:
            lines = [line.rstrip("\n") for line in src_fio if line.strip()]
        if not lines:
            out_lines = []
        elif src_path.suffix == '.fasta':
            records = []
            for line in lines:
                if line.startswith('>'):
                    match = Taxonomy.tax_regex.search(line)
                    if match:
                        line = (
                            line[:match.start('tax')]
                            + self._format_taxonomy(match.group('tax'), drop_kingdom)
                            + line[match.end('tax'):]
                        )
                    records.append([line])
                elif records:
                    records[-1].append(line)
            records.sort(key=lambda record: id_sort_key(SeqID(record[0]).id_str))
            out_lines = [line for record in records for line in record]
        else:
            header, rows = lines[0], [line.split('\t') for line in lines[1:]]
            columns = [col.strip().lower() for col in header.split('\t')]
            if 'taxonomy' in columns:
                tax_ind = columns.index('taxonomy')
                for row in rows:
                    if tax_ind < len(row):
                        row[tax_ind] = self._format_taxonomy(row[tax_ind], drop_kingdom)
            rows.sort(key=lambda row: id_sort_key(row[0]))
            out_lines = [header] + ['\t'.join(row) for row in rows]
        with open(dest_path, 'w', encoding='utf-8') as dest_fio:
            dest_fio.write(''.join(line + '\n' for line in out_lines))

    def __del__(self):
        self.cleanup()

    def cleanup(self, full: bool = False):
        if full and hasattr(self, 'tic_wd'):
            shutil.rmtree(self.tic_wd, ignore_errors=True)
        if hasattr(self, 'uclust_wd'):
            shutil.rmtree(self.uclust_wd, ignore_errors=True)
        if getattr(self, '_input_copy_dir', None):
            shutil.rmtree(self._input_copy_dir, ignore_errors=True)

    def __enter__(self):
        return self

    # when the object is deleted, the temporary directory should be deleted
    def __exit__(self, exc_type, exc_value, traceback) -> None:
        full_cleanup = False
        if exc_type is not None:
            ticlust_logger.error("An error occurred while running TIC. Error: %s", exc_value)
            full_cleanup = True
        self.cleanup(full=full_cleanup)
