# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
# http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

import atexit
import datetime
import hashlib
import math
import shutil
import os
from pathlib import Path
import re
import sys
import json

import yaml

from rdkit import Chem, Geometry
from gemmi import cif

_DATETIME_FORMAT = "%Y-%m-%d %H:%M:%S"


class Constants:
    EVENT_TABLE_DTAG = "dtag"
    EVENT_TABLE_EVENT_IDX = "event_idx"
    EVENT_TABLE_X = "x"
    EVENT_TABLE_Y = "y"
    EVENT_TABLE_Z = "z"
    EVENT_TABLE_BDC = "1-BDC"
    PROCESSED_DATASETS_DIR = "processed_datasets"
    EVENT_MAP_TEMPLATES = [
        "{dtag}-event_{event_idx}_1-BDC_{bdc}_map.ccp4",
        "{dtag}-event_{event_idx}_1-BDC_{bdc}_map.native.ccp4",
    ]
    ASSEMBLIES_FILENAME = "assemblies.yaml"
    METADATA_XTAL_FILENAME = "meta_collator{}.yaml"
    METADATA_COLLATOR_FILENAME = "meta_collator.yaml"
    METADATA_ALIGN_FILENAME = "meta_aligner.yaml"
    VERSION_DIR_PREFIX = "upload_"
    DEFAULT_SOAKDB_PATH = "processing/database/soakDBDataFile.sqlite"
    DEFAULT_MODEL_BUILDING_DIR = "processing/analysis/model_building"
    DEFAULT_SEQUENCES_DIR = "processing/analysis/sequences"
    DEFAULT_SEQUENCES_FILE = "default.fa"
    CONFIG_INPUTS = "inputs"
    CONFIG_TYPE = "type"
    CONFIG_DIR = "dir"
    CONFIG_CWD = "collator_cwd"
    CONFIG_CONFIG_FILE = "collator_config_file"
    CONFIG_SOAKDB = "soakdb"
    CONFIG_TYPE_MODEL_BUILDING = "model_building"
    CONFIG_TYPE_MANUAL = "manual"
    CONFIG_BASE_DIR = "base_dir"
    CONFIG_OUTPUT_DIR = "output_dir"
    CONFIG_TARGET_NAME = "target_name"
    CONFIG_REF_DATASETS = "ref_datasets"
    CONFIG_EXCLUDE = 'exclude'
    CONFIG_CODE_PREFIX = 'code_prefix'
    CONFIG_CODE_PREFIX_TOOLTIP = 'code_prefix_tooltip'
    CONFIG_PANDDAS_EVENT_FILES = "panddas_event_files"
    CONFIG_OVERRIDES = "overrides"
    CONFIG_COVALENT = "covalent"
    CONFIG_STATUSES = "statuses"
    CONFIG_SEQUENCES = "sequences"
    CONFIG_SEQUENCE = "sequence"
    CONFIG_DEFAULT = "default"
    CONFIG_VARIANTS = "variants"
    CONFIG_CRYSTALS = "crystals"
    META_RUN_ON = "run_on"
    META_INPUT_DIRS = "input_dirs"
    META_VERSION_NUM = "version_number"
    META_VERSION_DIR = "version_dir"
    META_PREV_VERSION_DIRS = "previous_version_dirs"
    META_LAST_UPDATED = "last_updated"
    META_REFINEMENT_OUTCOME = "refinement_outcome"
    META_STATUS = "status"
    META_STATUS_SUPERSEDED = "superseded"
    META_STATUS_UNCHANGED = "unchanged"
    META_STATUS_NEW = "new"
    META_STATUS_DEPRECATED = "deprecated"
    META_STATUS_REASON = "status_reason"
    META_EXClUDES = "excluded_crystals"
    META_XTALS = "crystals"
    META_REFERENCE = "reference"
    META_FILE = "file"
    META_SHA256 = "sha256"
    META_SOURCE_FILE = "source_file"
    META_XTAL_FILES = "crystallographic_files"
    META_ALIGNED_FILES = "aligned_files"
    META_REFERENCE_ALIGNMENTS = "reference_aligned_files"
    META_XTAL_PDB = "xtal_pdb"
    META_XTAL_MTZ = "xtal_mtz"
    META_XTAL_CIF = "ligand_cif"
    META_LIGANDS = "ligands"
    META_SMILES = "smiles"
    META_BINDING_EVENT = "ligand_binding_events"
    META_PANDDAS_MISSING_OK = "panddas_missing_ok"
    CONFIG_MTZ_MISSING_OK = "mtz_missing_ok"
    META_PROT_MODEL = "model"
    META_PROT_CHAIN = "chain"
    META_PROT_RES = "res"
    META_PROT_ALTLOC = 'altloc'
    META_PROT_NAME = "name"
    META_PROT_INDEX = "index"
    META_PROT_BDC = "bdc"
    META_AIGNED_STRUCTURE = "structure"
    META_AIGNED_ARTEFACTS = "artefacts"
    META_AIGNED_EVENT_MAP = "event_map"
    META_AIGNED_X_MAP = "sigmaa_map"
    META_AIGNED_DIFF_MAP = "diff_map"
    META_AIGNED_CRYSTALLOGRAPHIC_EVENT_MAP = "event_map_crystallographic"
    META_AIGNED_CRYSTALLOGRAPHIC_X_MAP = "sigmaa_map_crystallographic"
    META_AIGNED_CRYSTALLOGRAPHIC_DIFF_MAP = "diff_map_crystallographic"
    META_CONFORMER_SITES = "conformer_sites"
    META_CONFORMER_SITE_NAME = "name"
    META_CONFORMER_SITE_REFERENCE_LIG = "lig_ref"
    META_CONFORMER_SITE_RESIDUES = "residues"
    META_CONFORMER_SITE_MEMBERS = "members"
    META_CANONICAL_SITES = "canon_sites"
    META_CANONICAL_SITE_REF_SUBSITE = "canon_site_ref_site"
    META_CANONICAL_SITE_CONFORMER_SITES = "canon_site_conf_sites"
    META_CANONICAL_SITE_RESIDUES = "site_residues"
    META_CANONICAL_SITE_MEMBERS = "site_members"
    META_XTALFORM_SITES = "xtalform_sites"
    META_XTALFORM_SITE_XTALFORM_ID = "xtalform_id"
    META_XTALFORM_SITE_CANONICAL_SITE_ID = "canon_site_id"
    META_XTALFORM_SITE_LIGAND_CHAIN = "lig_chain"
    META_XTALFORM_SITE_MEMBERS = "xtalform_members"
    META_ASSIGNED_XTALFORM = "assigned_xtalform"
    META_CHAIN = "chain"
    META_RESIDUE = "residue"
    META_DTAG = "dtag"
    META_XTALFORM_REFERENCE = "xtalform_ref"
    META_XTALFORM_SPACEGROUP = "xtalform_space_group"
    META_XTALFORM_CELL = "xtalform_cell"
    META_ASSEMBLIES_XTALFORMS = "assemblies_xtalforms"
    META_XTALFORMS = "crystalforms"
    META_ASSEMBLIES = "assemblies"
    META_ASSEMBLIES_CHAINS = "chains"
    META_PDB_APO = "pdb_apo"
    META_PDB_APO_SOLV = "pdb_apo_solv"
    META_PDB_APO_DESOLV = "pdb_apo_desolv"
    META_LIGAND_MOL = "ligand_mol"
    META_LIGAND_SDF = "ligand_sdf"
    META_LIGAND_PDB = "ligand_pdb"
    META_LIGAND_NAME = "ligand_name"
    META_LIGAND_SMILES_STRING = "ligand_smiles_string"
    META_LIGAND_SMILES = "ligand_smiles"
    META_TRANSFORMS = "transforms"
    META_TRANSFORMS_OBSERVATION_TO_CONFORMER_SITES = "observation_to_conformer"
    META_TRANSFORMS_CONFORMER_SITES_TO_CANON = "conformer_to_canon"
    META_TRANSFORMS_CANON_SITES_TO_GLOBAL = "canon_to_global"
    META_TRANSFORMS_GLOBAL_REFERENCE_CANON_SITE_ID = "global_reference_canon_site_id"
    META_CMPD_CODE = "compound_code"
    META_MODELED_SMILES_SOAKDB = "modeled_smiles_soakdb"
    META_MODELED_SMILES_CANON = "modeled_smiles_canon"
    META_SOAKED_SMILES_SOAKDB = "soaked_smiles_soakdb"
    META_SOAKED_SMILES_CANON = "soaked_smiles_canon"
    META_GIT_INFO = "xca_git_info"
    META_GIT_INFO_URL = "origin_url"
    META_GIT_INFO_BRANCH = "branch"
    META_GIT_INFO_SHA = "sha"
    META_GIT_INFO_TAG = "tag"
    META_GIT_INFO_DIRTY = "dirty"
    META_CODE_PREFIX = "code_prefix"
    META_CODE_PREFIX_TOOLTIPS = "code_prefix_tooltips"
    META_DATA_FORMAT_VERSION = "data_format_version"
    SOAKDB_XTAL_NAME = "CrystalName"
    SOAKDB_COL_PDB = "RefinementBoundConformation"
    SOAKDB_COL_MTZ_LATEST = "RefinementMTZ_latest"
    SOAKDB_COL_MTZ_FREE = "RefinementMTZfree"
    SOAKDB_COL_CIF = "RefinementCIF"
    SOAKDB_COL_LAST_UPDATED = "LastUpdatedDate"
    SOAKDB_COL_REFINEMENT_OUTCOME = "RefinementOutcome"
    SOAKDB_COL_COMPOUND_CODE = "CompoundCode"
    SOAKDB_COL_COMPOUND_SMILES = "CompoundSMILES"
    SOAKDB_COL_REFINEMENT_MMCIF_MODEL_LATEST = "RefinementMMCIFmodel_latest"
    SOAKDB_COL_DATA_PROCESSING_PROGRAM = "DataProcessingProgram"
    SOAKDB_COL_DATA_PROCESSING_PATH_TO_LOGFILE = "DataProcessingPathToLogfile"
    SOAKDB_VALUE_BUSTER = 'Buster'
    SOAKDB_VALUE_REFMAC = 'Refmac'
    CRYSTAL_NEW = "crystal_new"
    PREVIOUS_OUTPUT_DIR = ""
    ENV_XCA_GIT_REPO = "XCA_GIT_REPO"


BOND_TYPES = {
    'single': Chem.rdchem.BondType.SINGLE,
    'double': Chem.rdchem.BondType.DOUBLE,
    'triple': Chem.rdchem.BondType.TRIPLE,
    'aromatic': Chem.rdchem.BondType.AROMATIC,
    'deloc': Chem.rdchem.BondType.SINGLE,
    'sing': Chem.rdchem.BondType.SINGLE,
    'doub': Chem.rdchem.BondType.DOUBLE,
    'trip': Chem.rdchem.BondType.TRIPLE,
}


class Logger:
    """
    Logger class that allows to write lines to the console and/or a file.
    """

    def __init__(self, logfile=None, console=sys.stderr, level=0):
        """

        :param logfile: The name of a file to log to. If none then messages are not written to a file
        :param console: Whether to write messages to the console. The default is to write to sys.stderr, but you can
        specify sys.stdout or None instead.
        :param level: What types of message to log. 0 = everything, 1 = WARNING and ERROR, 2 = ERROR only
        """
        self.console = console
        self.level = 0
        self.infos = []
        self.warnings = []
        self.errors = []
        if logfile:
            self.logfile = open(logfile, "w")
            self.logfilename = logfile
            self.closed = False
        else:
            self.logfile = None
            self.logfilename = None
            self.closed = True
        atexit.register(self.close)
        x = datetime.datetime.now()
        self.log("initialising logging at level {} at {}".format(level, x), level=0)
        self.level = level

    def close(self):
        if self.logfile and not self.closed:
            self.logfile.close()
            self.closed = True

    def info(self, *args, **kwargs):
        self.log(*args, level=0, **kwargs)

    def warn(self, *args, **kwargs):
        self.log(*args, level=1, **kwargs)

    def error(self, *args, **kwargs):
        self.log(*args, level=2, **kwargs)

    def log(self, *args, level=0, **kwargs):
        """
        Log output to STDERR and/or the specified log file
        :param args: arguments to log
        :param level: 0 = INFO, 1 = WARNING, 2 = ERROR
        :param kwargs: kwargs to send to the print() statement
        :return:
        """

        msg = " ".join([str(s) for s in args])

        if level == 0:
            self.infos.append(msg)
        elif level == 1:
            self.warnings.append(msg)
        elif level == 2:
            self.errors.append(msg)

        if level >= self.level:
            if level == 0:
                key = "INFO:"
            elif level == 1:
                key = "WARN:"
            elif level == 2:
                key = "ERROR:"
            else:
                key = None
            if self.console:
                print(key, *args, file=self.console, **kwargs)
            if self.logfile:
                print(key, *args, file=self.logfile, **kwargs)

        # this is a hack to display messages coming from the server
        # that are already prefixed with error level. not sure atm how
        # to best integrate this with xca logging system
        if level == -1:
            if self.console:
                print(*args, file=self.console, **kwargs)
            if self.logfile:
                print(*args, file=self.logfile, **kwargs)

    def get_num_messages(self):
        return len(self.infos), len(self.warnings), len(self.errors)

    def report(self):
        """
        Write out a summary of the warnings and errors
        :return:
        """
        if self.warnings:
            print(
                "*********** CAUTION:",
                len(self.warnings),
                "warnings were generated. See above for context ***********",
            )
            for msg in self.warnings:
                print("WARN:", msg)

        if self.errors:
            print("*********** CAUTION:", len(self.errors), "errors were generated. See above for context ***********")
            for msg in self.errors:
                print("ERROR:", msg)


LOG = None


def create_singleton_logger(log_file, log_level):
    """
    Create a singleton logger. This should only be called once. Use get_singleton_logger() to get the logger once it
    has been created.
    :param log_file: The file for the log contents
    :param log_level: The log level
    :return:
    """
    global LOG
    if LOG is None:
        LOG = Logger(logfile=log_file, level=log_level)
    else:
        LOG.warn("create_singleton_logger() should only be called once. This call will be ignored")
    return LOG


def get_singleton_logger(warn=True):
    """
    Get the singleton logger. Create if first by using create_singleton_logger().
    :param warn: emit a warning if the logger has not yet been explicitly created.
        Pass False for entrypoints that deliberately rely on the default
        (console) logger, e.g. when there is no fixed working dir for a log file.
    :return:
    """
    global LOG
    if LOG is None:
        LOG = Logger()
        if warn:
            LOG.warn(
                "Logger has not been created, so default logger is used. "
                + "Please use create_singleton_logger() to create the required logger."
            )
    return LOG


def log_info(*args, **kwargs):
    if LOG is not None:
        LOG.info(*args, **kwargs)


def log_warn(*args, **kwargs):
    if LOG is not None:
        LOG.warn(*args, **kwargs)


def log_error(*args, **kwargs):
    if LOG is not None:
        LOG.error(*args, **kwargs)


def gen_sha256(file):
    sha256_hash = hashlib.sha256()
    with open(file, "rb") as f:
        for byte_block in iter(lambda: f.read(4096), b""):
            sha256_hash.update(byte_block)
    return sha256_hash.hexdigest()


def to_datetime(datetime_str):
    datetime_object = datetime.datetime.strptime(datetime_str, _DATETIME_FORMAT)
    return datetime_object


def read_config_file(filename):
    filename = str(filename)  # in case it's a path
    if os.path.isfile(filename):
        if filename.endswith(".yaml"):
            with open(filename, "r") as stream:
                config = yaml.safe_load(stream)
                return config
        elif filename.endswith(".json"):
            with open(filename, "r") as stream:
                config = json.load(stream)
                return config
        else:
            raise ValueError("Only .json or .yaml files are supported. {} was specified".format(filename))
    else:
        msg = "Config file {} not found".format(filename)
        raise ValueError(msg)


def find_soakdb_file(input):
    return find_path(input, Constants.CONFIG_SOAKDB, default=Constants.DEFAULT_SOAKDB_PATH)


def find_property(my_dict, key, default=None):
    if key in my_dict:
        v = my_dict[key]
        # value can be None if the YAML tag is defined but has no values
        if v is None:
            return default
        else:
            return v
    else:
        return default


def find_path(my_dict, key, default=None):
    value = find_property(my_dict, key, default=default)
    if value:
        return Path(value)
    else:
        return default


def make_path_relative(p: Path):
    if p.is_absolute():
        return p.relative_to("/")
    else:
        return p


def expand_path(p1, p2, expand=True):
    if expand and p1:
        return p1 / make_path_relative(p2)
    else:
        return p2


def gen_mols_from_cif(cif_file):
    """
    If the CIF file contains a block named 'comp_list' then that is inspected
    for the names of the molecules that should be read.
    If that block is not present then it is assumed that the CIF contains just a
    single block that is the molecule.

    :param cif_file: The CIF file to read
    :return: A list of molecules found in the CIF
    """
    doc = cif.read(str(cif_file))

    ligand_blocks = []
    list_block = doc.find_block('comp_list')
    if list_block:  # seems to be a multi-ligand CIF
        components = list_block.find_loop('_chem_comp.id')
        for component in components:
            block = doc.find_block('comp_' + str(component))
            ligand_blocks.append(block)
    else:  # seems to be a single ligand CIF
        block = doc.sole_block()
        ligand_blocks.append(block)

    # print('Found', len(ligand_blocks), 'ligand blocks')

    mols = []
    for block in ligand_blocks:
        mol = Chem.RWMol()
        conf = Chem.Conformer()

        comp_ids = block.find_loop('_chem_comp_atom.comp_id')
        atom_ids = block.find_loop('_chem_comp_atom.atom_id')
        atom_symbols = block.find_loop('_chem_comp_atom.type_symbol')
        # coordinates are sometimes called "x" and sometimes "model_Cartn_x" etc.
        x = block.find_loop('_chem_comp_atom.x')
        if not x:
            x = block.find_loop('_chem_comp_atom.model_Cartn_x')
        y = block.find_loop('_chem_comp_atom.y')
        if not y:
            y = block.find_loop('_chem_comp_atom.model_Cartn_y')
        z = block.find_loop('_chem_comp_atom.z')
        if not z:
            z = block.find_loop('_chem_comp_atom.model_Cartn_z')
        charges = [0] * len(atom_ids)
        if block.find_loop('_chem_comp_atom.charge'):
            charges = list(block.find_loop('_chem_comp_atom.charge'))
        elif block.find_loop('_chem_comp_atom.partial_charge'):
            charges = list(block.find_loop('_chem_comp_atom.partial_charge'))

        atoms = {}
        fractional_charges = {}
        ligand_name = None
        coords_ok = True
        for name, s, id, px, py, pz, charge in zip(comp_ids, atom_symbols, atom_ids, x, y, z, charges):
            # sometimes that atom ids are wrapped in double quotes
            if ligand_name is None:
                ligand_name = name
            elif name != ligand_name:
                log_info(
                    "WARNING: ligand name has changed from {} to {}. Old name will be used.".format(ligand_name, name)
                )

            id = strip_quotes(id)

            if len(s) == 2:
                s = s[0] + s[1].lower()

            atom = Chem.Atom(s)
            charge = float(charge)
            whole = is_whole_charge(charge)
            if whole:
                atom.SetFormalCharge(round(charge))
            atom.SetProp('atom_id', id)
            idx = mol.AddAtom(atom)
            if not whole:
                # placed once the deloc bonds are known - see place_fractional_charges()
                fractional_charges[idx] = charge
            atom.SetIntProp('idx', idx)
            atoms[id] = atom

            try:
                point = Geometry.Point3D(float(px), float(py), float(pz))
                conf.SetAtomPosition(idx, point)
            except:
                coords_ok = False

        atom1 = block.find_loop('_chem_comp_bond.atom_id_1')
        atom2 = block.find_loop('_chem_comp_bond.atom_id_2')
        bond_type = block.find_loop('_chem_comp_bond.type')
        if not bond_type:
            bond_type = block.find_loop('_chem_comp_bond.value_order')

        deloc_bonds = []
        try:
            for a1, a2, bt in zip(atom1, atom2, bond_type):
                idx1 = atoms[strip_quotes(a1)].GetIntProp('idx')
                idx2 = atoms[strip_quotes(a2)].GetIntProp('idx')
                mol.AddBond(idx1, idx2, BOND_TYPES[bt.lower()])
                if bt.lower() == 'deloc':
                    deloc_bonds.append((idx1, idx2))
        except:
            print('CIF file')
            print(cif_file)
            print('Ligand')
            print(ligand_name)
            print('atoms')
            print(atoms)
            print('comp ids')
            print(comp_ids)
            print('atom symbols')
            print(atom_symbols)
            print('atom ids')
            print(atom_ids)
            print('x')
            print(x)
            print('y')
            print(y)
            print('z')
            print(z)
            print('charges')
            print(charges)
            raise Exception

        if fractional_charges:
            place_fractional_charges(mol, fractional_charges, deloc_bonds, ligand_name, cif_file)

        Chem.SanitizeMol(mol)
        if coords_ok:
            mol.AddConformer(conf)
            Chem.AssignStereochemistryFrom3D(mol)
        else:
            msg = "3D coordinates missing for ligand {} in {}, stereochemistry may be incorrect".format(
                ligand_name, cif_file
            )
            log_warn(msg)

        mol = Chem.RemoveAllHs(mol)

        mol.SetProp('_Name', ligand_name)

        mols.append(mol)

    return mols


# how far a charge read from a CIF may be from a whole number and still be treated as one
CHARGE_TOLERANCE = 0.05


def is_whole_charge(charge):
    return abs(charge - round(charge)) <= CHARGE_TOLERANCE


def place_fractional_charges(mol, fractional_charges, deloc_bonds, ligand_name, cif_file):
    """
    A formal charge must be a whole number, but a CIF may spread a charge over a delocalised group,
    e.g. -0.5 on each O of a carboxylate. Rounding each atom's charge loses it (round(-0.5) == 0), so
    instead the atoms joined by deloc bonds are grouped, their fractional charges summed, and the
    whole-number total is placed on the first of those atoms in CIF order. A fractional charge that
    does not sum to a whole number within its group is a partial charge rather than a formal one,
    and is ignored.

    :param mol: The RWMol, whose atoms with a fractional charge in the CIF have no formal charge set
    :param fractional_charges: dict of atom index to the fractional charge read from the CIF
    :param deloc_bonds: list of (atom index, atom index) tuples, one for each deloc bond
    :param ligand_name: The ligand name, for the warning message
    :param cif_file: The CIF file, for the warning message
    """
    neighbours = {}
    for idx1, idx2 in deloc_bonds:
        neighbours.setdefault(idx1, []).append(idx2)
        neighbours.setdefault(idx2, []).append(idx1)

    done = set()
    for start in sorted(fractional_charges):
        if start in done:
            continue
        # every atom that can be reached from this one through deloc bonds
        group = {start}
        todo = [start]
        while todo:
            for idx in neighbours.get(todo.pop(), []):
                if idx not in group:
                    group.add(idx)
                    todo.append(idx)
        done |= group

        charged = sorted(idx for idx in group if idx in fractional_charges)
        total = sum(fractional_charges[idx] for idx in charged)
        if is_whole_charge(total):
            mol.GetAtomWithIdx(charged[0]).SetFormalCharge(round(total))
        else:
            atom_ids = [mol.GetAtomWithIdx(idx).GetProp('atom_id') for idx in charged]
            log_warn(
                "fractional charges on atoms {} of ligand {} in {} do not sum to a whole number, so are ignored".format(
                    atom_ids, ligand_name, cif_file
                )
            )


def strip_quotes(val):
    if val[0] == '"':
        val = val[1:]
    if val[-1] == '"':
        val = val[:-1]
    return val


def parse_compound_smiles(val: str):
    result = []
    tokens1 = val.strip().split(';')
    for token1 in tokens1:
        tokens2 = token1.strip().split(' ')
        result.append(tokens2)
    return result


# the integer part is the major version number (increment when the data format changes in an incompatible way)
# the decimal part is the minor version number (something changed in XCA but does not impact the data format)
DATA_FORMAT_VERSION = 3.1


def get_major_data_format_version():
    my_major_ver = math.floor(DATA_FORMAT_VERSION)
    return int(my_major_ver)


def check_data_format_version(ver_to_check):
    """
    Check the data format version
    :param ver_to_check: the version of an older XCA run
    :return: -1 if the major version has changed, +1 if the minor version has changed, 0 if the version is unchanged
    """
    my_major_ver = math.floor(DATA_FORMAT_VERSION)
    check_major_ver = math.floor(ver_to_check)
    if my_major_ver > check_major_ver:
        return -1
    if DATA_FORMAT_VERSION == ver_to_check:
        return 0
    else:
        return 1


def copy_log_file(log_file, to_path):
    """
    Keep a copy of a log file.

    :param log_file: The log file
    :param to_path: Where to copy it to. This can be the log file itself, if run from inside that directory
    """
    to_path = Path(to_path)
    if to_path.exists() and to_path.samefile(log_file):
        return
    print("copying log file", log_file, "to", to_path)
    if not shutil.copy2(log_file, to_path):
        print("Failed to copy log file {} to {}".format(log_file, to_path))


def _verify_working_dir(working_dir):
    """
    Verifies that we can work out what the real working dir is. Preferably the user has specified it correctly,
    but we allow then to specify one or 2 levels down from this.

    :param working_dir: The working dir specified by the user
    :return: The actual working dir, or None if we can't work it out
    """
    print("Trying", working_dir, "as working dir")

    if not working_dir.is_dir():
        print("Working dir {} does not exist".format(working_dir))
        exit(1)

    current_dir = working_dir.joinpath('upload-current')
    if current_dir.is_symlink():
        return working_dir
    else:
        # check if working dir is already one or 2 levels under where it really needs to be
        working_dir = working_dir.parent
        current_dir = working_dir.joinpath('upload-current')
        if current_dir.is_symlink():
            print(
                "WARNING: you seem to have specified a directory one level under the true working dir. Using",
                working_dir,
            )
            return working_dir
        working_dir = working_dir.parent
        current_dir = working_dir.joinpath('upload-current')
        if current_dir.is_symlink():
            print(
                "WARNING: you seem to have specified a directory two levels under the true working dir. Using",
                working_dir,
            )
            return working_dir
        else:
            return None


def collect_manual_files(manual_input_path: Path):
    data = {}
    for child in manual_input_path.iterdir():
        if child.is_file():
            key = child.stem
            if key in data:
                t = data[key]
            else:
                t = [None, None, None]
                data[key] = t
            if child.suffix == ".pdb":
                t[0] = child
            if child.suffix == ".mtz":
                t[1] = child
            if child.suffix == ".cif":
                t[2] = child

    for k in list(data.keys()):
        if data[k][0] is None:
            del data[k]

    return data


def sequence_file_paths(input_yaml):
    """
    The FASTA files declared for an input, as paths relative to the input's dir. The copier uses this to
    know what to copy; read_sequences() resolves the same paths when it reads them, so the two agree on
    where the files live.

    :param input_yaml: the input section of config.yaml
    :return: list of paths relative to the input's dir, empty if the input declares no sequences
    """
    sequences = input_yaml.get(Constants.CONFIG_SEQUENCES)
    if not sequences:
        return []

    seq_dir = Path(sequences.get(Constants.CONFIG_DIR, Constants.DEFAULT_SEQUENCES_DIR))
    paths = [seq_dir / sequences.get(Constants.CONFIG_DEFAULT, Constants.DEFAULT_SEQUENCES_FILE)]
    for variant in sequences.get(Constants.CONFIG_VARIANTS) or []:
        name = variant.get(Constants.CONFIG_SEQUENCE)
        if name:
            p = seq_dir / name
            if p not in paths:
                paths.append(p)
    return paths


def read_sequences(base_p, input_yaml, fatal=True):
    """
    Read the sequence definitions for an input.

    :param base_p: the base dir the input's dir is relative to
    :param input_yaml: the input section of config.yaml
    :param fatal: if True a missing sequences section or FASTA file terminates the process, if False it is
        reported as a warning and (None, {}) is returned. The collator uses fatal=False as sequences are
        optional there, pdb_deposition needs them so uses the default.
    :return: tuple of (default chain->(entity, seq) dict, dict of crystal name -> that crystal's variant dict)
    """
    log = get_singleton_logger()
    dir1 = input_yaml.get(Constants.CONFIG_DIR)
    sequences = input_yaml.get(Constants.CONFIG_SEQUENCES)
    xtal_to_seq = {}
    if not sequences:
        # note: sequences are only ever defined for model_building inputs, the config schema forbids them
        # on manual ones, so there is nothing to read and nothing to complain about in that case
        if input_yaml.get(Constants.CONFIG_TYPE) == Constants.CONFIG_TYPE_MODEL_BUILDING:
            if fatal:
                log.error('sequences definitions not found in config.yaml for input', dir1)
                exit(1)
            log.warn('sequences definitions not found in config.yaml for input', dir1)
        return None, xtal_to_seq

    dir2 = sequences.get(Constants.CONFIG_DIR, Constants.DEFAULT_SEQUENCES_DIR)
    seq_default = sequences.get(Constants.CONFIG_DEFAULT, Constants.DEFAULT_SEQUENCES_FILE)
    p = base_p / dir1 / dir2 / seq_default
    chain_seqs_default = read_fasta(p, fatal=fatal)
    if chain_seqs_default is None:
        return None, xtal_to_seq
    log.info('read default sequence', p, 'containing chains', ' '.join(chain_seqs_default.keys()))
    variants = sequences.get(Constants.CONFIG_VARIANTS)

    if variants:
        for variant in variants:
            seq = variant.get(Constants.CONFIG_SEQUENCE)
            p = base_p / dir1 / dir2 / seq
            chain_seqs_variant = read_fasta(p, fatal=fatal)
            if chain_seqs_variant is None:
                continue
            xtals = variant.get(Constants.CONFIG_CRYSTALS)
            for xtal in xtals:
                xtal_to_seq[xtal] = chain_seqs_variant
            log.info(
                'read variant sequence',
                p,
                'containing chains',
                ' '.join(chain_seqs_variant.keys()),
                'for crystals',
                ' '.join(xtals),
            )

    return chain_seqs_default, xtal_to_seq


def read_fasta(seq_p, fatal=True):
    """
    Read a FASTA file whose titles define the entity and its chains e.g. '> A AB' means entity A
    present as chains A and B.

    :param seq_p: path of the FASTA file
    :param fatal: if True a missing file terminates the process, if False it is reported as a warning
        and None is returned
    :return: dict keyed by chain name, values a tuple of (entity name, one letter sequence)
    """
    data = {}
    if not seq_p.is_file():
        log = get_singleton_logger()
        if fatal:
            log.error('sequence file', str(seq_p), 'not found')
            exit(1)
        log.warn('sequence file', str(seq_p), 'not found')
        return None

    with open(seq_p, 'rt') as f:
        entity_name = None
        chain_names = []
        entity_seq = ''
        for line in f:
            match = re.search(r'>\s*([A-Z])\s*([A-Z]+)', line)
            if match:
                # flush the record that has just ended before starting the new one
                for chain_name in chain_names:
                    data[chain_name] = (entity_name, entity_seq)
                entity_name = match.group(1)
                chain_names = list(match.group(2))
                entity_seq = ''
            else:
                entity_seq += line.strip()
        for chain_name in chain_names:
            data[chain_name] = (entity_name, entity_seq)

    return data


def main():
    print(_verify_working_dir(Path('data/std_test/lb32633-6_2024-11-22/upload-current/upload_1')))


if __name__ == "__main__":
    main()
