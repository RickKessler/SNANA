#!/usr/bin/env python
#
# Compute syst covariance matrices
#
# Jun 2017: Original script written by D.Scolnic for Pantheon
#
# Oct 2020: Re-written by S.Hinton for Pippin compatibility,
#            and unbinned option
#
# Dec 2020: R.Kessler, S.Hinton
#  Define JLA and BBC method. JLA is the legacy method with no changes.
#  BBC method updates:
#    + include optional COV_stat matrix
#    + set cov_syst=0 by ignoring key, or setting to null
#        (i.e., no longer need all-zero matrix)
#    + enable rebinning in c,x1,logmass space
#    + more clear table headers
#
# Feb 15 2021 RK
#    + new command line args to replace contents of input file.
#      The tricky one is -m --muopt to select only one MUOPT.
#
# May 14 2021 RK -
#   + fix bug in get_cov_from_covopt to allow pad spaces between [] terms.
#
# Aug 02 2021 Dillon
#    + update to handle option to subtract MUERR_VPEC
#
#
# Sep 22 2021 R.Kessler
#    + major overhaul to create a "standard" output under OUTDIR that is
#      intended for multiple cosmology fitting programs.
#      If COSMOMC_TEMPALTES_PATH is defined, the legacy /cosmomc
#      subDir is created as well.
#
# Oct 01 2021 R,Kessler
#    + create seprate write_HD_binned and write_HD_unbinned functions
#    + output HD is fitres format (same format as other SNANA codes)
#    + unbinned HD includes CID IDSURVEY MUERR_VPEC
#    + comment out df = df.set_index(["IDSURVEY", "CID"]) and pray
#
# Oct 6 2021: INFO.YML now includes ISDATA_REAL so that cosmology-fitting
#             programs can auto-detect real data and apply default blinding.
#             Only works on SALT2mu/BBC jobs run after Oct 6 2021.
#
# Nov 23 2021
#   + for unbinned replace MUERR -> MUERR_RENORM
#   + rebin working, but <z> still not quite right.
#
# Jan 20 2022: fix to work if there is no SYS_SCALE_FILE input
# Apr 22 2022: write standard cov matrix gzipped.
#              Cov for cosmomc still unzipped until somebody shows
#              that cosmomc can read gzip file.
#
# Apr 27 2022: reduce cov labels to new row and diag only ->
#               reduce output file size by ~50%
#
# Apr 30 2022: write MUERR_SYS = sqrt(COVSYS_DIAG) to hubble diagram
#              (diagnostic only; not used in cosmology fit)
#
# May 2 2022 A.Mitra: check for unitary matrix and pos-definite.
# Jul 19 2022 RK
#   + define INFO_YML_FILENAME as global
#   + write ISDATA_REAL flag to HD header
#
# Aug 2022 P. Armstrong: create hubble_diagram for systematics
#
# Sep 28 2022 RK -
#   + new optional inputs --sys_scale_file
#   + read optional 3rd arg to scale errors in COVOPTS
# Sep 30 2022 RK
#   + optional --yaml_file arg to communicate with sumbit_batch_jobs
#
# Oct 10 2022 A.Mitra and R.K.
#   + New input arguments --label_cov_rows with default = False.
#
# Oct 13 2022 RK
#   + for INFO.YAML, add HD file name and name of each covsys file.
#   + change cov format from 12.8f to 12.6e to get 7 digits of
#     precision instead of only 3 or 4 digits using 12.8f
#
# Nov 9 2022 RK
#   + replace zCMB with zHD in hubble_diagram.txt
#   + for unbinned, write correct zHEL (no vpec correction)
#   + write zHD and zHEL comments at top of hubble_diagram.txt
#
# Dec 7 2022 RK
#   + fix bug in prep_config(); affects pippin integration
#   + write SNANA_VERSION to INFO.YML file
#   + new --nosys arg
#
# Mar 08 2023 RK
#     - read VERSION_PHOTOMETRY from hubble diagram table header
#     - read cospar_biascor from sim-README
#     - write above info to INFO.YML (to pass on to cosmology fitting codes)
#
# Apr 05 2023 M.Vincenzi: update -H [HELP] on how to remove one syst.
#
# Jan 05 2024 RK
#   - write PROBIA_BEAMS to hubble diagram (for diagnostic)
#   - new input option --skip_invert_check
#   - break up python function(function) for matrices to avoid core dumps
#   - write cov with single write instead of separate f.write per element
#     [pand use compresslevel=6 for faster write]
#
# Jan 28 2024 RK
#   - skip tilde files and skip wfit_ files.
#
# Apr 27 2024 RK
#   - eanble writing covtot_inv_[nnn].txt files so that comsology fitting
#     can skip matrix inversion to save time. Beware that this doubles
#     disk space usage. New command line arg --write_mask_cov controls
#     which COV(s) are written to disk. Current default is to write both
#     covsys and covtot_inv.
#
# Jun 19 2024 RK
#   instead of replacing any 999.0 with NaN, replace specific columns
#   MUERR and MUDIFERR, which was the original intent so that lines
#   with NaN are later removed. The old logic was found to reject
#   valid rows (LSST-ELASTICC sims) where HOST_MAG_[band] = 999
#   due to non-detection.
#
# Jul 23 2024 RK
#   sort unbinned data frame by zHD,CID (instead of only CID) ;
#   see https://github.com/RickKessler/SNANA/issues/1390
#
# Nov 19 2024:
#   write output cov in chunks of 1 million elements to avoid excess memory consumption
#   for very large cov. Search for CHUNK
#
# Nov 2024: write SIZE_HD to INFO.YML and SIZE_COVMAT to --yaml_file
#
# Dec 04 2024: search for INPUT_KEYS_SNIaMODEL00 with two zeros instead of MODEL0
#
# Dec 29 2024: add few comments in get_cov_from_diff to remind how to treat
#              systematics that modify redshift.
#
# Jan 2 2025:
#   refactor to save memory by computing and deleteing cov contributions on-the-fly.
#   Also compute and delete covtot_inv during write stage.
#   Example: if there are 30 systematics and each cov is 2 GB, old code consumed
#     60 GB, while now it only needs 2 GB to hold 1 contribution as cov_final is summed.
#   In case of trouble, revert back to memory-hog style with "--debug_flag -125"
#   TO DO: fix speical option get_covsys_from_covfile() to return mudif,
#     and add comments at location of ??DJB??
#   Several python methods have args for both cov and mudif to work with
#   FLAG_REDUCE_MEMORY = T or F ; after this update is deemed robust, this extra
#   baggage will need cleanup and memory-save mode should be the only option.
#
#   Change write-CHUNK size from 1M to 5M
#
# Feb 07 2025: fix CPU write-time to exclude matrix invert time
# Feb 17 2025:
#   + write BBC_DIR to INFO.YAML file
#   + fix --lable_cov_rows and write more output per cov row.
#
# Feb 25 2025:
#   + for CIDindex, expand CID+IDSURVEY to CID+IDSURVEY+FIELD to avoid duplicates.
#   + Write FIELD to unbinned hubble_diagram.
#   + use cospar from biasCor sim in get_HDcalc (to compute mean z in each rebin)
#
# Apr 1 2025: write MUSIM(biasCor) column to hubble_diagram (diagnostic for sim only)
#
# Apr 14 2205 R.Kessler and B.Carreres
#   + new input --write_format_cov text [or npz] to. Current default is still text,
#     but will soon change default to npz. See corresponding wfit change to read npz.
#   + npz output is upper-triangle and 4-byte float (to reduce disk output)
#   + default output is now COVTOT_INV only (no more COVSYS unless specifically requested)
#   + new option to write COVTOT (--write_mask_cov += 4)
#
# Apr 17 2025: read VERSION_PHOTOMETRY keys from BBC FITRES file and write them to INFO.YAML
# Jun 03 2025: fix rebin to work if MUERR_RENORM isn't defied (e.g., spec-only sample)
# Jun 10 2025:
#   + refactor parsing of extra_covs and fix bug comparing CID_IDSURVEY to CID_IDSURVEY_FIELD
#   + new --restore_des5yr command line option, or "RESTORE_DES5YR: True" in config input file
# Jun 13 2025:
#   + fix EXTRA_COVs again to use cov instead of mudif x mudif; based on SOURCE_COV_MUDIF[FILE]
#
# Sep 9 2025; add new --tracemalloc input; see tracemalloc_snapshot method.
#
# Sep 16 2025: write HD_BIN_METHOD to INFO.YML, and do some minor refactor to better track
#    binning, HD_size, and nbin_[z,c,x1]
#
# Oct 17 2025: abort on duplicate CID_IDSURVEY_FIELD; see n_dup
#
# Nov 21 2025:
#  + update to allow sys_scale_file to include MUOPT scales as well as FITOPTs
#    Includes partrial refactor to treat FITOPT and MUOPT scales the same way
#    using the same dictionary structure. Previously, the FITOPT and MUOPT
#    dictionaries had different structures, which makes code more confusing.
#
# Mar 24 2026 Rujuta P: col_iz = HD[VARNAME_iz] --> HD[VARNAME_iz].to_numpy()
#
# Oct 20 2026: change default to use factorized cov and Woodbury identity (see git issue #1812)
# Oct 30 2026: add detcov_factorized_test() so factorized output still prints
#   log|det(cov)| to stdout for regression tests.
#
# ===============================================

import os, argparse, logging, shutil, time, datetime, subprocess
import re, yaml, sys, gzip, math, gc, csv, psutil, glob
import tracemalloc
import numpy  as np
import pandas as pd
from   pathlib import Path
from   functools import reduce
from   sklearn.linear_model import LinearRegression
import seaborn as sb
import matplotlib.pyplot as plt

import astropy.units as u
from   astropy.cosmology import Planck13, z_at_value
from   astropy.cosmology import FlatLambdaCDM
from   astropy.cosmology import w0waCDM
from   gensed_BYOSED import required_keys


path_submit_batch = os.path.expandvars("$SNANA_DIR/util/submit_batch")
sys.path.append(path_submit_batch)
import submit_util as util

FLAG_REDUCE_MEMORY  = True   # flag to redece memory by computing/deleting each cov on-the-fly
FLAG_WAIT           = False  # flag to wait for user input at each step (for pmap)

SUFFIX_M0DIF  = "M0DIF"
SUFFIX_FITRES = "FITRES"

PREFIX_COVSYS        = "covsys"
PREFIX_COVTOT_INV    = "covtot_inv"
PREFIX_COVTOT        = "covtot"
PREFIX_COVFACTORIZED = "covtot_factorized"  # Sep 2026: D + U U^T product, see --write_factorized
HD_FILENAME          = "hubble_diagram.txt"
INFO_YML_FILENAME    = "INFO.YML"

# Apr 28 2024: setup masks to control which COV matrice are written.
#  start with default of writing both, but eventually the default should
#  be to write only COVTOT_INT (to conserve disk space). Command line
#  arg --write_mask_cov can override default.
WRITE_MASK_COVSYS       = 1
WRITE_MASK_COVTOT_INV   = 2
WRITE_MASK_COVTOT       = 4
WRITE_MASK_FACTORIZED  = 8  # covtot in compact factorized form (Sep 2026)

#WRITE_MASK_COV_DEFAULT  = WRITE_MASK_COVTOT_INV  # write only covtot_inv (Apr 14 2025)
WRITE_MASK_COV_DEFAULT  = WRITE_MASK_FACTORIZED  # implemented new default, Oct 20 2026

WRITE_FORMAT_COV_TEXT   = "text"
WRITE_FORMAT_COV_NPZ    = "npz"
WRITE_FORMAT_COV_CSV    = "csv"  # multi-column csv format for making plots; not for cosmology fitting
WRITE_FORMAT_COV_DEFAULT = WRITE_FORMAT_COV_NPZ

SUFFIX_COV_DICT = {
    WRITE_FORMAT_COV_TEXT:  'txt.gz' ,
    WRITE_FORMAT_COV_NPZ :  'npz' ,
    WRITE_FORMAT_COV_CSV :  'csv'
}

VARNAME_CID          = "CID"  # for unbinned fitres files
VARNAME_ROW          = "ROW"  # for binned M0DIF files
VARNAME_IDSURVEY     = "IDSURVEY"
VARNAME_FIELD        = "FIELD"
VARNAME_MU           = "MU"
VARNAME_M0DIF        = "M0DIF"
VARNAME_MUDIF        = "MUDIF"
VARNAME_MUDIFERR     = "MUDIFERR"
VARNAME_MUREF        = "MUREF"
VARNAME_MURES        = "MURES"
VARNAME_MUERR        = "MUERR"
VARNAME_MUERR_VPEC   = "MUERR_VPEC"
VARNAME_MUERR_RENORM = "MUERR_RENORM"  # accounts for P_BEAMS
VARNAME_PROBCC_BEAMS = "PROBCC_BEAMS"  # diagnostic for HD (used in BBC, not used here)
VARNAME_PROBIA_BEAMS = "PROBIA_BEAMS"  # varname output in HD (diagnostic
VARNAME_MUERR_SYS    = "MUERR_SYS"
VARNAME_zHD          = "zHD"
VARNAME_zHEL         = "zHEL"

VARNAME_iz     = "IZBIN"
VARNAME_x1     = "x1"
VARNAME_c      = "c"

VARNAME_NEVT_BIN = 'NEVT'

SUBDIR_COSMOMC = "cosmomc"

# keys in header of FITRES and M0DIF tables output by SALT2mu
KEYNAME_ISDATA             = "ISDATA_REAL"
KEYNAME_VERSION_PHOTOMETRY = "VERSION_PHOTOMETRY"

KEYNAME_SYS_SCALE_FILE = "SYS_SCALE_FILE"

m_REF = 0  # MUOPT reference number for cov
f_REF = 0  # FITOPT reference number for cov


# define list of sim-input keys for cosmology params; needed to recover biasCor cospar
KEY_DOCANA    = "DOCUMENTATION"
KEY_SIM_INPUT = "INPUT_KEYS_SNIaMODEL00"
KEYLIST_COSPAR_SIM = [ 'OMEGA_MATTER', 'OMEGA_LAMBDA', 'w0_LAMBDA', 'wa_LAMBDA',
                       'MUSHIFT' ]

# define date stamp to mark backup version
tnow       = datetime.datetime.now()
DATE_STAMP = ('%4.4d-%2.2d-%2.2d' % (tnow.year,tnow.month,tnow.day) )


# compute and print det(cov) for regression tests if fewer than 1000 rows
MAXROW_DETCOVDENSE_TEST = 1000   # for explicit dense cov
MAXROW_DETCOVFAC_TEST   = 20000     # for factorized cov

SOURCE_COV_MUDIF = "MUDIF"
SOURCE_COV_FILE  = "FILE"

# ============================
def setup_logging():

    #logging.basicConfig(level=logging.DEBUG,
    logging.basicConfig(level=logging.INFO,
        format="[%(levelname)6s |%(filename)10s] %(message)s")
    # xxx mark format="[%(levelname)8s |%(filename)21s:%(lineno)3d]   %(message)s")

    logging.getLogger("matplotlib").setLevel(logging.ERROR)
    logging.getLogger("seaborn").setLevel(logging.ERROR)


def read_yaml(path):
    path_expand = os.path.expandvars(path)
    logging.debug(f"Reading YAML from {path_expand}")
    with open(path_expand) as f:
        return yaml.safe_load(f.read())


def get_args():
    parser = argparse.ArgumentParser()

    msg = "HELP menu for config options"
    parser.add_argument("-H", "--HELP", help=msg, action="store_true")

    msg = "name of the yml config file to run"
    parser.add_argument("input_file", help=msg,
                        nargs="?", default=None)

    msg = "override INPUT_DIR (=BBC output)"
    parser.add_argument("-i", "--input_dir", help=msg,
                        nargs='?', type=str, default=None)

    msg = "override OUTDIR"
    parser.add_argument("-o", "--outdir", help=msg,
                        nargs='?', type=str, default=None)

    msg = "override data VERSION"
    parser.add_argument("-v", "--version", help=msg,
                        nargs='?', type=str, default=None)

    msg = "override METHOD (e.g., JLA, BBC)"
    parser.add_argument("--method", help=msg,
                        nargs='?', type=str, default=None)

    msg = "use only this muopt number"
    parser.add_argument("-m", "--muopt", help=msg,
                        nargs='?', type=int, default=-1 )

    msg = f"override {KEYNAME_SYS_SCALE_FILE} in the input file"
    parser.add_argument("--sys_scale_file", help=msg,
                        nargs='?', type=str, default=None )

    msg = f"no systematics (stat only)"
    parser.add_argument("--nosys", help=msg, action="store_true")

    # xxx not yet ...
    #msg = "scale all systematics by this factor"
    #parser.add_argument("--sys_scale_global", help=msg,
    #                    nargs='?', type=float, default=1.0 )

    msg = "Add labels in covariance matrix output (visual debug)"
    parser.add_argument("--label_cov_rows", help=msg, action="store_true" )

    msg = "Use each SN instead of BBC binning (unbinned)"
    parser.add_argument("-u", "--unbinned", help=msg, action="store_true")

    msg = "number of x1 bins for rebinning (default=0 -> no rebin)"
    parser.add_argument("--nbin_x1", help=msg,
                        nargs='?', type=int, default=0 )

    msg = "number of c bins for rebinning (default=0 -> no rebin)"
    parser.add_argument("--nbin_c", help=msg,
                        nargs='?', type=int, default=0 )

    msg = "number of z bins for rebinning ONLY if there is no BiasCor (default=0)"
    parser.add_argument("--nbin_z", help=msg,
                        nargs='?', type=int, default=0 )

    #msg = "rebin args; 0 (unbinned) or e.g., c:5,x1:2 (5 c bins,2 x1 bins)"
    #parser.add_argument("--rebin", help=msg, nargs='+', type=str )

    msg = "Subtract MUERR(VPEC) from MUERR. Forces unbinned."
    parser.add_argument("-s", "--subtract_vpec", help=msg,
                        action="store_true")

    msg = "Produce a hubble diagram for every systematic"
    parser.add_argument("--systematic_HD", help=msg, action="store_true")

    # xxx ??
    #msg = "Restore DES-SN5YR bug that ignored VPEC systematic under EXTRA_COVs"
    #parser.add_argument("--restore_des5yr", help=msg, action="store_true")

    mmm = f"{WRITE_MASK_COVSYS}/{WRITE_MASK_COVTOT_INV}/{WRITE_MASK_COVTOT}/{WRITE_MASK_FACTORIZED}"
    msg = f"Define which COV(s) to write: +={mmm} -> covsys/covtot_inv/covtot/factorized ; " \
          f"{WRITE_MASK_COV_DEFAULT}=default;  7 -> write all 3 covs "
    parser.add_argument("--write_mask_cov", help=msg,
                        nargs='?', type=int, default=WRITE_MASK_COV_DEFAULT )

    msg = f"output cov format: {WRITE_FORMAT_COV_TEXT}  or  {WRITE_FORMAT_COV_NPZ}  or {WRITE_FORMAT_COV_CSV}" \
          f"(default: {WRITE_FORMAT_COV_DEFAULT})"
    parser.add_argument("--write_format_cov", help=msg,
                        nargs='?', type=str, default=WRITE_FORMAT_COV_DEFAULT )

    msg = "Sep 2026: ALSO write, for each COVOPT, a factorized D+U*U^T product " \
          f"('{PREFIX_COVFACTORIZED}_NNN.npz': diagonal statistical variance " \
          "plus the per-systematic Delta_mu vectors already summed to build " \
          "the dense cov) alongside the normal dense output(s). Purely " \
          "additive: does not change any existing output. Skipped (with a " \
          "warning) for a COVOPT that includes an EXTRA_COV read from an " \
          "external file, since that contribution is not generally rank-1."
    parser.add_argument("--write_factorized", help=msg, action="store_true")


    msg = "Max HD size to run posdef test on covtot_inv (beware it's slow for big matrix)"
    parser.add_argument("--mxsize_test_posdef", help=msg,
                        nargs='?', type=int, default=6000 )

    msg = "output yaml file (for submit_batch_jobs)"
    parser.add_argument("--yaml_file", help=msg,
                        nargs='?', type=str, default=None )

    msg = "flag to enable tracemalloc; value is Nseconds of sleep after each trace"
    parser.add_argument("--tracemalloc", help=msg,
                        nargs='?', type=int, default=1 )

    msg = "debug flag for development"
    parser.add_argument("--debug_flag", help=msg,
                        nargs='?', type=int, default=0 )

    # parse it

    args = parser.parse_args()

    args.rebin  = False  # 9.16.2025 RK
    args.binned = True   # 9.16.2025 default


    if args.subtract_vpec:
        args.unbinned = True

    if (args.nbin_x1 > 0 or args.nbin_c > 0):
        args.rebin    = True
        args.unbinned    = False  # recommended by D.Brout, Aug 8 2022

    if args.unbinned or args.rebin:
        args.binned = False

    if args.label_cov_rows:
        args.write_format_cov = WRITE_FORMAT_COV_TEXT  # Jun 13 2025

    args.write_cov_text = False
    args.write_cov_npz  = False
    args.write_cov_csv  = False
    if args.write_format_cov == WRITE_FORMAT_COV_TEXT:
        args.write_cov_text = True
    elif args.write_format_cov == WRITE_FORMAT_COV_NPZ:
        args.write_cov_npz  = True
    elif args.write_format_cov == WRITE_FORMAT_COV_CSV:
        args.write_cov_csv  = True
    else:
        sys.exit(f"\n ERROR: invalid --write_format_cov {args.write_format_cov}")


    if len(sys.argv) == 1:
        parser.print_help()
        sys.exit()

    if args.HELP :
        print_help_menu()

    return args
    # end get_args

def print_help_menu():
    menu = f"""

   HELP MENU for create_covariance input file
   ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

INPUT_DIR:  <BBC output dir from submit_batch_jobs or from Pippin>
VERSION:    <subDir under INPUT_DIR>

{KEYNAME_SYS_SCALE_FILE}: <optional yaml file with systematic scales> # include FITOPT and MUOPT scales
  [allows legacy key SYSFILE: ]

# Define multiple cov matrices using covsys options:
#  [COVOPT-label]  [FITOPT-label,MUOPT-label,errSystScale]
#   and no pad spaces allowed inside []
COVOPTS:
- '[NOSYS]  [=DEFAULT,=DEFAULT]' # no syst
- '[PS1CAL] [+PS1CAL,=DEFAULT]'  # PS1CAL syst only MUOPT=0
- '[ALLCAL] [+CAL,=DEFAULT]'     # All syst with 'CAL' in name, MUOPT=0
- '[SALT2]  [+SALT2,=DEFAULT]'   # SALT2 syst only, MUOPT=0
- '[SCAT]   [=DEFAULT,+SCAT]     # FITOPT=0, MUOPTs with SCAT in label
- '[NOCAL]  [-CAL,=DEFAULT]'     # all fitopt syst except calib, and only default MUOPT=0
- '[NOCALONLY] [-CAL,]'          # all syst (i.e. all FITOPTS and MUOPTS ) except CAL systs
- '[noFrag] [,-SCAT]'            # all syst (i.e. all FITOPTS and MUOPTS ) except SCAT systs
# optional 3rd arg scales syst error
- '[SCAT]   [=DEFAULT,+SCAT,1.2] # errSys *= 1.2, and covSys*= 1.2^2
- '[ALL]    [,,1.4]              # scale ALL errSys by 1.4, covSys*= 1.4^2

# Define extra covsys terms that can be evaluated without light curve fit or BBC,
EXTRA_COVS:
- tag1  wgt1   extra_mucov1.dat  # CID1, IDSURVEY1, CID2, IDSURVEY2, MU_COV  (can be diagonal only)
- tag2  wgt2   extra_mucov2.dat  # idem ...
# where tag1[2] are tag names, wgt1**2 and wgt2**2 are the weights used to
# compute covsys, and the *.dat files contain the extra covsys matrix.
# Example use case is to compute MU_COV based on vpec systematics, and avoid
# burning CPU to re-fit all the data for each vpec systematic.


OUTDIR:  <name of output directory>

# Some of the above keys have command line overrides (-h for options):
  create_covariance.py <configFile> \\
     -i INPUT_DIR \\
     -v VERSION   \\
     --sys_scale_file SYS_SCALE_FILE \\

# specialized (obsolete) keys for CosmoMC
COSMOMC_TEMPLATES_PATH: <out path of ini files for Cosmomc>
  [allows legacy key COSMOMC_TEMPLATES:]

COSMOMC_DATASET_FILE: <out file with cosmomc instructions>
  [allows legacy key DATASET_FILE: ]

    """
    print(f"{menu}")

    sys.exit()

    # end print_help_menu

def get_snana_version():
    # fetch snana version that includes tag + commit;
    # e.g., v11_05-4-gd033611.
    # Use same git command as in Makefile for C code
    SNANA_DIR        = os.environ['SNANA_DIR']
    cmd = f"cd {SNANA_DIR};  git describe --always --tags"
    ret = subprocess.run( [ cmd ], cwd=os.getcwd(),
                      shell=True, capture_output=True, text=True )
    snana_version = ret.stdout.replace('\n','')
    return snana_version

def read_header_info(hd_file):

    # @@@@@@@@@@@ OBDOLETE Nov 28 2026 @@@@@@@@@@@@@@

    # Created oct 6 2021 by R.Kessler
    # read first few lines of hd_file and look for ISDATA_REAL  key
    # that is in a comment field ... hence read as yaml.
    # SALT2mu begain writing ISDATA_REAL key on Oct 6 2021;
    # Function returns ISDATA_REAL = 0 or 1 if key is found;
    # returns -1 (unknown) if key not found.
    # Mar 2023: rename isdata_real to read_header_info

    # @@@@@@@@@@@ OBDOLETE Nov 28 2026 @@@@@@@@@@@@@@

    with gzip.open(hd_file, 'r') as f:
        line_list = f.readlines()

    isdata_real = -1  # init to unknonw
    maxline_read = 10 # bail after this many lines
    nline_read   = 0
    isdata_real  = -1
    header_info = {}  # define output dictionary

    found_isdata   = False
    found_ver_phot = False

    # @@@@@@@@@@@ OBDOLETE Nov 28 2026 @@@@@@@@@@@@@@

    for line in line_list:
        line  = line.rstrip()  # remove trailing space and linefeed
        line  = line.decode('utf-8')
        wd_list = line.split()

        if any(KEYNAME_ISDATA in s for s in wd_list):
            key_isdata     = f"{KEYNAME_ISDATA}:"
            j              = wd_list.index(key_isdata)
            if j > 0 :
                isdata_real    = int(wd_list[j+1])
                found_isdata   = True

        if any(KEYNAME_VERSION_PHOTOMETRY in s for s in wd_list):
            key = wd_list[1].replace(':','')  # item 0 is hash, item 1 is key
            if len(wd_list) > 2 :
                arg = wd_list[2].split(',')
            else:
                arg = [ "UNKNOWN" ]
            header_info[key] = arg
            found_ver_phot   = True

        nline_read += 1
        if nline_read == maxline_read or isdata_real>=0 : break

    # @@@@@@@@@@@ OBDOLETE Nov 28 2026 @@@@@@@@@@@@@@

    header_info[KEYNAME_ISDATA] = isdata_real
    logging.info(f"ISDATA_REAL = {isdata_real}")

    # - - - - - give warnings for key(s) not found - - - - - -
    found_list = [ found_isdata, found_ver_phot ]
    key_list   = [ KEYNAME_ISDATA, KEYNAME_VERSION_PHOTOMETRY ]

    for found,key in zip(found_list,key_list):
        if not found:
            logging.warning(f"did not find {key} in table header")

    # @@@@@@@@@@@ OBDOLETE Nov 28 2026 @@@@@@@@@@@@@@

    return header_info

    # end read_header_info

def load_hubble_diagram(hd_file, args, config):

    # read single M0DIF or FITRES file from BBC output,
    # and return contents.
    
    if not os.path.exists(hd_file):
        raise ValueError(f"Cannot load Hubble diagram data from {hd_file}" \
                         f" - it doesnt exist")

    df, header = util.read_table_file(hd_file)

    if KEYNAME_ISDATA not in header:
        header[KEYNAME_ISDATA] = -1  # indicate that data or sim is not known (very old tables)

    # xxx mark delete df = pd.read_csv(hd_file, sep=r'\s+', comment="#")
    logging.debug(f"\tLoaded data with Nrow x Ncol {df.shape} from {hd_file}")


    # Jun 2024: if MUERR or MUDIFERR = 999, replace with NaN
    #   [replaces old logic of replacing any 999 with NaN]
    colname_muerr_list = [ VARNAME_MUERR, VARNAME_MUDIFERR ]
    for colname in colname_muerr_list :
        if colname in df.columns :
            df.loc[df[colname] == 999.0, colname] = np.nan

    # M0DIF doesnt have MU column, so add it back in
    # For FITRES file with all events, do nothing sinve MU exists

    if "MU" not in df.columns:
        df[VARNAME_MU] = df[VARNAME_MUREF] + df[VARNAME_MUDIF]
    if VARNAME_MUERR not in df.columns:
        df[VARNAME_MUERR] = df[VARNAME_MUDIFERR]

    # Sort by CID for unbinned; sort by z for M0DIF
    # --> ensure direct subtraction comparison
    if VARNAME_CID in df.columns:
        df[VARNAME_CID] = df[VARNAME_CID].astype(str)
        df = df.sort_values([ VARNAME_zHD, VARNAME_CID])  # July 2024: protect HDIBC
        df = df.rename(columns={"MUMODEL": VARNAME_MUREF})

        # - - - - - -
        if args.subtract_vpec:
            msgerr = f"Cannot subtract VPEC because MUERR_VPEC " \
                     f"doesn't exist in {hd_file}"
            assert "MUERR_VPEC" in df.columns, msgerr

            df[VARNAME_MUERR] = np.sqrt(df[VARNAME_MUERR]**2 - \
                                        df[VARNAME_MUERR_VPEC]**2)
            logging.debug(f"Subtracted {VARNAME_MUERR_VPEC} " \
                          f"from {VARNAME_MUERR}")

        # - - - - - - - - -
        df['CIDstr'] = df[VARNAME_CID].astype(str)         + "_" + \
                       df[VARNAME_IDSURVEY].astype(str)    + "_" + \
                       df[VARNAME_FIELD].astype(str)     # Feb 25 2025

        # Oct 16 2025: abort on duplicate rows
        dup_rows = df[df.duplicated(subset=['CIDstr'] )]
        n_dup    = len(dup_rows)
        if n_dup > 0 :
            hd_base = os.path.basename(hd_file)
            dup_list = dup_rows['CIDstr'].tolist()
            msgerr = f"\n FATAL DUPLICATE ERROR: \n" \
                     f"\t Found {n_dup} duplicate [CID]_[IDSURVEY]_[FIELD] in \n" \
                     f"\t {hd_file} ; \n" \
                     f"\t Duplicate list: {dup_list}"
            assert False, msgerr

        # we need to make a new column to index the dataframe on
        # unique rows for merging two different systematic ...
        # or combining sims with different surveys that have random CID overlaps.
        df['CIDindex'] = df[VARNAME_CID].astype(str)       + "_" + \
                         df[VARNAME_IDSURVEY].astype(str)  + "_" + \
                         df[VARNAME_FIELD].astype(str)     # Feb 25 2025
        df = df.set_index("CIDindex")

    elif VARNAME_zHD in df.columns:   # for z-binned (M0DIF) hubble diagram
        df = df.sort_values(VARNAME_zHD) # sort, but likely not needed

    elif 'z' in df.columns:  # for really old M0DIF file that has z instead of zHD
        # should not need z-sorting here for M0DIF, but what the heck
        df = df.rename(columns={"z": VARNAME_zHD})  # Nov 9 2022
        df = df.sort_values(VARNAME_zHD)

    # - - - -  -

    return df, header
    # end load_hubble_diagram


def get_hubble_diagrams(folder, args, config):

    # return table for each Hubble diagram
    
    #LEGACY_FETCH_COSPAR = True
    LEGACY_FETCH_COSPAR = False

    is_rebin    = args.rebin
    is_unbinned = args.unbinned
    is_binned   = args.binned

    folder_expand = os.path.expandvars(folder)
    folder_path   = Path(folder_expand)

    logging.debug(f"Loading all data files in {folder_expand}")
    HD_list       = {}
    HD_HEAD_list  = {}
    infile_list   = []
    label_list    = []
    first_load    = True
    str_skip_list     = [ '~', 'wfit_',  'cospar']

    infile_listdir = sorted(glob.glob1(folder_expand,"FITOPT*MUOPT*"))

    for infile in infile_listdir:

        skip = False
        for s in str_skip_list :
            if s in infile : skip = True

        if skip: continue

        is_M0DIF    = f".{SUFFIX_M0DIF}"  in infile
        is_FITRES   = f".{SUFFIX_FITRES}" in infile

        # Feb 15 2021 RK - check option to select only one of the MUOPT
        if args.muopt >= 0 :
            muopt_num = f"MUOPT{args.muopt:03d}"
            is_M0DIF  = is_M0DIF and muopt_num in infile

        do_load = False
        if is_binned   and is_M0DIF  : do_load = True
        if is_unbinned and is_FITRES : do_load = True
        if is_rebin    and is_FITRES : do_load = True

        if do_load :
            replace_list = [".gz", ".npz", ".NPZ", f".{SUFFIX_M0DIF}", f".{SUFFIX_FITRES}" ]
            label        = infile

            for rep in replace_list:
                label = label.replace(rep,"") # remove suffix

            infile_list.append(infile)
            label_list.append(label)
            hd_file = folder_path/infile

            # grab contents of every M0DIF(binned) or FITRES(unbinned) hd file
            HD, hd_header_dict  = load_hubble_diagram(hd_file, args, config)
            HD_list[label]      = HD
            HD_HEAD_list[label] = hd_header_dict

            if first_load:
                if LEGACY_FETCH_COSPAR: hd_header_dict  = read_header_info(hd_file)
                cospar_biascor  = get_cospar_sim(hd_header_dict)
                logging.info(f" cospar_biascor = {cospar_biascor}")
                logging.info('')      
            first_load = False

    # - - - - - - 
    config[KEYNAME_ISDATA]    = int(hd_header_dict[KEYNAME_ISDATA]) # might be string
    config['hd_header_list']  = HD_HEAD_list
    config['cospar_biascor']  = cospar_biascor  # Feb 26 2025

    zcalc_grid, mucalc_grid = get_HDcalc(config)
    config['zcalc_grid']  = zcalc_grid
    config['mucalc_grid'] = mucalc_grid

    # - - - - -  -
    # for unbinned or rebin, select SNe that are common to all
    # FITOPTs and MUOPTs
    if is_unbinned or is_rebin:
        HD_list = get_common_set_of_sne(HD_list)

    # - - - - - -
    label0 = label_list[0]
    nsn    = len(HD_list[label0])
    base   = os.path.basename(infile_list[0])
    logging.info(f"Input Hubble diagram size for {base}: {nsn}")

    # - - - - -
    # df['e'] = e.values or  df1 = df1.assign(e=e.values)

    if is_rebin :
        label0 = label_list[0]
        get_rebin_info(config,HD_list[label0])

        for label in label_list:
            logging.info(f"   Rebin {label}")
            HD_list[label]['iHD'] = config['col_iHD']
            HD_list[label] = rebin_hubble_diagram(config,HD_list[label])

    if is_unbinned :
        HD_list = update_MUERR(HD_list)

    return HD_list
    # end get_hubble_diagrams

def get_common_set_of_sne(datadict):

    combined = None
    n_file = 0
    for label, df in datadict.items():
        if combined is None:
            combined = df.index
            missing = None
        else:
            missing = combined.difference(df.index)
            combined = combined.intersection(df.index)

        n_sn = combined.shape[0]
        n_file += 1
        logging.info(f"# - - - - - -  - - - - - - - - - - - - - - - - - - - - - ")
        logging.info(f"Common set from {label} has {n_sn} elements")
        logging.info(f"\n{missing}")
        assert combined.shape[0], "\t No common SNe ?!?!?"

    n_sn = combined.shape[0]
    logging.info(f"Common SN set from {n_file} files has {n_sn} events")
    for label, df in datadict.items():
        datadict[label] = df.loc[combined, :]

    return datadict

def update_MUERR(HDs):
    # replace MUERR with MUERR_RENORM (both in SALT2mu/BBC output table),
    # where the latter includes 1/sqrt(PIa_BEAMS) term and a scale
    # to preserve binned M0DIF uncertainties.
    for label,df in HDs.items():
        if VARNAME_MUERR_RENORM in df.columns:
            HDs[label][VARNAME_MUERR] =  df[VARNAME_MUERR_RENORM]

        # Jan 5 2024: scoop up beams-prob to write out as diagnostic
        if VARNAME_PROBCC_BEAMS in df.columns:
            HDs[label][VARNAME_PROBCC_BEAMS] =  df[VARNAME_PROBCC_BEAMS]

    return HDs

def get_rebin_info(config,HD):

    # Dec 29 2020
    # Figure out x1 and c rebinning for input Hubble diagram table 'HD'.
    # Load bin info into config.

    epsilon = 1.0E-6
    zmin  = HD[VARNAME_zHD].min() - epsilon
    zmax  = HD[VARNAME_zHD].max() + epsilon
    x1min = HD[VARNAME_x1].min()  - epsilon
    x1max = HD[VARNAME_x1].max()  + epsilon
    cmin  = HD[VARNAME_c].min()   - epsilon
    cmax  = HD[VARNAME_c].max()   + epsilon

    nbin_x1 = config['nbin_x1']  # user input
    nbin_c  = config['nbin_c']   # user input

    # Apr 6 2026: if there is no biasCor, theh IZBIN isn't in the FITRES file
    # so use input --nbin_z to create this column internally
    if VARNAME_iz not in HD:
        nbin_z = config['nbin_z']  # Apr 6 2026
        if nbin_z > 0:
            zbin = (zmax-zmin) / float(nbin_z)
            HD[VARNAME_iz] = pd.cut(HD[VARNAME_zHD], bins=nbin_z, labels=False)
            #HD[VARNAME_iz] = ((HD[VARNAME_zHD] - zmin)/zbin).astype(int) # crosscheck
        else:
            msgerr = '\nABORT: Rebin option without biasCor requires --nbin_z arg'
            assert False, msgerr

        #varlist = ['CID', 'zHD', 'IZBIN']
        #sys.exit(f"\n xxx z-range = {zmin} to {zmax} : HD = \n{HD[varlist][15530:15570]}")

    nbin_z  = len(HD[VARNAME_iz].unique())  # from FITRES file

    logging.info(f"\t z (min,max) = {zmin:.3f} {zmax:.3f}   (nbin={nbin_z}) ")
    logging.info(f"\t x1(min,max) = {x1min:.3f} {x1max:.3f}  (nbin={nbin_x1}) ")
    logging.info(f"\t c (min,max) = {cmin:.3f} {cmax:.3f}  (nbin={nbin_c}) ")

    bins_x1 = np.linspace(x1min, x1max, num=nbin_x1+1, endpoint=True)
    bins_c  = np.linspace(cmin,   cmax, num=nbin_c+1,  endpoint=True)

    logging.info(f"\t bins_x1 = {bins_x1}")
    logging.info(f"\t bins_c  = {bins_c}")

    # get ix1 and ic index for each event.
    # Beware that digitize return fortran-like index starting at 1
    col_ix1 = np.digitize( HD[VARNAME_x1], bins_x1)
    col_ic  = np.digitize( HD[VARNAME_c],  bins_c)
    col_iz  = HD[VARNAME_iz].to_numpy()

    col_ix1 -= 1  # convert to C like index starting at 0
    col_ic  -= 1  # idem

    # convert three 1D indices into a single 1D index
    # i = x + (y * max_x) + (z * max_x * max_y)
    # x,y,z -> ic,ix1,iz
    col_iHD  = col_ic + (col_ix1*nbin_c)  + (col_iz*nbin_x1*nbin_c)

    logging.info(f"\t iHD(min,max) = {col_iHD.min()}  {col_iHD.max()}  ")

    # - - - - -
    # load bins into config
    config['nbin_z']         = nbin_z
    config['bins_x1']        = bins_x1
    config['bins_c']         = bins_c

    config['str_bins_x1']    = ' '.join([ str(f"{x:.4f}") for x in bins_x1 ])
    config['str_bins_c']     = ' '.join([ str(f"{c:.4f}") for c in bins_c ])


    config['nbin_HD']        = nbin_x1 * nbin_c * nbin_z
    config['HD_size']        = nbin_x1 * nbin_c * nbin_z
    config['col_iHD']        = col_iHD

    config['col_iz']         = col_iz
    config['col_ix1']        = col_ix1
    config['col_ic']         = col_ic

    return

    # end get_rebin_info

def rebin_hubble_diagram(config, HD_unbinned):

    # Dec 29 2020
    # rebin unbinned results based on nbin_xxx user inputs
    #
    # Jun 3 2025: fix to work if VARNAME_MUERR_RENORM is not defined (e.g. spec-only sample)

    nbin_x1      = config['nbin_x1']
    nbin_c       = config['nbin_c']
    nbin_HD      = config['nbin_HD']
    col_iz       = config['col_iz']
    col_ix1      = config['col_ix1']
    col_ic       = config['col_ic']

    zcalc_grid   = config['zcalc_grid']
    mucalc_grid  = config['mucalc_grid']

    col_iHD      = HD_unbinned['iHD']
    col_c        = HD_unbinned[VARNAME_c]
    col_z        = HD_unbinned[VARNAME_zHD]
    col_mures    = HD_unbinned[VARNAME_MURES]
    col_mudif    = HD_unbinned[VARNAME_M0DIF]
    col_muref    = HD_unbinned[VARNAME_MUREF]
    col_mu       = HD_unbinned[VARNAME_MU]
    col_muerr    = HD_unbinned[VARNAME_MUERR]

    if VARNAME_MUERR_RENORM in HD_unbinned:
        col_muerr_renorm = HD_unbinned[VARNAME_MUERR_RENORM]
    else:
        col_muerr_renorm = col_muerr

    HD_rebin_dict = { VARNAME_ROW: [],
                      VARNAME_zHD: [], VARNAME_MU: [] , VARNAME_MUERR: [],
                      VARNAME_MUREF: [], VARNAME_NEVT_BIN: [] }

    wgt0      = 1.0/(col_muerr*col_muerr)
    wgt1      = 1.0/(col_muerr_renorm*col_muerr_renorm)
    wgtmuref  = wgt0 * col_muref
    wgtmudif  = wgt1 * col_mudif
    wgtmu     = wgt1 * col_mu

    # - - - - -
    # get cospar used for biasCor to compute ref HD that is used to determin <z> in each rebin

    for i in range(0,nbin_HD):
        binmask       = (col_iHD == i)
        wgt0sum       = np.sum(wgt0[binmask])
        wgt1sum       = np.sum(wgt1[binmask])
        nevt          = np.sum(binmask)
        if nevt == 0 :   continue

        iz  = col_iz[binmask][0]
        ix1 = col_ix1[binmask][0]
        ic  = col_ic[binmask][0]

        row_name     = f"BIN{i:04d}_z{iz:02d}-x{ix1}-c{ic}"
        muerr_wgtavg = math.sqrt(1.0/wgt1sum)
        muref_wgtavg = np.sum(wgtmuref[binmask]) / wgt0sum
        mu_wgtavg    = np.sum(wgtmu[binmask]) / wgt1sum
        z_invert     = np.interp(muref_wgtavg, mucalc_grid.value, zcalc_grid)

        #print(f"  xxx rebinned mu[{i:2d}] = " \
        #      f"{mu_wgtavg:7.4f} +_ {muerr_wgtavg:7.4f}")

        HD_rebin_dict[VARNAME_ROW].append(row_name)
        HD_rebin_dict[VARNAME_zHD].append(z_invert)
        HD_rebin_dict[VARNAME_MU].append(mu_wgtavg)
        HD_rebin_dict[VARNAME_MUERR].append(muerr_wgtavg)
        HD_rebin_dict[VARNAME_MUREF].append(muref_wgtavg)
        HD_rebin_dict[VARNAME_NEVT_BIN].append(nevt)

    # - - - - -
    HD_rebin = pd.DataFrame(HD_rebin_dict)
    return HD_rebin

    # end rebin_hubble_diagram

def get_HDcalc(config):


    cospar_biascor = config['cospar_biascor']  # from BBCs M0DIF or FITRES output
    legacy = False

    if len(cospar_biascor) > 0:
        OM_BBC   = cospar_biascor['OMEGA_MATTER']
        ODE_BBC  = cospar_biascor['OMEGA_LAMBDA']
        w0_BBC   = cospar_biascor['w0_LAMBDA']  # fragile alert; is this cheating ?
        wa_BBC   = cospar_biascor['wa_LAMBDA']  # idem
    else:
        legacy = True

    # return calculated HD for input cospar
    zmin    = 0.001
    zmax    = 4.001
    z_grid  = np.geomspace(zmin, zmax, 4000)

    if legacy:
        cosmo  = FlatLambdaCDM(H0=70, Om0=0.315)
    else:
        cosmo  = w0waCDM(H0=70, Om0=OM_BBC, Ode0=ODE_BBC, w0=w0_BBC, wa=wa_BBC)

    mu_grid = cosmo.distmod(z_grid)

    dumpz = False
    if dumpz:
        print(f" xxx -------------------------------------- ")
        print(f" xxx dump mu_grid for OM_BBC={OM_BBC} w0_BBC={w0_BBC}  wa_BBC={wa_BBC}")
        for iz in range(0, len(z_grid), 400):
            z = z_grid[iz]
            mu = mu_grid[iz]
            print(f" xxx z = {z:.5f}  mu = {mu:.5f}")
            sys.stdout.flush()

    return z_grid, mu_grid
    # end get_HDcalc

def get_fitopt_muopt_from_name(name):
    f = int(name.split("FITOPT")[1][:3])
    m = int(name.split("MUOPT")[1][:3])
    return f, m


def get_name_from_fitopt_muopt(f, m):
    return f"FITOPT{f:03d}_MUOPT{m:03d}"


def get_sys_scales(which_opt, submit_info, config):
    """
    Created nov 21 2025 by R.Kessler
    Re-write obsolete get_fitopt_scales to a more general method that works
    on both FITOPT ane MUOPT syst scales.
    Returns a dict mapping of [which_opt] numbers to (label, scale).

    Inputs:
      which_opt = 'FITOPT' or 'MUOPT', for LCFIT or BBC, respectively
      submit_info = contents of SUBMIT.INFO file for LCFIT or BBC stage
      config      = config file contents
    """

    if which_opt == 'FITOPT' :
        col_num   = 0
        col_label = 2
    elif which_opt == 'MUOPT' :
        col_num   = 0
        col_label = 1

        # protect against obsolete key (Nov 2025)
        if 'MUOPT_SCALES' in config:
            msgerr = f"\nERROR: MUOPT_SCALES key is no longer valid in config file; \n" \
                     f"\t define MUOPT sys scales in SYS_SCALE_FILE (along with FITOPT sys scales)"
            sys.exit(msgerr)

    else:
        sys.exit(f"ERROR: Invalid which_opt = {which_opt}")

    # - - - - - -
    key = which_opt + '_OUT_LIST'
    sysopt_list = submit_info[key]
    if sysopt_list is None:
        return None

    # - - - - - -
    sys_scale_file = config.setdefault(KEYNAME_SYS_SCALE_FILE,None)
    if sys_scale_file:
        sys_scales = read_yaml(sys_scale_file)
    else:
        sys_scales = { 0: (None,1.0) }

    result = {}
    for row in sysopt_list:

        number = row[col_num]
        label  = row[col_label]

        if label != "DEFAULT" and label is not None:
            if label not in sys_scales:
                pass
                #logging.warning(f"No FITOPT scale found for {label} ")
        scale = sys_scales.get(label, 1.0)
        d = int(number.replace(which_opt, ""))
        result[d] = (label, scale)

    result[0] = ( 'DEFAULT', 1.0 )

    return result
    # end get_sys_scales


def get_fitopt_scales(lcfit_info, config):
    """
    Returns a dict mapping FITOPT numbers to (label, scale).
    """

    # @@@@@@@@ OBSOLETE; MARK DELET @@@@@@@@@@@
    fitopt_list = lcfit_info["FITOPT_OUT_LIST"]
    if fitopt_list is None:
        return None

    # - - - - - -
    sys_scale_file = config.setdefault(KEYNAME_SYS_SCALE_FILE,None)
    if sys_scale_file:
        sys_scales = read_yaml(sys_scale_file)
    else:
        sys_scales = { 0: (None,1.0) }
    # @@@@@@@@ OBSOLETE; MARK DELET @@@@@@@@@@@

    result = {}
    for number, _, label, _ in fitopt_list:
        if label != "DEFAULT" and label is not None:
            if label not in sys_scales:
                pass
                #logging.warning(f"No FITOPT scale found for {label} ")
        scale = sys_scales.get(label, 1.0)
        d = int(number.replace("FITOPT", ""))
        result[d] = (label, scale)

    result[0] = ( 'DEFAULT', 1.0 )
    # @@@@@@@@ OBSOLETE; MARK DELET @@@@@@@@@@@
    return result
    # end get_fitopt_scales

def get_fitopt_scales_legacy(lcfit_info, sys_scales):
    # @@@@@@@@ OBSOLETE; MARK DELET @@@@@@@@@@@
    """
    Returns a dict mapping FITOPT numbers to (label, scale).
    """
    fitopt_list = lcfit_info["FITOPT_OUT_LIST"]

    if fitopt_list is None: return None

    # @@@@@@@@ OBSOLETE; MARK DELET @@@@@@@@@@@

    result = {}
    for number, _, label, _ in fitopt_list:
        if label != "DEFAULT" and label is not None:
            if label not in sys_scales:
                pass
                #logging.warning(f"No FITOPT scale found for {label} ")
        scale = sys_scales.get(label, 1.0)
        d = int(number.replace("FITOPT", ""))
        result[d] = (label, scale)
    return result
    # @@@@@@@@ OBSOLETE; MARK DELET @@@@@@@@@@@
    # end get_fitopt_scales_legacy

def get_muopt_scales(bbc_info, config):

    # @@@@@@@@ OBSOLETE; MARK DELET @@@@@@@@@@@
    # Created Nov 21 2025 by R.Kessler
    # Check both submit_info and input config for muopt scales

    muopt_list = bbc_info["MUOPT_OUT_LIST"]
    if muopt_list is None :
        return sys_scales

    sys_scales = { "DEFAULT" : 1.0 }

    # xxx if 'MUOPT_SCALES' in config:
    # xxx   sys_scales  = config["MUOPT_SCALES"]

    sys_scale_file = config.setdefault(KEYNAME_SYS_SCALE_FILE,None)
    if sys_scale_file:
        sys_scales = read_yaml(sys_scale_file)
    else:
        sys_scales = { 0: (None,1.0) }

    # @@@@@@@@ OBSOLETE; MARK DELET @@@@@@@@@@@

    result = {}
    for number, label, _ in muopt_list:
        if label != "DEFAULT" and label is not None:
            if label not in sys_scales:
                pass
            #logging.warning(f"No FITOPT scale found for {label} ")
        scale = sys_scales.get(label, 1.0)

        d = int(number.replace("MUOPT", ""))
        result[d] = (label, scale)

    result[0] = ( 'DEFAULT', 1.0 )
    # @@@@@@@@ OBSOLETE; MARK DELET @@@@@@@@@@@
    return result

def get_cov_from_diff(df1, df2, scale):

    """ Returns both the covariance contribution and summary stats
    (slope and mean abs diff).

    Jan 2025: return cov and diff to prepare for memory-reducing option
    """

    len1 = df1[VARNAME_MU].size
    len2 = df2[VARNAME_MU].size
    errmsg =   f"Oh no, len1={len1} and len2={len2}; " \
               f"looks like you have a different number of bins/supernova " \
               f"for your systematic and this is not good."
    assert len1 == len2, errmsg

    # Dec 29 2024 RK - remind explanation:
    # naive diff is df1['mu'] - df2['mu'], which works fine if redshifts
    # are the same in all systematics. For syst that change redshift
    # (e.g., zshift, vpec, and all zPHOT syst), need to subtract
    # df1['MUREF'] - df2['MUREF'] so that distance is shifted to correspond
    # to redshift of reference HD. Beware that MUREF/MUMODEL is an
    # approximation since we don't yet know the final fitted cosmology.
    diff = scale * ((df1[VARNAME_MU] - df1[VARNAME_MUREF]) - \
                    (df2[VARNAME_MU] - df2[VARNAME_MUREF])).to_numpy()

    # set infinite (or NaN) values to zero
    diff[~np.isfinite(diff)] = 0

    if FLAG_REDUCE_MEMORY:
        cov = None
    else:
        cov = diff[:, None] @ diff[None, :]

    # Determine the gradient using simple linear regression
    # ?? Dec 2024: What is this regression fit for ??
    DO_FIT = False
    if DO_FIT:
        reg = LinearRegression()
        weights = 1 / np.sqrt(0.003**2 + df1[VARNAME_MUERR].to_numpy()**2 \
                              + df2[VARNAME_MUERR].to_numpy()**2)
        mask = np.isfinite(weights)

        reg.fit(df1.loc[mask, [VARNAME_zHD]],
                diff[mask],
                sample_weight=weights[mask])
        coef = reg.coef_[0]
        mean_abs_deviation = np.average(np.abs(diff), weights=weights)
        max_abs_deviation  = np.max(np.abs(diff))
    else:
        coef, mean_abs_deviation, max_abs_deviation = 0, 0, 0


    return cov, diff, (coef, mean_abs_deviation, max_abs_deviation)
    # end get_cov_from_diff

def get_covsy_from_npzcovfile(cid_data_list, covfile):
    """ Gets cov matrix from a .npz file with keys CID, IDSURVEY, MU_COV. """

    npz_required_keys = {'CID', 'IDSURVEY', 'MU_COV'}

    c = np.load(covfile)
    file_keys    = set(c.keys())
    missing_keys = npz_required_keys - file_keys
    if missing_keys:
        raise KeyError(f"Missing required keys in the .npz file: {missing_keys}")

    CIDstr = np.char.add(np.char.add(c['CID'].astype(str), "_"), c['IDSURVEY'].astype(str))
    mask   = np.isin(CIDstr, cid_data_list)

    # Reconstruct the full covariance matrix from the upper triangular part
    n        = len(c['CID'])
    cov_triu = c['MU_COV']
    cov_full = np.zeros((n, n), dtype=cov_triu.dtype)
    cov_full[np.triu_indices(n)] = cov_triu
    cov_full += cov_full.T - np.diag(np.diag(cov_full))

    cov_selected    = cov_full[np.ix_(mask, mask)]
    CIDstr_selected = CIDstr[mask]
    n_cov           = cov_selected.shape[0]

    n_missing = 0
    n_use     = 0
    n_tot     = 0
    covsum    = 0.0
    covout    = np.zeros( (len(cid_data_list), len(cid_data_list)) )

    for i,j in zip(*np.triu_indices(n_cov)):

        n_tot += 1
        if n_tot % 10000 == 0 : logging.info(f"\t processing cov row {n_tot} ")

        if CIDstr_selected[i] in cid_data_list:
            j1 = cid_data_list.index(CIDstr_selected[i])
        else:
            n_missing += 1 ; continue

        if CIDstr_selected[j] in cid_data_list:
            j2 = cid_data_list.index(CIDstr_selected[j])
        else:
            n_missing += 1 ; continue

        n_use += 1
        mu_cov        = cov_selected[i,j]
        covout[j1,j2] = mu_cov
        covsum       += mu_cov  # diagnostic for regression test

    return covout, (n_tot, n_use, n_missing, covsum)
    # end get_covsy_from_npzcovfile

def get_covsys_from_datcovfile(n_data, cid_data_list, covfile):
    """ Gets cov matrix from a .dat(.gz) file with columns CID1, IDSURVEY1, CID2, IDSURVEY2, MU_COV. """

    #  check delimeter in cov sys file (comma or blank spaces)
    if '.gz' in covfile:
        c = gzip.open(covfile, 'r')
        is_gzip = True
    else:
        c = open(covfile, 'r')
        is_gzip = False

    lines = c.readlines()
    for line in lines:
        if is_gzip:  line  = line.decode('utf-8')
        if line[0] == '#' : continue
        if ',' in line:
            covsep = ','    # allow reading older style with commas
        else:
            covsep = r'\s+'  # spaces are default delimeter as of 6/2025

        break
    c.close()

    df_cov = pd.read_csv(covfile, float_precision='high', low_memory=False,
                         compression='infer', comment='#', delim_whitespace=False, sep=covsep )

    nrow_cov = len(df_cov)
    df_cov['CID1'] = df_cov['CID1'].astype(str) + "_" + df_cov['IDSURVEY1'].astype(str)
    df_cov['CID2'] = df_cov['CID2'].astype(str) + "_" + df_cov['IDSURVEY2'].astype(str)
    covout    = np.zeros( (n_data, n_data) )

    mask1 = df_cov['CID1'].isin(cid_data_list)
    mask2 = df_cov['CID2'].isin(cid_data_list)
    df_cov_select = df_cov[mask1 & mask2]
    nrow_cov_sel  = len(df_cov_select)
    logging.info(f"\t Require valid CID and reduce nrow(cov) = {nrow_cov} -> {nrow_cov_sel} ")

    n_missing = 0
    n_use     = 0
    n_tot     = 0
    covsum    = 0.0

    for i,row in df_cov_select.iterrows():

        n_tot += 1
        if n_tot % 10000 == 0 : logging.info(f"\t processing cov row {n_tot} ")

        CID1 = row['CID1']
        CID2 = row['CID2']
        j1 = -9;  j2 = -9
        if CID1 in cid_data_list:
            j1 = cid_data_list.index(CID1)
        else:
            n_missing += 1 ; continue

        if CID2 in cid_data_list:
            j2 = cid_data_list.index(CID2)
        else:
            n_missing += 1 ; continue

        n_use += 1
        mu_cov        = row['MU_COV']
        covout[j1,j2] = mu_cov
        covsum       += mu_cov  # diagnostic for regression test

    return covout, (n_tot, n_use, n_missing, covsum)
    # end get_covsys_from_datcovfile

def get_covsys_from_covfile(data, covfile):

    # Read and return extra covs (e.g., for VPEC)
    # Jun 2025: major refact to fix broken code; read gzip or unzip

    logging.info(f"Read extra cov from {covfile}")

    # convert data CID_IDSURVEY_FIELD back to CID_IDSURVEY because
    # there is no FIELD info extra_cov file.
    cid_data_list = data['CIDstr'].array
    cid_data_list = [ '_'.join(c.split('_')[0:2]) for c in cid_data_list]
    n_data        = len(cid_data_list)

    if '.npz' in covfile:
        covout, (n_tot, n_use, n_missing, covsum) = \
            get_covsy_from_npzcovfile(cid_data_list, covfile)
    else:
        covout, (n_tot, n_use, n_missing, covsum) = \
            get_covsys_from_datcovfile(n_data, cid_data_list, covfile)

    # - - - - - -
    (sgn, logcovdet)  = np.linalg.slogdet(covout)

    logging.info(f"\t {n_tot} extra COV rows processed.")
    logging.info(f"\t {n_use} extra COV rows stored .")
    logging.info(f"\t {n_missing} extra COV rows skipped that didn't match valid CID")
    logging.info(f"\t Diagnostic covsum = {covsum:.5e}")

    return covout, None, (0, 0, 0)
    # end get_covsys_from_covfile

def get_contributions(m0difs, fitopt_scales, muopt_labels,
                      muopt_scales, extracovdict):
    """ Gets a dict mapping 'FITOPT_LABEL|MUOPT_LABEL' to covariance)"""
    result_cov, result_mudif, slopes = {}, {}, []
    source_cov = {} # Jun 13 2025

    for name, df in m0difs.items():
        f, m = get_fitopt_muopt_from_name(name)
        logging.debug(f"Determining contribution for FITOPT {f}, MUOPT {m}")

        # Get label and scale for FITOPTS and MUOPTS. Note 0 index is DEFAULT

        # xxxxxx mark delete Nov 21 2025 xxxxxxxxx
        #if f == 0:
        #    fitopt_label = "DEFAULT"
        #    fitopt_scale = 1.0
        #else:
        #    fitopt_label, fitopt_scale = fitopt_scales[f]
        #muopt_label = muopt_labels[m] if m else "DEFAULT"
        #muopt_scale = muopt_scales.get(muopt_label, 1.0)
        # xxxxxxxxxxxxxxxxxxxx end mark xxxxxxx

        fitopt_label, fitopt_scale = fitopt_scales[f]
        muopt_label,  muopt_scale  = muopt_scales[m]

        logging.info(f"\t FITOPT{f:03d} has err_scale={fitopt_scale}, " \
                     f"MUOPT{m:03d} has err_scale={muopt_scale}")

        cov_label = f"{fitopt_label}|{muopt_label}"

        #if FLAG_WAIT: input(f"Press Enter to continue get_contribution for f={f} m={m}")

        # Depending on f and m, compute the contribution to the covariance matrix
        if f == f_REF and m == m_REF :
            # This is the base file, so don't return anything.
            # CosmoMC will add the diag terms itself.
            size = df[VARNAME_MU].size
            cov   = np.zeros((size, size))
            mudif = np.zeros(size)
            summary = 0, 0, 0
        elif m != m_REF :
            # This is a muopt, to compare it against the MUOPT000 for the same FITOPT
            df_compare = m0difs[get_name_from_fitopt_muopt(f, 0)]
            cov, mudif, summary = \
                get_cov_from_diff(df, df_compare, fitopt_scale*muopt_scale)
        else:
            # This is a fitopt with MUOPT000, compare to base file
            df_compare = m0difs[get_name_from_fitopt_muopt(0, 0)]
            cov, mudif, summary = \
                get_cov_from_diff(df, df_compare, fitopt_scale)

        result_cov[cov_label]   = cov
        result_mudif[cov_label] = mudif
        source_cov[cov_label]   = SOURCE_COV_MUDIF
        slopes.append([name, fitopt_label, muopt_label, *summary])

    # loop over EXTRA_COV labels
    for key, value in extracovdict.items():
        logging.info("# - - - - - - - - - - - - - - - - ")
        logging.info(f"Get extra cov from file for {key}")
        cov_file  = os.path.expandvars(value[1])
        cov, mudif, summary = get_covsys_from_covfile(df, cov_file)

        fitopt_label = 'DEFAULT'
        muopt_label  = key
        cov_label    = f"{fitopt_label}|{muopt_label}"
        result_cov[cov_label]   = cov
        result_mudif[cov_label] = mudif
        source_cov[cov_label]   = SOURCE_COV_FILE
        slopes.append([name, fitopt_label, muopt_label, *summary])

    # - - - -
    summary_df = pd.DataFrame(slopes, columns=["name", "fitopt_label", "muopt_label", "slope", "mean_abs_deviation", "max_abs_deviation"])
    summary_df = summary_df.sort_values(["slope", "mean_abs_deviation", "max_abs_deviation"], ascending=False)
    return result_cov, result_mudif, source_cov, summary_df
    # end get_contributions

def apply_filter(string, pattern):
    """ Used for matching COVOPTs to FITOPTs and MUOPTs"""
    string, pattern = string.upper(), pattern.upper()
    if pattern.startswith("="):
        return string == pattern[1:]
    elif pattern.startswith("+"):
        return pattern[1:] in string
    elif pattern.startswith("-"):
        return pattern[1:] not in string
    elif pattern == "":
        return True
    else:
        raise ValueError(f"Unable to parse COVOPT matching pattern {pattern}")


def get_covsys_from_covopt(covopt, contributions_cov, contributions_mudif, contributions_source, base, calibrators,
                            return_vectors=False):

    # Sep 2026: return_vectors=True additionally returns the per-systematic
    # Delta_mu vectors (already scaled by fitopt_scale*muopt_scale*sqrt(covopt_scale)
    # and, if applicable, masked at calibrator rows the same way the dense
    # covariance contribution is masked) that sum to exactly this COVOPT's
    # final_cov, i.e. final_cov == U @ U.T to floating-point precision, where
    # U is the (N, K) matrix formed by stacking these vectors as columns.
    # This is purely additive: default behavior (return_vectors=False) is
    # completely unchanged from before this option existed.

    # Parse covopts (from input config file) that look like
    #        "[cal] [+cal,=DEFAULT]"
    #
    # Split covopt into two terms so that extra pad spaces don't
    # break findall command (RK May 14 2021)
    #
    # 9.29.2022 RK - optional 3rd arg with sys scale ?
    #         "[cal] [+cal,=DEFAULT, SCALE=1.3]"
    #

    covopt_list = covopt.split() # break into two terms
    tmp0 = covopt_list[0]
    tmp1 = covopt_list[1]

    bracket_content0 = re.findall(r"\[(.*)\]",  tmp0)[0]
    bracket_content1 = re.findall(r"\[(.*)\]",  tmp1)[0]
    bracket_content1_list = bracket_content1.split(',')

    #  Sep 29 2022 RK - refactor parsing to allow 2 or 3 comma-sep
    #  items in 2nd bracket.
    label         = bracket_content0
    fitopt_filter = bracket_content1_list[0]
    muopt_filter  = bracket_content1_list[1]
    covopt_scale     = 1.0

    if len(bracket_content1_list) > 2 :  # err_scale (3rd item) is optional
        sig_scale    = float(bracket_content1_list[2])
        covopt_scale = sig_scale * sig_scale

    logging.info(f"Compute cov for {label:14}  [cov scale={covopt_scale:.3f}]")

    # generic message-content for debug or error
    msg_content1 =  \
        f"COV({label}): FITOPT/MUOPT filters = " \
        f"'{fitopt_filter}' / {muopt_filter} | " \
        f" covopt_scale={covopt_scale}"


    fitopt_filter = fitopt_filter.strip()
    muopt_filter  = muopt_filter.strip()
    logging.debug(f"Compute {msg_content1}")

    final_cov = None

    if calibrators: # Cepheid calibrators don't have z-syst
        mask_calib = base.reset_index()["CID"].isin(calibrators)

    if FLAG_REDUCE_MEMORY:
        contributions = contributions_mudif
    else:
        contributions = contributions_cov

    # Sep 2026: vectors accumulated when return_vectors=True. vec_labels
    # tracks which key each column came from (for provenance in the output
    # file); vectors_incomplete becomes True if any matched contribution
    # cannot be represented as a single rank-1 vector (an EXTRA_COV read
    # from an external file, or the legacy FLAG_REDUCE_MEMORY=False path),
    # in which case the caller should not trust/write the factorized output
    # for this COVOPT even though final_cov itself is still fully correct.
    vectors = [] if return_vectors else None
    vec_labels = [] if return_vectors else None
    vectors_incomplete = False

    # - - - - -
    t_start = time.time()
    n_cov = 0

    for key, tmp  in contributions.items():

        source = contributions_source[key]

        fitopt_label, muopt_label = key.split("|")

        apply_fitopt = apply_filter(fitopt_label, fitopt_filter)
        apply_muopt  = apply_filter(muopt_label,  muopt_filter)
        apply_vpec   = apply_filter(fitopt_label, "+VPEC") or \
                       apply_filter(muopt_label,  "+VPEC")
        apply_zshift = apply_filter(fitopt_label, "+ZSHIFT") or \
                       apply_filter(muopt_label,  "+ZSHIFT")

        if apply_fitopt and apply_muopt :

            is_vector_contribution = (source != SOURCE_COV_FILE) and FLAG_REDUCE_MEMORY
            # the all-zero reference contribution (f=f_REF, m=m_REF) is a
            # valid, exact zero contribution to final_cov either way, but
            # skip it silently from the vector list (not "incomplete") to
            # avoid an inflated, wasted all-zero column in U
            is_zero_vector = is_vector_contribution and not np.any(tmp)

            if source == SOURCE_COV_FILE:
                cov = contributions_cov[key]  # cannot build cov-from-file using mudif (6.2025)
            elif FLAG_REDUCE_MEMORY:
                cov = tmp[:, None] @ tmp[None, :]    # tmp = mudif array
            else:
                cov = tmp                            # tmp is cov for this contribution

            if final_cov is None:
                final_cov = cov.copy()
                final_cov *= 0.0
            if True:
                # If calibrators and  VPEC term, filter out calib
                # ??DJB??
                if calibrators and (apply_vpec or apply_zshift):
                    print(f"FITOPT {fitopt_label} MUOPT {muopt_label} " \
                          f"ignored for calibrators...")
                    cov2 = cov.copy()
                    cov2[mask_calib, :] = 0
                    cov2[:, mask_calib] = 0
                    final_cov += cov2 * covopt_scale
                    del cov2
                    gc.collect()  # for release of memory

                    if return_vectors and not is_zero_vector:
                        if is_vector_contribution:
                            # zeroing an outer product's calibrator rows AND
                            # columns is identical to zeroing those same
                            # entries of the vector before outer-producting it
                            vmasked = tmp.copy()
                            vmasked[mask_calib.to_numpy()] = 0.0
                            vectors.append(vmasked * np.sqrt(covopt_scale))
                            vec_labels.append(key)
                        else:
                            vectors_incomplete = True
                else:
                    # nominal usage here
                    final_cov += cov * covopt_scale
                    n_cov += 1

                    if return_vectors and not is_zero_vector:
                        if is_vector_contribution:
                            vectors.append(tmp * np.sqrt(covopt_scale))
                            vec_labels.append(key)
                        else:
                            vectors_incomplete = True

            del tmp, cov # Jan 2025
            gc.collect()  # for release of memory

    # - - - - - -
    t_make_mat = time.time() - t_start
    logging.info(f"\t ({t_make_mat:.1f} sec to sum {n_cov} contributions to {label})")

    assert final_cov is not None,  f"No syst matches {msg_content1}\n final_cov = {final_cov} "

    if return_vectors:
        U = np.column_stack(vectors) if len(vectors) > 0 else np.zeros((final_cov.shape[0], 0))
        return label, final_cov, covopt_scale, U, vec_labels, vectors_incomplete

    return label, final_cov, covopt_scale
    # end get_covsys_from_covopt


def get_cov_invert(args, label, cov_sys, muerr_stat_list):

    # Created Jan 5 2024 by R.Kessler
    # move this code out of get_cov_from_covopt() so that a flag
    # can be easily put around calling this method.


    #logging.info(f"\t Invert covtot for {label}")
    t_start = time.time()
    size    = len(muerr_stat_list)
    do_test_posdef = size <= args.mxsize_test_posdef

    try:
        # CosmoMC will add the diag terms,
        # so lets do it here and make sure its all good
        diag_muerr_cov = np.diag(muerr_stat_list**2)
        covtot         = cov_sys + diag_muerr_cov # cov, not cov^-1 yet


        # First just try and invert it to catch singular matrix errors
        # precision -> covtot_inv
        logging.info(f"\t\t WAIT for {label} covtot invert process ... ")
        covtot_inv = np.linalg.inv(covtot)
        t_inv      = time.time()
        str_tproc = f"({t_inv-t_start:.2f} sec)"
        logging.info(f"\t\t {label} covtot has been inverted {str_tproc}")

        # A.Mitra, May 2022
        # Check if matrix is unitary and pos-definite.
        pr   = np.dot(covtot,covtot_inv)
        pr   = np.round(pr,decimals=3)
        logging.info(f"\t\t WAIT for {label} unitarity check ... ")
        flag = is_unitary(np.round(pr,decimals=2))
        t_uni= time.time()
        str_tproc = f"({t_uni-t_inv:.2f} sec)"
        if flag :
            logging.info(f"\t\t {label} covtot is UNITARY {str_tproc}")
        else :
            logging.warning(f"\t {label} covtot is not UNITARY {str_tproc}")

        # Jan 2025: skip pos-def check on large matrices since it can be very slow
        if do_test_posdef:
            flag2     = is_pos_def(np.round(covtot_inv,decimals=3))
            t_posdef  = time.time()
            str_tproc = f"({t_posdef-t_uni:.2f} sec)"
            if flag2:
                logging.info(f"\t\t {label} covtot_inv is Pos-Definite {str_tproc}")
            else :
                logging.warning(f"\t {label} covtot_inv is not Pos-Definite {str_tproc}")

            # check that COV is well conditioned to deal with float precision
            epsilon = sys.float_info.epsilon
            cond    = np.linalg.cond(covtot_inv)
            t_cond  = time.time()
            str_tproc = f"({t_cond-t_posdef:.2f} sec)"
            logging.info(f"\t\t {label} covtot_inv condition = {cond:.3f} {str_tproc}")
            msgerr  = f"{label} covtot_inv is ill-conditioned and cannot be inverted"
            assert cond < 1 / epsilon, msgerr

    except np.linalg.LinAlgError as ex:
        logging.exception(f"Unable to invert covariance matrix for COVOPT {label}")
        raise ex

    t_tot = time.time() - t_start
    logging.info(f"\t\t TOTAL {label} invert+diagnostic time: {t_tot:.1f} sec")

    return covtot_inv, t_tot

    # end get_cov_invert


def is_unitary(matrix: np.ndarray) -> bool:
    # Created May 2022 by A.Mitra
    # Return true if input matrix is unitary
    unitary = True
    n = len(matrix)

    tmp1 = np.eye(n)
    tmp2 = matrix.dot( matrix.transpose().conjugate())
    tmpdif = tmp1 - tmp2
    error  = np.linalg.norm(tmpdif)

    error_max = np.finfo(matrix.dtype).eps * 10.0 * n
    if not(error < error_max ):
        unitary = False

    return unitary
    # end is_unitary

def is_pos_def(x):
    # Created May 2022 by A.Mitra
    # return True of input matrix x is Postive Definite
    return np.all(np.linalg.eigvals(x) > 0)
    # end is_pos_def

def write_standard_output(config, args, covsys_list, base,
                          data, label_list, factorized_list=None):

    # Created 9.22.2021 by R.Kessler
    # Write standard cov matrices and HD for cosmology fitting programs;
    # e.g., wfit, CosmoSIS, firecrown ...
    # Note that CosmoMC uses a more specialized output created
    # by write_cosmomc_output().

    # P. Armstrong 05 Aug 2022
    # Add option to create hubble_diagram.txt for each systematic as well
    #
    # R.Kessler Jan 2025
    #  To reduce memory consumption for large HDs, compute covtot_inv here,
    #  then delete it (from memory) after writing output

    unbinned       = args.unbinned
    label_cov_rows = args.label_cov_rows
    outdir         = Path(os.path.expandvars(config["OUTDIR"]))
    os.makedirs(outdir, exist_ok=True)

    args.t_invert_sum = 0.0
    args.t_write_sum  = 0.0

    # Apr 30 2022: get array of muerr_sys(ALL) for diagnostic output
    config['muerr_sys_list']    = get_muerr_sys(covsys_list)


    # 9.16.2025 - load size of HD and number of z-bins for binned
    label0  = label_list[0]
    HD_size = len(data[label0])
    config['HD_size'] = HD_size
    if args.binned:  config['nbin_z'] = HD_size  # for binned, nbin_z = HD_size

    # - - - -
    # P. Armstrong 05 Aug 2022: Write HD for each label
    t0 = time.time()

    for label in label_list:
        base_name = get_name_from_fitopt_muopt(f_REF, m_REF)

        # If creating HD for nominal, write to hubble_diagram.txt
        if label == base_name:
            data_file = outdir / HD_FILENAME
        else:
            data_file = outdir / f"{label}_{HD_FILENAME}"

        if unbinned :
            write_HD_unbinned(config, data_file, data[label] )
        else:
            write_HD_binned(config, data_file, data[label])

    args.t_write_sum += (time.time() - t0)

    # write covariance matrices and datasets
    opt_cov = 0  # no comment in cov file
    if label_cov_rows: opt_cov+=1

    non_zero_dict = {}
    n_warn_zero = 0

    for i, (label, covsys) in enumerate(covsys_list):

        logging.info(f"# - - - - - - - - - - - - - - - - - - - -")

        non_zero_count       = np.count_nonzero(covsys)
        non_zero_dict[label] = non_zero_count
        if non_zero_count == 0: n_warn_zero += 1

        if config['write_covsys']:
            base_file   = get_cov_filename(i, PREFIX_COVSYS, args.write_format_cov)
            cov_file    = outdir / base_file
            t_write = write_covariance_driver(args, cov_file, covsys, opt_cov, data)
            args.t_write_sum += t_write

        # Apr 2024: check writing covtot_inv
        if config['write_covtot_inv']:

            # perform inversion here, then delete it from memory after writing it to file.
            covtot_inv, t_invert  = \
                get_cov_invert(args, label, covsys, base[VARNAME_MUERR])
            base_file   = get_cov_filename(i, PREFIX_COVTOT_INV, args.write_format_cov)
            cov_file    = outdir / base_file
            t_write = write_covariance_driver(args, cov_file, covtot_inv, opt_cov, data)
            args.t_write_sum += t_write

            tracemalloc_snapshot(args, f'Stage 50: after inverting {label}')

            # resource control/monitor
            del covtot_inv   # avoid memory pile up (Jan 2025)
            gc.collect()     # ensure release of memory
            args.t_invert_sum += t_invert

        if config['write_covtot']:
            base_file  = get_cov_filename(i, PREFIX_COVTOT, args.write_format_cov)
            cov_file   = outdir / base_file
            covtot     = covsys + np.diag(base[VARNAME_MUERR]**2) # cov
            t_write    = write_covariance_driver(args, cov_file, covtot, opt_cov, data)
            args.t_write_sum += t_write

            # resource control/monitor
            del covtot
            gc.collect()

        # Sep 2026: optional additive factorized (D + U U^T) output.
        # D is the same statistical diagonal for every COVOPT; U (N x K)
        # holds the per-systematic Delta_mu vectors that sum, via U @ U.T,
        # to exactly this COVOPT's covsys (to floating-point precision).
        if config.get('write_factorized', False) and factorized_list is not None:
            _, U, vec_labels, incomplete = factorized_list[i]
            if incomplete:
                logging.warning(
                    f"\t *** Factorized output for {label} SKIPPED: at least "
                    f"one matched contribution (e.g. an EXTRA_COV file) "
                    f"cannot be represented as a rank-1 vector ***")
            else:
                # always npz regardless of --write_format_cov: write_covariance_factorized()
                # calls np.savez() unconditionally, so the recorded filename must match that,
                # not whatever dense-cov format (text/csv) the user selected (bug fix, Sep 2026)
                base_file = get_cov_filename(i, PREFIX_COVFACTORIZED, WRITE_FORMAT_COV_NPZ)
                cov_file  = outdir / base_file
                t_write   = write_covariance_factorized(
                    cov_file, base[VARNAME_MUERR].to_numpy()**2, U, vec_labels)
                args.t_write_sum += t_write


    # - - - - - -
    # print warnings for covsys that have all zeros
    if n_warn_zero > 0:
        logging.info('')
        for label, non_zero in non_zero_dict.items():
            if non_zero == 0:
                logging.info(f"\t *** WARNING: all covsys({label}) elements are 0 ***")
        logging.info('')

    return
    # end write_standard_output


def get_cov_filename(i, prefix, write_format_cov):
    # Created Oct 13 2022 by R.Kessler:
    # return name of cov file for input prefix and systematic index i
    prefix_plus_index  = f"{prefix}_{i:03d}"
    suffix     = SUFFIX_COV_DICT[write_format_cov]
    cov_file   = prefix_plus_index + '.' + suffix
    return cov_file
    # end get_cov_filename

def get_muerr_sys(covs):

    # Created April 30 2022
    # return array of muerr_sys = sqrt(COVSYS_diag)
    # to indicate size of syst. error for each HD entry.

    muerr_sys_list = None

    covsys_all = None
    for i, (label, cov) in enumerate(covs):
        if label == "ALL":
            covsys_all = cov

    if covsys_all is not None :
        covdiag_list = covsys_all.diagonal()
        muerr_sys_list = np.sqrt(covdiag_list)

    return muerr_sys_list
    # end get_muerr_sys

# =====================================
# cosmomc utilities

def write_cosmomc_output(config, args, covs, base):

    # Copy & modify INI files.
    # Create covariance matrices
    # Create dataset file

    logging.info("")
    logging.info("# - - - - - - - - - - - - - - - - - - - - - - - -")
    logging.info(f"       OUTPUT FOR COSMOMC-JLA ")

    OUTDIR           = config["OUTDIR"]
    cosmomc_path     = config["COSMOMC_TEMPLATES_PATH"]
    dataset_file     = config["COSMOMC_DATASET_FILE"]
    unbinned         = args.unbinned

    out              = Path(OUTDIR) / SUBDIR_COSMOMC
    dataset_template = Path(cosmomc_path) / dataset_file
    dataset_files    = []

    os.makedirs(out, exist_ok=True)

    # Create lcparam file

    data_file      = out / f"data.txt"
    data_file_wCID = out / f"data_wCID.txt"
    prefix_covsys  = "sys"
    write_cosmomc_HD(data_file, base, unbinned)
    write_cosmomc_HD(data_file_wCID, base, unbinned, cosmomc_format=False)

    # Create covariance matrices and datasets
    opt_cov = 0     # write cov with no comments
    for i, (label, cov) in enumerate(covs):
        dataset_file = out / f"dataset_{i}.txt"
        covsyst_file = out / f"{prefix_covsys}_{i}.txt"

        t_write = write_covariance_text(covsyst_file, cov, opt_cov, None)
        write_cosmomc_dataset(dataset_file, data_file,
                              covsyst_file, dataset_template)
        dataset_files.append(dataset_file)

    # Copy some INI files
    ini_files = [f for f in os.listdir(cosmomc_path) if f.endswith(".ini") or f.endswith(".yml") or f.endswith(".md")]
    for ini in ini_files:
        op = Path(cosmomc_path) / ini

        if ini in ["base.ini"]:
            # If its the base.ini, just copy it
            npath = out / ini
            shutil.copy(op, npath)
        else:
            # Else we need one of each ini per covopt
            for i, _ in enumerate(covs):
                # Copy with new index
                npath = out / ini.replace(".ini", f"_{i}.ini")
                shutil.copy(op, npath)

                basename = os.path.basename(npath).replace(".ini", "")

                # Append the dataset info
                with open(npath, "a+") as f:
                    f.write(f"\nfile_root={basename}\n")
                    f.write(f"jla_dataset={dataset_files[i]}\n")


    logging.info("# - - - - - - - - - - - - - - - - - - - - - - - -")
    logging.info("")

    # end write_cosmomc_output

def write_cosmomc_dataset(path, data_file, cov_file, template_path):
    with open(template_path) as f_in:
        with open(path, "w") as f_out:
            f_out.write(f_in.read().format(data_file=data_file,
                                           cov_file=cov_file))
    # end write_cosmomc_dataset

def write_cosmomc_HD(path, base, unbinned, cosmomc_format=True):

    if not cosmomc_format:
        if unbinned:
            varlist = [VARNAME_CID, VARNAME_IDSURVEY, VARNAME_zHD,
                       VARNAME_MU, VARNAME_MUERR]
        else:
            varlist = [VARNAME_zHD, VARNAME_MU, VARNAME_MUERR]

        base[varlist].to_csv(path, sep=" ", index=False, float_format="%.5f")
        return

    zs   = base[VARNAME_zHD].to_numpy()
    mu   = base[VARNAME_MU].to_numpy()
    mbs  = -19.36 + mu
    mbes = base[VARNAME_MUERR].to_numpy()

    # I am so sorry about this, but CosmoMC is very particular
    logging.info(f"Write HD to {path}")
    with open(path, "w") as f:
        f.write("#name zcmb    zhel    dz mb        dmb     x1 dx1 color dcolor 3rdvar d3rdvar cov_m_s cov_m_c cov_s_c set ra dec biascor\n")
        for i, (z, mb, mbe) in enumerate(zip(zs, mbs, mbes)):
            f.write(f"{i:5d} {z:6.5f} {z:6.5f} 0  {mb:8.5f} {mbe:8.5f} " \
                    f"0 0 0 0 0 0 0 0 0 0 0 0\n")

    # end write_cosmomc_HD

# ========= end cosmomc utils ====================


def write_HD_binned(config, path, base):

    # Dec 2020
    # Write standard binned HD format for BBC method
    # Sep 30 2021: replace csv format with SNANA fitres format
    # Apr 30 3022: check muerr_sys_list

    muerr_sys_list = config['muerr_sys_list']

    unbinned = False

    logging.info(f"Write binned HD to {path}")

    wrflag_nevt   = (VARNAME_NEVT_BIN in base)
    wrflag_syserr = (muerr_sys_list is not None)
    wrflag_musim  = not config[KEYNAME_ISDATA]   # Apr 1 2025

    keyname_row = f"{VARNAME_ROW}:"
    varlist = f"{VARNAME_ROW} {VARNAME_zHD} {VARNAME_zHEL} " \
              f"{VARNAME_MU} {VARNAME_MUERR}"

    name_list   = base[VARNAME_ROW].to_numpy()
    zHD_list    = base[VARNAME_zHD].to_numpy()
    mu_list     = base[VARNAME_MU].to_numpy()
    muerr_list  = base[VARNAME_MUERR].to_numpy()

    if wrflag_nevt:
        varlist += f"  {VARNAME_NEVT_BIN}"
        nevt_list = base[VARNAME_NEVT_BIN].to_numpy()
    else:
        nevt_list = muerr_list  # anything to allow for loop with zip

    if wrflag_syserr:
        varlist += f" {VARNAME_MUERR_SYS}"
        syserr_list = muerr_sys_list
    else:
        syserr_list = muerr_list # anything to allow zip loop

    if wrflag_musim:
        varlist += ' MUSIM'
        zcalc_grid    = config['zcalc_grid']
        mucalc_grid   = config['mucalc_grid']

    with open(path, "w") as f:
        write_HD_comments(f, config, unbinned, wrflag_syserr, False, wrflag_musim )

        f.write(f"VARNAMES: {varlist}\n")
        for (name, z, mu, muerr, nevt, syserr) in \
            zip(name_list, zHD_list, mu_list, muerr_list,
                nevt_list, syserr_list):
            val_list = f"{name:<6}  {z:6.5f} {z:6.5f} {mu:8.5f} {muerr:8.5f} "
            if wrflag_nevt:
                val_list += f" {nevt:4d} "
            if wrflag_syserr:
                val_list += f" {syserr:8.5f}"
            if wrflag_musim:
                musim  = np.interp(z, zcalc_grid, mucalc_grid.value )
                val_list += f" {musim:7.4f}"

            f.write(f"{keyname_row} {val_list}\n")
    return

    # end write_HD_binned

def write_HD_unbinned(config, path, base):

    # Dec 2020
    # Write standard unbinned HD format for BBC method
    # Sep 30 2021: replace csv format with SNANA fitres format
    # Apr 30 2022: pass muerr_sys_list

    #if "CID" in df.columns:

    muerr_sys_list = config['muerr_sys_list']

    unbinned = True
    logging.info(f"Write unbinned HD to {path}")

    #print(f"\n xxx base=\n{base} \n")

    varname_row = "CID"
    keyname_row = "SN:"

    varlist = f"{varname_row} {VARNAME_IDSURVEY} " \
              f"{VARNAME_zHD} {VARNAME_zHEL} " \
              f"{VARNAME_MU} {VARNAME_MUERR}"

    name_list   = base[VARNAME_CID].to_numpy()
    idsurv_list = base[VARNAME_IDSURVEY].to_numpy()
    field_list  = base[VARNAME_FIELD].to_numpy()  # Feb 23 2025
    zHD_list    = base[VARNAME_zHD].to_numpy()
    zHEL_list   = base[VARNAME_zHEL].to_numpy()
    mu_list     = base[VARNAME_MU].to_numpy()
    muerr_list  = base[VARNAME_MUERR].to_numpy()

    # check for optional quantities that may not exist in older files
    found_muerr_vpec   = VARNAME_MUERR_VPEC in base
    found_muerr_sys    = muerr_sys_list is not None
    found_pbeams       = VARNAME_PROBCC_BEAMS in base  # Jan 2024
    found_musim_cospar_biascor = not config[KEYNAME_ISDATA]

    if found_muerr_vpec :
        varlist += f" {VARNAME_MUERR_VPEC}"
        muerr2_list = base[VARNAME_MUERR_VPEC].to_numpy()
    else:
        muerr2_list = muerr_list # anything for zip command

    if found_muerr_sys:
        varlist += f" {VARNAME_MUERR_SYS}"
        syserr_list = muerr_sys_list
    else:
        syserr_list = muerr_list # anything for zip command

    if found_pbeams:
        varlist += f" {VARNAME_PROBIA_BEAMS}"
        pbeams_list = base[VARNAME_PROBCC_BEAMS].to_numpy()
        pbeams_list = 1.0 - pbeams_list # convert to Ia prob (instead of CC prob)
    else:
        pbeams_list = muerr_list # anything for zip command


    if found_musim_cospar_biascor:
        varlist += f" MUSIM"
        zcalc_grid    = config['zcalc_grid']
        mucalc_grid   = config['mucalc_grid']

    # - - - - - - -

    with open(path, "w") as f:
        write_HD_comments(f, config, unbinned, found_muerr_sys, found_pbeams, found_musim_cospar_biascor )
        f.write(f"VARNAMES: {varlist}\n")

        for (name, idsurv, zHD, zHEL, mu, muerr, muerr2, syserr, pbeams) in \
            zip(name_list, idsurv_list, zHD_list, zHEL_list,
                mu_list, muerr_list, muerr2_list, syserr_list, pbeams_list ):
            val_list = f"{name:<10} {idsurv:3d} " \
                       f"{zHD:6.5f} {zHEL:6.5f} " \
                       f"{mu:8.5f}  {muerr:8.5f}"
            if found_muerr_vpec: val_list += f" {muerr2:8.5f}"
            if found_muerr_sys:  val_list += f" {syserr:8.5f}"
            if found_pbeams:     val_list += f" {pbeams:8.5f}"

            if found_musim_cospar_biascor:
                musim  = np.interp(zHD, zcalc_grid, mucalc_grid.value )
                val_list += f" {musim:7.4f}"

            f.write(f"{keyname_row} {val_list}\n")
    return
    # end write_HD_unbinned

def write_HD_comments(f, config, unbinned, wrflag_syserr, wrflag_pbeams, wrflag_musim ):

    # Apr 2025: write rebin info is rebin options is set

    f.write(f"# zHD       = redshift in CMB frame with VPEC correction\n")

    if unbinned:
        txt_zHEL = "helio redshift (beware: no VPEC corr)"
    else:
        txt_zHEL = "zHD"
    f.write(f"# zHEL      = {txt_zHEL} \n")

    f.write(f"# MU        = distance modulus corrected for bias and " \
            "contamination\n")
    f.write(f"# MUERR     = stat-uncertainty on MU \n")

    if wrflag_syserr:
        f.write(f"# MUERR_SYS = sqrt(COVSYS_DIAG) for 'ALL' sys " \
                "(diagnostic)\n")

    if wrflag_pbeams:
        f.write(f"# PROB1A_BEAMS = SNIa BEAMS probability from BBC " \
            "(diagnostic)\n")

    if wrflag_musim :
        f.write(f"# MUSIM     = mu computed with biasCor cosmology " \
                "(diagnostic)\n")

    # write ISDATA flag as comment in HD
    ISDATA = config[KEYNAME_ISDATA]
    f.write(f"# {KEYNAME_ISDATA}: {ISDATA}   "\
            "# flag for cosmology fitter to choose blind option\n")

    is_rebin  = config['nbin_x1'] > 0 and config['nbin_c'] > 0
    if is_rebin:
        f.write(f"#\n")
        nbin_z  = config['nbin_z']
        nbin_x1 = config['nbin_x1']
        nbin_c  = config['nbin_c']
        str_bins_x1 = config['str_bins_x1']
        str_bins_c  = config['str_bins_c']
        f.write(f"# nrebin(z/x1/c) = {nbin_z} / {nbin_x1} / {nbin_c} \n")
        f.write(f"# rebin(z):  see IZBIN in BBC-output FITRES file\n")
        f.write(f"# rebin(x1): {str_bins_x1} \n")
        f.write(f"# rebin(c):  {str_bins_c} \n")

    f.write(f"#\n")

    return
    # end write_HD_comments

def write_covariance_driver(args, cov_file, covtot, opt_cov, data):

    # Created Sep 17 2025 by R.Kessler
    # driver to write cov matrix in user-specified format
    # Method returns time (sec) to write.

    if args.write_cov_npz:
        t_write = write_covariance_npz(cov_file, covtot)
    elif args.write_cov_text:
        t_write = write_covariance_text(cov_file, covtot, opt_cov, data)
    elif args.write_cov_csv:
        t_write = write_covariance_csv(cov_file, covtot, opt_cov, data)
    else:
        sys.exit(f"\n ERROR: unknown format to write cov matrix.")

    return t_write

def write_covariance_text(path, cov, opt_cov, data):
    # Inputs  :
    # path    : the filename of the output covariance matrix
    # cov     : covariance matrix
    # opt_cov : 1 --> label each row (for diagnostics)
    # data    :  information for opt_cov = 1
    # write cov matrix to path; return time to write (seconds)

    add_labels     = (opt_cov == 1) # label some elements for human readability
    file_base      = os.path.basename(path)
    nrow           = cov.shape[0]
    t0             = time.time()

    logging.info(f"Write to {file_base}")

    # RK - write diagnostic to stdout for regression test
    detcov_test(path,cov)

    # - - - - -
    # Write out the matrix
    nwr = 0 ; rownum = -1; colnum=-1

    if '.gz' in str(path):
        f = gzip.open(path,"wt", compresslevel=6 )
    else:
        f = open(path,"wt")

    f.write(f"{nrow}\n")

    if add_labels:
        string_tmp = ""
        n_tmp = 0

        HD_TMP     = data['FITOPT000_MUOPT000']
        row_info_dict = {
            'CID_LIST'      : HD_TMP[VARNAME_CID].to_list(),
            'IDSURVEY_LIST' : HD_TMP[VARNAME_IDSURVEY].to_list(),
            'zHD_LIST'      : HD_TMP[VARNAME_zHD].to_list()
        }

        # this is slower with f.write for each cov element
        for c in cov.flatten():
            label = get_label_cov_flatten(nwr, nrow, row_info_dict )
            string_tmp += f"{c:13.6e} {label}\n"
            n_tmp += 1
            nwr   += 1
            if n_tmp == 50000 :
                logging.info(f"\t Write next cov chunk at n_write = {nwr}")
                f.write(f"{string_tmp}") ;       f.flush()
                n_tmp = 0;    string_tmp = ""

    else:
        # write cov without labels
        # write in chunks to handle VERY large arrays (Nov 2024)
        cov_flat  = cov.flatten()
        CHUNK     = 5000000      # write this many elements per f.write
        n_wr      = 0
        n_tot     = nrow * nrow
        n_chunk_expect = int(n_tot / CHUNK ) + 1
        n_chunk   = 0
        while n_wr < n_tot:
            j0 = n_wr
            j1 = min(j0 + CHUNK, n_tot)
            str_cov = '\n'.join([str(f"{x:13.6e}") for x in cov_flat[j0:j1]  ] )
            n_wr    += CHUNK
            n_chunk += 1
            M = j1 * 1.0E-6  # number of elements, millions
            if M > 0.2:
                str_stat = f"({M:.1f} million)"  # write total stats for large matrix
            else:
                str_stat = ""   # write nothing for small cov

            logging.info(f"\t\t Write chunk {n_chunk} of {n_chunk_expect}  {str_stat}")
            f.write(f"{str_cov}\n")
            f.flush()

    f.close()
    t_write = time.time() - t0
    return t_write
    # end write_covariance_text

def write_covariance_csv(path, cov, opt_cov, data):

    # Created Sep 17 2025: write multi-column csv table for making plots;
    #    WARNING: not for cosmology fitting
    #
    # Inputs  :
    # path    : the filename of the output covariance matrix
    # cov     : covariance matrix
    # opt_cov : 1 --> label each row (for diagnostics)
    # data    :  information for opt_cov = 1
    # write cov matrix to path; return time to write (seconds)

    add_labels     = (opt_cov == 1) # label some elements for human readability
    file_base      = os.path.basename(path)
    nrow           = cov.shape[0]
    t0             = time.time()

    logging.info(f"Write to {file_base}")

    # - - - - -
    # Write out the matrix
    nwr = 0 ; rownum = -1; colnum=-1

    if '.gz' in str(path):
        f = gzip.open(path,"wt", compresslevel=6 )
    else:
        f = open(path,"wt")

    f.write(f"VARNAMES:  ROW  index1d irow  jcol  COV \n")

    # this is slower with f.write for each cov element
    for c in cov.flatten():
        colnum  = int(nwr/nrow) # ex : nwr = 56, nrow = 5, 11 = column
        rownum  = nwr % nrow
        index1d = nwr+1
        line    = f"ROW:  {index1d:5d}  {index1d:5d}  {rownum:3d}  {colnum:3d}  {c:13.9f}"
        nwr    += 1
        f.write(f"{line}\n") ;
        f.flush()


    f.close()
    t_write = time.time() - t0
    return t_write
    # end write_covariance_csv


def write_covariance_npz(path, cov):
    # Inputs :
    #   path : the filename of the output covariance matrix
    #   cov  : covariance matrix
    # write cov matrix to path in npz format;
    # return time to write (seconds)

    file_base      = os.path.basename(path)
    path_no_ext    = os.path.splitext(path)[0]
    t0             = time.time()

    logging.info(f"Write to {file_base} ")

    detcov_test(path,cov)

    cov_triu = cov[np.triu_indices_from(cov)].astype(np.float32)
    npz_arg_dict = {
        'nsn' :  [len(cov)],
        'cov' :  cov_triu,
        'allow_pickle' : False
    }

    # Feb 4 2026: no longer compress npz output because wfit C code can't read it
    np.savez(path_no_ext, **npz_arg_dict)

    # xxxxxxx mark delete: wfit C code can no longer read compressed npz xxxxxxx
    #np.savez_compressed(
    #    path_no_ext,
    #    nsn = [len(cov)],
    #    cov = cov[np.triu_indices_from(cov)].astype(np.float32),
    #    allow_pickle = False )
    # xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx

    t_write = time.time() - t0
    return t_write
    # end write_covariance_npz

def write_covariance_factorized(path, diag_D, U, vec_labels):
    # Sep 2026: write the factorized D + U U^T representation of a
    # covariance product (see get_covsys_from_covopt return_vectors=True).
    # Inputs:
    #   path       : output filename (extension stripped/ignored, npz added)
    #   diag_D     : (N,) statistical variance (diagonal of D)
    #   U          : (N, K) matrix; columns are the per-systematic Delta_mu
    #                vectors, already scaled so that U @ U.T reproduces the
    #                covariance product's systematic part exactly
    #   vec_labels : length-K list of "FITOPT_LABEL|MUOPT_LABEL" strings,
    #                one per column of U, for provenance
    # This is purely an ADDITIVE product: reading it back and computing
    # diag(diag_D) + U @ U.T reproduces the corresponding dense covariance
    # to floating-point precision; nothing about the existing dense outputs
    # changes because this function exists.

    file_base   = os.path.basename(path)
    path_no_ext = os.path.splitext(path)[0]
    t0          = time.time()

    n, k = U.shape
    logging.info(f"Write to {file_base} (N={n}, K={k})")

    # Oct 2026: write log|det(cov)| to stdout for regression test, same
    # format as the dense writers (factorized is now the default output)
    detcov_factorized_test(path, diag_D, U)

    # float64 throughout: U is only N x K (K ~ tens), negligibly small
    # compared to a dense N x N covariance even at full double precision,
    # so there is no reason to trade precision for size here the way the
    # dense covtot_inv/covsys products do (float32 upper-triangle).
    npz_arg_dict = {
        'nsn'        : [n],
        'diag'       : diag_D.astype(np.float64),
        'U'          : U.astype(np.float64),
        'vec_labels' : np.array(vec_labels),
        'allow_pickle' : False
    }
    np.savez(path_no_ext, **npz_arg_dict)

    t_write = time.time() - t0
    return t_write
    # end write_covariance_factorized

def detcov_test(path,cov):

    # if nrow is not too big, compute and write det(cov) to use for regression testing

    file_base      = os.path.basename(path)
    nrow           = cov.shape[0]
    if nrow < MAXROW_DETCOVDENSE_TEST:
        (sgn, logcovdet)  = np.linalg.slogdet(cov)
        logging.info(f"    {file_base}: size={nrow}  " \
                     f"log|det(cov)| = {logcovdet:.1f}")
    else:
        logging.info(f"   skip det(cov) test for large cov");  # Nov 2024

    return

def detcov_factorized_test(path, diag_D, U):

    # Oct 2026: factorized analog of detcov_test, for cov = diag(D) + U U^T.
    # Prints the same line as detcov_test so that the regression-test grep
    #     grep det logFile | grep log
    # still finds log|det(cov)|. Uses the matrix determinant lemma,
    #     det(D + U U^T) = det(D) * det(I_K + U^T D^-1 U),
    # so only a KxK matrix is factored (no NxN matrix is ever built).
    # Same MAXROW_DETCOVFAC_TEST cut as detcov_test so the stdout is the same
    # as it was for the dense covariance.

    file_base = os.path.basename(path)
    nrow      = len(diag_D)
    if nrow < MAXROW_DETCOVFAC_TEST:
        D = np.asarray(diag_D, dtype=np.float64)
        U = np.asarray(U,      dtype=np.float64)
        K = U.shape[1]

        if np.all(D > 0.0):
            logdet_D = np.sum(np.log(D))
            if K > 0:
                M = np.eye(K) + U.T @ (U / D[:,None])  # I_K + U^T D^-1 U
                (sgn, logdet_M) = np.linalg.slogdet(M)
            else:
                logdet_M = 0.0
            logcovdet = logdet_D + logdet_M
        else:
            # lemma needs invertible D; fall back to dense (small N only)
            (sgn, logcovdet) = np.linalg.slogdet(np.diag(D) + U @ U.T)

        logging.info(f"    {file_base}: size={nrow}  " \
                     f"log|det(cov)| = {logcovdet:.1f}")
    else:
        logging.info(f"   skip det(cov) test for large cov")

    return
    # end detcov_factorized_test


def get_label_cov_flatten(nwr, nrow, row_info_dict):

    # return diagnostic label
    # this method doesnot impact scientific output\

    label = "NO LABEL"
    is_new_row = False
    colnum = int(nwr/nrow) # ex : nwr = 56, nrow = 5, 11 = column
    rownum = nwr % nrow

    cid_row       = row_info_dict['CID_LIST'][rownum]
    cid_col       = row_info_dict['CID_LIST'][colnum]
    idsurvey_row  = row_info_dict['IDSURVEY_LIST'][rownum]
    idsurvey_col  = row_info_dict['IDSURVEY_LIST'][colnum]
    zhd_row       = row_info_dict['zHD_LIST'][rownum]
    zhd_col       = row_info_dict['zHD_LIST'][colnum]

    label = f"# CID,IDSURVEY,zHD,index = " \
            f"[ {cid_row:>8}, {idsurvey_row:3d}, {zhd_row:.5f}, {rownum} ] x " \
            f"[ {cid_col:>8}, {idsurvey_col:3d}, {zhd_row:.5f}, {colnum} ]"

    if rownum == colnum :
        label += '  diag'
    return label

def write_summary_output(args, config, covsys_list, base, factorized_list=None):

    # write information to INFO.YAML that is intended to be
    # picked up by cosmology fitting progam. Info includes
    # each covsys label & file, name of hubble diagram file.
    # and ISDATA_REAL flag.
    # Mar 2023: include VERSION_PHOTOMETRY and COSPAR_BIASCOR
    # Feb 17 2025: write BBC_DIR
    # May 13 2025; fix refactor bug and restore ISDATA_REAL
    # Sep 2026: add optional 4th COVOPTS field, the covfactorized filename
    # (None if --write_factorized wasn't used, or if this COVOPT's
    # contribution couldn't be represented as rank-1 and was skipped), so
    # submit_prog_cosmofit.py can discover it the same way it already
    # discovers covtot_inv_file.

    out        = Path(config["OUTDIR"])
    BBC_DIR    = str(Path(config['data_dir']))

    info  = {} # init dictionary to dump to info file

    info['HD']           = HD_FILENAME
    info[KEYNAME_ISDATA] = config[KEYNAME_ISDATA]  # May 13 2025

    covsys_info = {}
    for i, (label, covsys) in enumerate(covsys_list):
        covsys_file     = None
        covtot_inv_file = None
        covfactorized_file = None
        if config['write_covsys']:
            covsys_file = get_cov_filename(i, PREFIX_COVSYS, args.write_format_cov)

        if config['write_covtot_inv']:
            covtot_inv_file = get_cov_filename(i, PREFIX_COVTOT_INV, args.write_format_cov)

        if config.get('write_factorized', False) and factorized_list is not None:
            _, _, _, incomplete = factorized_list[i]
            if not incomplete:
                # always npz; see matching comment in write_standard_output()
                covfactorized_file = get_cov_filename(i, PREFIX_COVFACTORIZED, WRITE_FORMAT_COV_NPZ)

        covsys_info[i] = f"{label:<20} {covsys_file}   {covtot_inv_file}   {covfactorized_file}"
        if i==0:
            SIZE_HD = covsys.shape[0]

    # - - - - - - -
    info['SIZE_HD'] = SIZE_HD
    info["COVOPTS"] = covsys_info

    SNANA_VERSION = get_snana_version()
    info['SNANA_VERSION'] = SNANA_VERSION

    # transfer VERSION_PHOTOMERTRY keys to info dict.
    version_phot_dict = get_version_photomety(BBC_DIR,config)
    for key, val  in version_phot_dict.items():
        info[key] = val

    # - - - - - - -
    info2 = {}
    BBC_INFO_FILE   = f"{os.path.dirname(BBC_DIR)}/SUBMIT.INFO"
    info2['BBC_DIR']        = BBC_DIR  # Feb 17 2025
    info2['BBC_INFO_FILE']  = BBC_INFO_FILE
    info2[KEYNAME_SYS_SCALE_FILE] = config.setdefault(KEYNAME_SYS_SCALE_FILE,None)

    # - - - - -
    logging.info("# - - - - - - - - - - - - - - - - - - - - - - - - - -")
    logging.info(f"Write {INFO_YML_FILENAME}")
    with open(out / INFO_YML_FILENAME, "w") as f:
        f.write(f"# Dictionary arguments for COVOPTS:\n")
        f.write(f"# index:  <sysLabel>  <name of covsys file>   <name of cov_factorized file>" \
                f"<name of covtot_inv file>\n")
        f.write(f"#  (file name = None -> not written)\n")

        f.write(f"#\n")
        yaml.safe_dump(info, f )

        f.write(f"\n")
        yaml.safe_dump(info2, f )

    # - - - - - - - - - - - - -
    # append more info manually to avoid alphabetical order and to append comments
    cospar_biascor = config['cospar_biascor']
    with open(out / INFO_YML_FILENAME, "at") as f:

        f.write(f"\n")
        method, comment = get_string_bin_method(args, config)
        f.write(f"HD_BIN_METHOD: {method}   # {comment}\n")

        info_cospar = { 'COSPAR_BIASCOR': cospar_biascor }
        yaml.safe_dump(info_cospar, f )


    return
    # end write_summary_output

def get_string_bin_method(args, config):
    # Created Sep 16 2025 by R.kessler
    # Return binning method string : BINNED, REBIN , or UNBIN;
    # also return comment string
    # Initial use is to add information in INFO.YML

    is_unbinned = args.unbinned
    is_rebin    = args.rebin
    is_binned   = args.binned

    nbin_z  = config['nbin_z']
    nbin_c  = config['nbin_c']
    nbin_x1 = config['nbin_x1']
    HD_size = config['HD_size']

    if is_unbinned :
        method = 'UNBIN'
        comment = f'no binning'
    elif is_rebin:
        method = f'REBIN'
        comment = f'{nbin_z}(z) x {nbin_c}(c) x {nbin_x1}(x1) '
    else:
        # default binned
        method = f'BINNED'
        comment = f'{nbin_z} redshift bins'

    return method, comment
    # end get_string_bin_method


def get_version_photomety(BBC_DIR, config):

    # read top of FITOPT000_MUOPT000.FITRES.gz and extract
    # all of the commented VERSION_PHOTOMETRY keys;
    # return dictionary.

    version_phot_dict = {}

    # define a few hard-wired goodies:
    base_label       = 'FITOPT000_MUOPT000'
    key_version_phot = 'VERSION_PHOTOMETRY'
    base_header_dict = config['hd_header_list'][base_label]
    
    for key, item in base_header_dict.items():
        if key_version_phot in key:
            version_phot_dict[key] = item

    return version_phot_dict

    # xxxxxx mark delete below Nov 28 2026 xxxxx
    #
    #base_fitopt_file = 'FITOPT000_MUOPT000.FITRES.gz'
    #FF               = f"{BBC_DIR}/{base_fitopt_file}"
    #with gzip.open(FF,"r") as f:
    #    line_list = f.readlines()
    #for line in line_list:
    #    line  = line.decode('utf-8')
    #    wdlist = line.split()
    #    if key_version_phot in line:
    #        if len(wdlist) < 3:
    #            sys.exit(f"\n ERROR: missing argument for '{line.rstrip()}' \n" \
    #                     f"\t in BBC output file \n\t {FF}") 
    #        key = wdlist[1].replace(':','')
    #        val = wdlist[2]
    #        version_phot_dict[key] = val
    #
    #    if 'SNANA_VERSION' in line: break
    #return version_phot_dict
    #
    # xxxxxxx end mark xxxxxxxx

def get_cospar_sim(hd_header_info):

    # for input 'hd_header_info' (from BBC M0 or FITRES file)
    #  + determine snana_folder 'sim_version',
    #  + run snana.exe GETINFO folder to extract name of README file
    #  + parse README to get cosmo params
    #
    # Beware that this method of fetching cospar_biascor requries
    # original biasCor sim folder to still exist on disk; if this folder
    # is purged (e.g., to deal with quota crisis) then cospar will not
    # be found using this method.
    #

    # figure out first sim version from biasCor sims;
    # assumes same cospar in all biasCor sims.
    sim_version = None
    for key, item in hd_header_info.items() :
        if 'VERSION' in key and 'BIASCOR' in key :  # fetch biasCor sim version
            LEGACY = isinstance(item,list)
            if LEGACY:
                sim_version    = item[0]   # legacy 
            else:
                sim_version    = item.split(',')[0]  # refactored head for gz or npz

    if sim_version is None:
        logging.info(f" Cannot find sim_version for biasCor in BBC-HD header info")
        return {}

    # - - - - -
    cospar_sim = {}  # init output dictionary
    msgerr     = '\n'

    cmd = f"snana.exe GETINFO {sim_version}"

    ret = subprocess.run( [cmd], shell=True,
                          capture_output=True, text=True )
    ret_stdout = ret.stdout.split()

    key_readme = "README_FILE:"
    if 'FATAL' in ret_stdout:
        msgerr  = f"Cannot find biasCor sim-data folder {sim_version}\n"
        msgerr += f"\t May need to regenerate biasCor {sim_version}  \n"
        msgerr += f"\t Only need to recreate README, so try --faster with submit_batch_jobs.sh\n"
        logging.warning(msgerr)
        return cospar_sim


    if key_readme not in ret_stdout:
        msgerr += f"  Cannot find {key_readme} key from command\n"
        msgerr += f"     {cmd}\n"
        assert False, msgerr

    k           = ret_stdout.index(key_readme)
    readme_file = ret_stdout[k+1]

    readme_contents = read_yaml(readme_file)
    docana          = readme_contents[KEY_DOCANA] # DOCUMENTATION block

    if KEY_SIM_INPUT in docana :
        sim_inputs      = docana[KEY_SIM_INPUT]
        if sim_inputs is None: sim_inputs = [] # sim-readme bug protection (May 2023)
    else :
        sim_inputs = []  # allow for for older SNANA versions
        logging.warning(f"did not find {KEY_SIM_INPUT} in biasCor sim README")

    for cospar in KEYLIST_COSPAR_SIM:
        if cospar in sim_inputs :
            cospar_sim[cospar] = sim_inputs[cospar]

    return cospar_sim

    # end get_cospar_sim


def write_correlation(path, label, base_cov, diag, base):
    logging.debug(f"\tWrite out cov for COVOPT {label}")

    zs = base[VARNAME_zHD].round(decimals=5)
    cov = diag + base_cov

    diag = np.sqrt(np.diag(cov))
    corr = cov / (diag[:, None] @ diag[None, :])

    np.fill_diagonal(corr, 1.0)
    np.savetxt(path, corr, fmt="%5.2f")
    np.savetxt(str(path).replace("corr", "cov"), cov, fmt="%9.6f")
    covdf = pd.DataFrame(cov, columns=zs, index=zs)
    base_covdf = pd.DataFrame(base_cov, columns=zs, index=zs)
    corr = pd.DataFrame((corr * 100).astype(int), columns=zs, index=zs)
    precision = pd.DataFrame(np.arcsinh(np.linalg.inv(cov)), columns=zs, index=zs)

    if corr.shape[0] < 1 :
        logging.debug("\tCreating precision and correlation matrix plots. Sit tight.")
        fig, axes = plt.subplots(figsize=(16, 14), ncols=2, nrows=2)
        axes = axes.flatten()
        annot = corr.shape[0] < 30

        args = {"shrink": 0.9}
        cm = np.nanmax(np.abs(cov))
        pm = np.nanmax(np.abs(precision.to_numpy()))
        bcm = np.nanmax(np.abs(base_covdf.to_numpy()))
        sb.heatmap(covdf.replace([np.inf, -np.inf], np.nan), annot=False, ax=axes[0], vmin=-cm, vmax=cm, cmap="PuOr", square=True, cbar_kws=args)
        sb.heatmap(precision, annot=False, ax=axes[1], cmap="PuOr", square=True, vmin=-pm, vmax=pm, cbar_kws=args)
        sb.heatmap(corr, annot=annot, fmt="d", ax=axes[2], cmap="RdBu", vmin=-100, vmax=100, square=True, cbar_kws=args)
        sb.heatmap(base_covdf.replace([np.inf, -np.inf], np.nan), annot=False, ax=axes[3], cmap="PuOr", vmin=-bcm, vmax=bcm, square=True, cbar_kws=args)
        axes[0].set_title("Covariance matrix")
        axes[1].set_title(f"Arcsinh(precision) ")
        axes[2].set_title("Correlation matrix (percent)")
        axes[3].set_title("Covariance matrix without diagonal contributions")
        plt.tight_layout()
        fig.savefig(path.with_suffix(".png"), bbox_inches="tight", dpi=300)
    else:
        logging.info("\tMatrix is large, skipping plotting")


def write_debug_output(config, covariances, base, summary):
    # Plot correlation matrix
    out = Path(config["OUTDIR"])

    # The slopes can be used to figure out what systematics have largest impact on cosmology
    logging.info("Write out summary.csv information")
    with open(out / "summary.csv", "w") as f:
        with pd.option_context("display.max_rows", 100000, "display.max_columns", 100, "display.width", 1000):
            f.write(summary.__repr__())

    logging.info("Showing correlation matrices:")
    diag = np.diag(base[VARNAME_MUERR] ** 2)
    for i, (label, cov) in enumerate(covariances):
        write_correlation(out / f"corr_{i}_{label}.txt", label, cov, diag, base)


def get_lcfit_info(submit_info):
    path = Path(submit_info["INPDIR_LIST"][0]) / "SUBMIT.INFO"
    logging.info(f"Loading LCFIT SUBMIT.INFO from {path}")
    return read_yaml(path)


def remove_nans(data):
    base_name = get_name_from_fitopt_muopt(f_REF, m_REF)
    base      = data[base_name]
    try:
        base = base.drop('FIELD', axis=1)
    except:
        #FIELD not in df
        pass
    mask = ~(base.isnull().any(axis=1))
    for name, df in data.items():
        data[name] = df.loc[mask, :]
    return data, base.loc[mask, :]


def create_covariance(config, args):
    # Define all our pathing to be super obvious about where it all is

    version         = config["VERSION"]
    input_dir       = Path(config["INPUT_DIR"])
    data_dir        = config['data_dir']

    use_cosmomc     = config['use_cosmomc']
    extra_covs      = config.get("EXTRA_COVS",[])

    # Read in all the needed data
    submit_info   = read_yaml(input_dir / "SUBMIT.INFO")

    # - - - - - - - -
    # read optional sys scales for FITOPTs (from LCFIT)
    fitopt_scales = get_sys_scales('FITOPT', submit_info, config)

    # - - - - - -
    # Also need to get the MUOPT labels from the original LCFIT directory
    muopt_labels = {int(x.replace("MUOPT", "")): l for x, l, _ in  \
                    submit_info.get("MUOPT_OUT_LIST", [])}


    # Feb 15 2021 RK - check option to selet only one of the muopt
    if args.muopt >= 0 :
        tmp_label    = muopt_labels[args.muopt]
        muopt_labels = { args.muopt : "DEFAULT" }

    # - - - - - -

    muopt_scales = get_sys_scales('MUOPT', submit_info, config)

    # - - - - -
    debug_dump = False
    if debug_dump:
        print(f"\n 0 xxx fitopt_scales = \n{fitopt_scales} \n\n xxx muopt_scales = \n{muopt_scales}\n")
        print(f" xxx extra_covs = {extra_covs}")

    #tack on extra covs as muopts (refactored Nov 2025 by R.Kessler)
    extracovdict = {}
    for extra in extra_covs:
        label     = extra.split()[0]
        scale     = float(extra.split()[1])
        sys_file  = extra.split()[2]
        n_label_last = len(muopt_labels)
        n_scale_last = len(muopt_scales)
        muopt_labels[n_label_last+1] = label
        muopt_scales[n_scale_last+0] = ( label, scale )
        extracovdict[label]          = ( n_scale_last, sys_file )

    if debug_dump:
        sys.exit(f"\n 1 xxx muopt_scales = \n{muopt_scales}\n")

    tracemalloc_snapshot(args, 'Stage 10')

    # Load in all the hubble diagrams
    logging.info(f"Read Hubble diagrams for version = {version}")
    data = get_hubble_diagrams(data_dir, args, config)

    tracemalloc_snapshot(args, 'Stage 20: after reading HDs')

    # Filter data to remove rows with infinite error
    data, base = remove_nans(data)

    # Now that we have the data, figure out how much each
    # FITOPT/MUOPT pair contributes to cov
    contributions_cov, contributions_mudif, contributions_source, summary = \
            get_contributions(data, fitopt_scales,
                              muopt_labels,
                              muopt_scales,
                              extracovdict)

    tracemalloc_snapshot(args, 'Stage 30: after contributions_cov')

    # find contributions which match to construct covs for each COVOPT
    logging.info("")
    logging.info(f"# ============ Compute covariance for COVOPTS ===========")

    # Add covopt to compute everything
    if args.nosys:
        covopts_default = ["[=DEFAULT] [,=DEFAULT]"] # Dec 2022
    else:
        covopts_default = ["[ALL] [,]"]

    covopts = covopts_default + config.get("COVOPTS",[])

    write_factorized = config.get('write_factorized', False)

    args.tstart_cov = time.time()
    covsys_list = []
    factorized_list = [] if write_factorized else None
    for c in covopts:
        if FLAG_WAIT: input("Press Enter to continue...")
        result = get_covsys_from_covopt(c,
                                        contributions_cov,
                                        contributions_mudif,
                                        contributions_source,
                                        base,
                                        config.get("CALIBRATORS"),
                                        return_vectors=write_factorized )
        if write_factorized:
            label, covsys, covopt_scale, U, vec_labels, incomplete = result
            factorized_list.append( (label, U, vec_labels, incomplete) )
        else:
            label, covsys, covopt_scale = result
        covsys_list.append( (label, covsys) )
        tracemalloc_snapshot(args, f'Stage 40: after get_covsys for {label}')
    args.tend_cov = time.time()

    # P. Armstrong 05 Aug 2022
    # Create hubble_diagram.txt for every systematic, not just nominal
    if args.systematic_HD:
        label_list = list(data.keys())
    # Only create hubble_diagram.txt for the nominal
    else:
        label_list = [get_name_from_fitopt_muopt(f_REF, m_REF)]

    logging.info("")
    logging.info("# ================  OUTPUT ================= ")

    # write standard output for cov(s) and hubble diagram (9.22.2021)

    write_standard_output(config, args, covsys_list, base,
                          data, label_list, factorized_list=factorized_list)

    # write specialized output for cosmoMC sampler
    if use_cosmomc :
        write_cosmomc_output(config, args, covsys_list, base)

    write_summary_output(args, config, covsys_list, base, factorized_list=factorized_list)

    args.tend_all = time.time()

    # write YAML output to communicate with submit_batch_jobs
    if args.yaml_file is not None:
        n_covmat = len(covsys_list)
        label0, covsys0  = covsys_list[0]
        covsize  = covsys0.shape[0]  # Nov 2024
        write_yaml(args, n_covmat, covsize)

    return
    # end create_covariance

def prep_config(config,args):

    # Dec 7 2022: fix bug setting override args at start of method instead
    #   of at the end.

    # - - - - -

    logging.info(f"BINNED / REBIN / UNBIN = {args.binned} / {args.rebin} / {args.unbinned} ")

    # Apr 28 2024: check which COV(s) to write
    key_write_list  = [ 'write_covsys', 'write_covtot_inv', 'write_covtot', 'write_factorized' ]
    for key in key_write_list :   config[key]     = False

    if args.write_mask_cov & WRITE_MASK_COVSYS:
        config['write_covsys'] = True
    if args.write_mask_cov & WRITE_MASK_COVTOT_INV:
        config['write_covtot_inv'] = True
    if args.write_mask_cov & WRITE_MASK_COVTOT:
        config['write_covtot'] = True
    if args.write_mask_cov & WRITE_MASK_FACTORIZED:
        config['write_factorized'] = True

    # xxxx mark delete 9.28 2026 
    # Sep 2026: optional additive factorized (D + U U^T) output
    #config['write_factorized'] = args.write_factorized
    # xxxxxxx end mark

    logging.info(f"WRITE_COVSYS:       {config['write_covsys']}")
    logging.info(f"WRITE_COVTOT_INV:   {config['write_covtot_inv']}")
    logging.info(f"WRITE_COVTOT:       {config['write_covtot']}")
    logging.info(f"WRITE_FACTORIZED:   {config['write_factorized']}")
    logging.info(f"FLAG_REDUCE_MEMORY: {FLAG_REDUCE_MEMORY} ")
    logging.info(f"Check pos-def on covtot_inv for HD size <= {args.mxsize_test_posdef}")

    # - - - - -
    # check override args (RK, Feb 15 2021)
    if args.input_dir is not None :
        config["INPUT_DIR"] = args.input_dir
        logging.info(f"OPTION: override INPUT_DIR with {args.input_dir}")

    if args.outdir is not None :
        config["OUTDIR"] = args.outdir
        logging.info(f"OPTION: override OUTDIR with {args.outdir}")

    if args.sys_scale_file is not None :
        config[KEYNAME_SYS_SCALE_FILE] = args.sys_scale_file
        logging.info(f"OPTION: override {KEYNAME_SYS_SCALE_FILE} with " \
                     f"{args.sys_scale_file}")

    if args.version is not None:
        config["VERSION"] = args.version
        logging.info(f"OPTION: override VERSION with {args.version}")

    if args.muopt >= 0 :
        global m_REF ; m_REF = args.muopt  # RK, Feb 2021
        logging.info(f"OPTION: use only MUOPT{m_REF:03d}")

    # xxx ??? xxx
    #if 'RESTORE_DES5YR' in config:
    #    args.restore_des5yr = config['RESTORE_DES5YR']

    # - - -  - -

    key_legacy_list = [ 'COSMOMC_TEMPLATES',      'DATASET_FILE',
                        'SYSFILE' ]
    key_update_list = [ 'COSMOMC_TEMPLATES_PATH', 'COSMOMC_DATASET_FILE',
                        'SYS_SCALE_FILE' ]

    for key_legacy,key_update in zip(key_legacy_list,key_update_list):
        if key_legacy in config:
            msg = f"Replace legacy key '{key_legacy}' with {key_update}"
            logging.info(msg)
            config[key_update] = config[key_legacy]

    path_list = [ 'INPUT_DIR', 'OUTDIR', 'SYS_SCALE_FILE',
                  'COSMOMC_TEMPLATES_PATH' ]
    for path in path_list:
        if path in config:
            config[path] = os.path.expandvars(config[path]) ;

    # check special/legacy features for cosmoMC/JLA
    config['use_cosmomc'] = False

    # WARNING: later add option to read from input file
    config['nbin_z']   = None
    config['nbin_x1']  = args.nbin_x1
    config['nbin_c']   = args.nbin_c
    config['nbin_z']   = args.nbin_z
    config['HD_size']  = None

    config['data_dir'] = Path(config["INPUT_DIR"]) / config["VERSION"]  # Feb 2025

    return

    # end prep_config

def loginfo_cpu_summary(args):

    cpu_minutes = (args.tstart_cov - args.tstart_all)/60.0
    logging.info(f"CPUTIME_INITIALIZE   = {cpu_minutes:.3f} minutes")

    cpu_minutes = (args.tend_cov - args.tstart_cov)/60.0
    logging.info(f"CPUTIME_COV_COMPUTE  = {cpu_minutes:.3f} minutes")

    if args.write_mask_cov & WRITE_MASK_COVTOT_INV :
        cpu_minutes = args.t_invert_sum / 60.0
        logging.info(f"CPUTIME_COV_INVERT   = {cpu_minutes:.3f} minutes")

    cpu_minutes = args.t_write_sum / 60.0
    logging.info(f"CPUTIME_WRITE_HD+COV = {cpu_minutes:.3f} minutes")

    cpu_minutes = (args.tend_all - args.tstart_all)/60.0
    logging.info(f"CPUTIME_PROCESS_ALL  = {cpu_minutes:.3f} minutes")

    # end loginfo_cpu_summary

def write_yaml(args, n_cov, covsize):

    cpu_minutes  = (args.tend_all - args.tstart_all)/60.0

    with open(args.yaml_file,"wt") as y:
        y.write(f"N_COVMAT:       {n_cov}\n")
        y.write(f"SIZE_COVMAT:    {covsize}    # {covsize} x {covsize}\n")
        y.write(f"ABORT_IF_ZERO:  {n_cov}    # same as N_COVMAT\n")
        y.write(f"CPU_MINUTES:    {cpu_minutes:.3f} \n")

    return
    # end write_yaml

def tracemalloc_snapshot(args,comment):

    # utility to take malloc and memory snapshots, and print results.

    if args.tracemalloc == 0 : return

    if comment is None:
        current_pid = os.getpid()
        logging.info(f"TRACEMALLOC: Current Process ID is {current_pid}")
        logging.info(f"TRACEMALLOC: init")
        tracemalloc.start()
        return

    # - - - - -
    logging.info("")
    logging.info(f"TRACEMALLOC at {comment}")
    snapshot  = tracemalloc.take_snapshot()
    top_stats = snapshot.statistics('lineno')

    mem_fac  = 1024 * 1024
    unit_mem = "MB"

    memtot = 0.0
    for i, stat in enumerate(top_stats):
        mem = stat.size / mem_fac
        memtot += mem

    logging.info(f"TRACEMALLOC: total memory is {memtot:.2f} {unit_mem} ")

    # get psutil memory
    process     = psutil.Process(os.getpid())
    memory_info = process.memory_info()
    mem_rss     = memory_info.rss / mem_fac
    mem_vms     = memory_info.vms / mem_fac

    logging.info(f"psutil RSS/VMS memory: {mem_rss:.2f} / {mem_vms:.2f} {unit_mem}")

    if args.tracemalloc > 1 :
        logging.info(f"TRACEMALLOC: sleep for {args.tracemalloc} seconds before continuing ... ")
        time.sleep(args.tracemalloc)
        logging.info(f"TRACEMALLOC: continuie after sleep.")
        logging.info("")


    return  # end tracemalloc_snapshot

# ===================================================
if __name__ == "__main__":


    setup_logging()
    logging.info(f"# ========== BEGIN create_covariance {tnow} ===============")

    command = " ".join(sys.argv)
    logging.info(f"# Command: {command}")
    sys.stdout.flush()

    args            = get_args()
    args.tstart_all = time.time()
    config          = read_yaml(args.input_file)
    prep_config(config,args)  # expand vars, set defaults, etc ...

    tracemalloc_snapshot(args, None)

    create_covariance(config, args)
    loginfo_cpu_summary(args)


    logging.info('Done.')

    # end main
