#!/usr/bin/env python
#
# Created Dec 2025 by R.Kessler
# Created HOSTLIB from diffksy catalog
#
# https://opencosmo.readthedocs.io/en/stable/main_api.html
#
# Ref code for Roman-DESC hostlib:
#   $ELASTICC_ROOT/roman+desc/inputs_hostlib/make_hostlib_from_GCRCat.py
#
#     HISTORY
# Jun 01 2026 RK - add SNANA and OpenCosmo code versions in provence section of DOC.
# Jul 06 2026 RK - fix bug computing magerr (replace 0.2 with 0.4 in 10**(...)
# Jul 08 2026 RK
#  + if .gz is in HOSTLIB name, write gzipped file
#  + for MAG_5SIG input key, add optional 3rd colum for stddev(m5sig)
#
# Jul 14: parse_m5sig -> parse_config which calls parse_config_m5sig and parse_config_mag_snr
#         (minor refac before implementing new MAG_SNR method for computing errors)
#
# Jul 15 2026 RK - refactor inject_mag_columns -> inject_override_columns:
#      + generalize OVERRIDE to any variable (not just mags)
#      + use explicit OVERRIDE_COLUMN list instead of  m5sig magerr list for variables names.
#      + organize config inits in parse_config_driver()
#      + if adding magerrs, auto-append obs_err_min, obs_err_min2, obs_err_min3
#
# Aug 15 2026 RK - add CONE_REGIONS key, but only 1 cone allowed until there
#                  is a cone-merge utility
#
# Sep 11 2026 R.Kessler and J.Medoff: begin add new MAGERR_MODELPAR
# Oct 06 2026: RK and JM: write FIELD column if CONE_REGIONS is used
# Nov 05 2026: R.Chen:
#   add Gaussian flux noise to mags for any magerr option (MAGERR_SNR5, MAGERR_SNR,
#   MAGERR_PDF); default ADD_NOISE_TO_MAGS = True; magerr is evaluated at the noised mag.
#   Optional NOISE_SEED (default from CONE_REGIONS name) and APPEND_TRUE_MAGS.
#
# Nov 12 2026 R.Kesler
#   In apply_cuts(), call set_cutvar_list(CUTWIN) to parse cut windows and force
#   redshift cut to be first on the list.
#   If redshift cut is applied, use memory-efficient cat_out.with_redshift_range()
#   while other cuts use .filter mask.
#
# Dec 01 2026 J.Tweddle
#   replace_col_logmass: replace the placeholder (logsm_obs - 0.2 + 0.2z) with the
#   surviving stellar mass computed from each galaxy's Diffstar+Diffmah SFH and
#   dsps surviving_mstar (Kroupa). logsfr_obs is now computed BEFORE logsm_obs is
#   replaced, since diffsky logssfr_obs is SFR per mass FORMED.
#
# ===================================================================

import os, argparse, logging, shutil, datetime, time, glob, random
import re, yaml, sys, gzip, math, subprocess, zlib
import pandas as pd

#import opencosmo as oc
import numpy as np
from pathlib import Path

from astropy.cosmology import LambdaCDM

from astropy.table import Table, vstack

from magerr_sampler import MagErrSampler

# =======

KEY_CAT_DIR              = "CAT_DIR"
KEY_HOSTLIB_VARNAMES_MAP = "HOSTLIB_VARNAMES_MAP"
KEY_HOSTLIB_FILE         = "HOSTLIB_FILE"
KEY_CUTWIN               = "CUTWIN"
KEY_CONE                 = "CONE_REGIONS"
KEY_MAGERR_SNR5          = "MAGERR_SNR5"    # compute magerr using mag at SNR=5
KEY_MAGERR_SNR           = "MAGERR_SNR"     # compute magerr using 2 mags at 2 SNR values
KEY_MAGERR_PDF           = "MAGERR_PDF"     # draw magerr from double Gauss PDF (J.Medoff)
KEY_MAGERR_DUMMY         = "MAGERR_DUMMY"   # test writing to header
KEY_ADD_NOISE_TO_MAGS    = "ADD_NOISE_TO_MAGS"  # add Gaussian flux noise to mags (default True)
KEY_NOISE_SEED           = "NOISE_SEED"         # random seed for noise (default from cone name)
KEY_APPEND_TRUE_MAGS     = "APPEND_TRUE_MAGS"   # also write true (noise-free) mags (default False)
KEY_HOSTLIB_GALID        = "GALID"
KEY_OVERRIDE_FILE        = "OVERRIDE_FILE"
KEY_OVERRIDE_COL         = "OVERRIDE_COLUMNS"


REF_DICT = {
    'REF1': [ 'Heitmann+ 2021 (N-body sim)',
              'https://ui.adsabs.harvard.edu/abs/2021ApJS..252...19H' ]
}

NULL_VAL = -999

# mag noise (ADD_NOISE_TO_MAGS)
MAG_NODETECT    = 99.0      # mag for noised flux <= 0; SNANA host code treats MAG >= 98 as undefined
MAGERR_NODETECT =  9.0      # magerr for noised flux <= 0; MAGERR_UNDEFINED in sntools.h
NOISE_SEED_BASE = 1000000   # default seed = NOISE_SEED_BASE + crc32(cone name) % 1000000
SUFFIX_TRUE     = '_true'   # suffix for true-mag columns (APPEND_TRUE_MAGS)

# hard-wire sersic indices for each galaxy component
SERSIC_INDEX_DICT = {  'n_disk_Sersic': 1.0,    'n_bulge_Sersic': 4.0 }

VARNAME_REDSHIFT = 'redshift_true'
VARNAME_VPEC     = "VPEC"
VARLIST_FOR_VPEC = [ 'vx', 'vy', 'vz', 'ra', 'dec' ] # needed to compute VPEC
VARNAME_RA       = 'ra'
VARNAME_DEC      = 'dec'
VARNAME_FIELD    = 'FIELD'

VARNAME_LOGSFR   = 'logsfr_obs'
VARNAME_LOGSSFR  = 'logssfr_obs'
VARNAME_LOGMASS  = 'logsm_obs'
VARNAME_LOGMASS_INTEGRATED  = 'logsm_obs'  # includes all m_stellar, even old SN that are gone

# SFH integration for surviving mass (replace_col_logmass)
SFH_NTGRID = 1000     # time-grid points from SFH_TMIN to t(z=0)
SFH_TMIN   = 0.01     # Gyr; first time-grid point
SFH_BATCH  = 20000    # galaxies per SFH call (fixed size -> one JAX compile)

DIFFSKY_ANGLE_UNIT   = 'RADIANS'  # if rad, then internally convert to degrees
DIFFSKY_ANGLE_PREFIX = "psi"

# columns computed at the pandas level (after HDF5→pandas conversion); excluded from HDF5 select
ADDCOL_PD_ERRMIN = [ 'obs_err_min', 'obs_err_min2', 'obs_err_min3' ]
ADDCOL_PD_NAMES  = [ VARNAME_LOGSFR, VARNAME_FIELD ] + ADDCOL_PD_ERRMIN

ABORT_EXCEPTION_LIST = [ 'serial', 'err', 'n_', 'D_A', 'Sersic', 'm5' ] + ADDCOL_PD_NAMES

VARTYPE_DIFFSKY = "DIFFSKY"
VARTYPE_HOSTLIB = "HOSTLIB"


# ============================
def setup_logging():
    #logging.basicConfig(level=logging.DEBUG,
    logging.basicConfig(level=logging.INFO,
        format="[%(levelname)8s |%(lineno)4d]  %(message)s")
    # end setup_logging

def get_args():
    parser = argparse.ArgumentParser()

    msg = "HELP menu for config options"
    parser.add_argument("-H", "--HELP", help=msg, action="store_true")

    msg = "name of the yml config file to run"
    parser.add_argument("config_file", help=msg, nargs="?", default=None)

    msg = "print data columns containing substring (or all to list all columns), then quit"
    parser.add_argument("-p", "--print_column_substring", help=msg, type=str, default=None)

    msg = "lc-core wildcard (e.g., 14) to select subset of lc-core*{wildcard}* files"
    parser.add_argument("-w", "--wildcard_lc", help=msg, type=str, default=None)

    msg = "Select one of the defined cone regions"
    parser.add_argument("--select_cone", help=msg, type=str, default=None)

    msg = "disable magerr scatter; use only mean magerr per mag bin"
    parser.add_argument("--disable_magerr_scatter", help=msg, action="store_true")
    
    # parse it
    args = parser.parse_args()

    if args.HELP : 
        print_help_menu()

    if args.config_file is None:
        sys.exit(f"\n ERROR: missing config_file input")

    # define a postive-logical for internal use (hopefully less confusion)
    args.do_magerr_scatter = (not args.disable_magerr_scatter)
    
    return args
    # end get_args

def print_help_menu():

    help_menu = f"""

CAT_DIR: [catalog_dir]

# Define 1 more HOSTLIBs with different area_frac so that smaller HOSTLIBs can 
# be used in the sim for testing with much shorter read/init time. 
# The largest HOSTLIB (with area_frac=1) defines the nominal sample, and the
# smaller HOSTLIBs are based on smaller areas to that the galaxy density
# is consisent regardless of the HOSTLIB size.
# "Area_frac < 1" is used to compute ra and dec range centered on full area.

HOSTLIB_FILE:  # output_hostlib    area_frac
- TEST_DIFFSKY_LSST_LARGE.HOSTLIB.gz   1.0   # .gz extension results in gzipped output
- TEST_DIFFSKY_LSST_MEDIUM.HOSTLIB     0.1   # this smaller hostlib uses 10% of area
- TEST_DIFFSKY_LSST_SMALL.HOSTLIB      0.01  # another even smaller hostlib uses 1% of area


HOSTLIB_VARNAMES_MAP:
#   diffsky       HOSTLIB        HOSTLIB
#   varname       varname        format
#  - - - - - - - - - - - - - - - - - - - - - - -
-  core_tag        GALID           15d
-  redshift_true   ZTRUE_CMB       6.4f
-  ra              RA_GAL          11.6f
-  dec             DEC_GAL         11.6f
-  beta_disk_Sersic   a0_Sersic       5.2f
-  alpha_disk_Sersic  b0_Sersic       5.2f
-  n_disk_Sersic      n0_Sersic       3.1f
#
-  lsst_u          u_obs           6.3f
-  lsst_g          g_obs           6.3f
-  lsst_r          r_obs           6.3f
-  lsst_i          i_obs           6.3f
-  lsst_z          z_obs           6.3f
-  lsst_y          y_obs           6.3f
#
-  lsst_u_err      u_obs_err         6.3f   # internally computed if MAGERR option is provided
-  lsst_g_err      g_obs_err         6.3f
-  lsst_r_err      r_obs_err         6.3f
-  lsst_i_err      i_obs_err         6.3f
-  lsst_z_err      z_obs_err         6.3f
-  lsst_y_err      y_obs_err         6.3f


{KEY_MAGERR_SNR5}:
- lsst_u  25  0.3   # 5 sigma depth and .3 mag dispersion to compute [band]_err columns
- lsst_g  27  0.2   
- lsst_r  27  0.2
- lsst_i  27  0.2
- lsst_z  26  0.25
- lsst_y  25  0.30

#    ...or ...

{KEY_MAGERR_SNR}:
- [band]  [m0] [snr0]   [m1] [snr1]  [sig_m]

#    ...or ...

{KEY_MAGERR_PDF}:   <yml file with fitted model params>
  INPUT_FILE: [input yml]
  BANDMAP:
    - [diffsky_band_name] [hostlib_band_name]

# options for noise on mags (apply to any of the magerr options above)
{KEY_ADD_NOISE_TO_MAGS}:  True   # default=True: add Gaussian flux noise to mags using the magerr at the true mag;
                          #   written magerr is evaluated at the noised mag.
                          #   noised flux <= 0 -> mag={MAG_NODETECT}, magerr={MAGERR_NODETECT}
{KEY_NOISE_SEED}:         12345  # optional; default = {NOISE_SEED_BASE} + crc32({KEY_CONE} name) % 1000000
{KEY_APPEND_TRUE_MAGS}:   False  # default=False: True -> also write true mags as [band]_obs{SUFFIX_TRUE}


OVERRIDE_FILE: <filename> # Optional read synthetic mags from external file instead of from OpenCosmo

# define selection cuts using diffsky-catalog column names
CUTWIN:
- dec             52   58  # degrees
- logsm_obs        8   13  # logmass cut
- redshift_true    0  1.8
- lsst_r           0   28

CONE_REGIONS:
- <ra>  <dec>  <radius>  <label> # degrees
[maybe later can add more independent cone regions]
    """
    
    print(f"{help_menu}\n")
    
    sys.exit()    
    # end print_help_menu
    
def read_yaml(path):
    path_expand = os.path.expandvars(path)
    logging.info(f"Reading YAML from {path_expand}")
    with open(path_expand) as f:
        return yaml.safe_load(f.read())
    # end read_yaml

def addcol_galid(cat_inp, config):
    cat_out         = cat_inp
    config['USE_SERIAL_TAG'] = False
    
    colname_diffsky_list = list( config['hostlib_varname_dict'].keys() )
    if 'serial_tag' not in colname_diffsky_list:
        return cat_out

    config['USE_SERIAL_TAG'] = True
    
    offset_tag = 1000000
    logging.info('')
    logging.info(f"Append serial_tag -> GALID with offset = {offset_tag}")
    
    serial_tag_list = np.arange(len(cat_out)) + offset_tag
    cat_out         = cat_out.with_new_columns(serial_tag = serial_tag_list)
    return cat_out


    
def cosmological_distances(redshift_true, cosmology):
    D_A = cosmology.angular_diameter_distance(redshift_true)
    # D_L = cosmology.luminosity_distance(redshift_true)
    return {'D_A': D_A }

def addcol_distances(cat_inp, config):
    
    n_row   = len(cat_inp)
    cat_out = cat_inp

    logging.info(f"Append angle-diameter distances D_A : ")
    t0 = time.time()
    
    cat_out = cat_out.evaluate(cosmological_distances,
                               cosmology = cat_out.cosmology,
                               insert=True, vectorize=True)

    print_proc_time(t0, "ADDCOL_DISTANCES", None)    
    #sys.exit(f"\n xxx DEBUG STOP xxx \n{cat_out[0:10]}")
    return cat_out

def addcol_sersic_indices(cat_inp, config):

    n_row   = len(cat_inp)
    cat_out = cat_inp
    HOSTLIB_VARNAMES_MAP = config[KEY_HOSTLIB_VARNAMES_MAP]

    logging.info('')
    addcol_dict = {}
    string_sersic_list = list( SERSIC_INDEX_DICT.keys() )
    for row in HOSTLIB_VARNAMES_MAP:
        colname = row.split()[0]
        if colname in string_sersic_list:
            s_index = SERSIC_INDEX_DICT[colname] 
            addcol_dict[f"{colname}"] = np.array([ s_index ] * n_row)
            logging.info(f"Append  {colname} = {s_index} ")
    # - - - -
    
    if len(addcol_dict) > 0 :
        cat_out = cat_out.with_new_columns(**addcol_dict)
        
    #sys.exit(f"\n xxx addcol_dict = \n{addcol_dict} ")

    return cat_out
    # end addcol_sersic_indices


def addcol_sersic_sizes(cat_inp, config):

    # For each alpha_xxx (kpc), add alpha_xxx_sersic (arcsec)
    # For each beta_xxx  (kpc), add beta_xxx_sersic (arcsec)

    t0 = time.time()
    
    # To be modified ; below needs to be complete re-written
    n_row   = len(cat_inp)
    cat_out = cat_inp
    HOSTLIB_VARNAMES_MAP = config[KEY_HOSTLIB_VARNAMES_MAP]

    search_prefix_list = ['alpha', 'beta' ]

    # galaxy size d(kpc) and D_A(Mpc) so
    #  theta = (.001*d/D_A) is in radians
    #  1 rad = (180/PI)*2600 = 206264.81 arcsec 
    #  fac   = .001 * 206264.81
    #  size_arcsec = fac * size_kpc / D_A
    
    arsec_per_rad = (180.0/3.14159) * 3600.0
    fac           = .001 * arsec_per_rad       # size(arcsec) = fac * d/D_A
    
    logging.info('')  
    logging.info('Append Sersic sizes (arcsec) computed from physical sizes (kpc):')
    addcol_dict = {}
    D_A         = cat_out.select(['D_A']).get_data().value    
    for row in HOSTLIB_VARNAMES_MAP:
        colname_add = row.split()[0]  # orig column with _Sersic does not exist
        for prefix in search_prefix_list:
            lenp = len(prefix)
            if colname_add[0:lenp] == prefix:
                colname_exist = colname_add.split('_Sersic')[0]
                logging.info(f"\t Append  {colname_add:<20} = {colname_exist}/D_A  ")
                size_kpc    = cat_out.select([colname_exist]).get_data().value
                size_arcsec = (size_kpc/D_A) * fac
                #print(f" xxx size_arcsec = {size_arcsec[0:10]}")
                addcol_dict[f"{colname_add}"] = size_arcsec

    # - - - -
    #sys.exit("\n xxx DEBUG STOP")
    
    if len(addcol_dict) > 0 :
        cat_out = cat_out.with_new_columns(**addcol_dict)

    print_proc_time(t0, "ADDCOL_SERSIC_ARCSEC", None)            
    #sys.exit(f"\n xxx addcol_dict = \n{addcol_dict} ")

    return cat_out
    # end addcol_sersic_sizes


# logsfr_obs = logssfr_obs + logsm_obs is computed at the pandas level in add_col_pd

def parse_config_driver(args, config):

    # July 2026
    # Driver routint to parse config file and compute lots of handy
    # lists and dictionaries.
    

    # make sure Sersic column definitions are consistent to avoid crash later
    check_Sersic_definitions(config)

    # parse required varname mapping between diffsky and hostlib
    config   = parse_config_varname_map(config)

    # parse optional override file
    config   = parse_config_override(config)
    
    # check options to compute mag errors    # xxx config['magerr_bands'] = []
    config['band_magerr_list_diffsky'] = []
    config = parse_config_magerr_snr5(args,config)
    config = parse_config_magerr_snr(args,config)
    config = parse_config_magerr_pdf(args,config)
    config['add_magerr']   = len(config['band_magerr_list_diffsky']) > 0

    # prepare area-frac and ra,dec ranges for each hostlib (but do not open)
    config  = parse_config_hostlib_info(config)

    config = parse_config_cones(args, config)
    config = parse_config_magerr_pdf_params(args, config) # Needs to come after parse_config_cones
    config = parse_config_mag_noise(args, config)    # Needs magerr band list and cones
    
    logging.info(f"")
    
    return config

# end parse_config_driver

def parse_config_magerr_pdf_params(args, config):
    # This function could be combined with parse_config_magerr_pdf(),
    # but it requires parse_config_cones() to have been run first
    
    MAGERR_PDF_DICT = config.setdefault(KEY_MAGERR_PDF, None)
    if not MAGERR_PDF_DICT:
        config[KEY_MAGERR_PDF] = MAGERR_PDF_DICT
        return config
    
    cone_dict = config[KEY_CONE] # Requires parse_config_cones
    if not cone_dict:
        sys.exit(f"\n ERROR: config file is missing {KEY_CONE} key that is required for {KEY_MAGERR_PDF} ")
        
    field     = list(cone_dict)[0] # Fragile alert; ignores multuple cones if/when that option exists
    pdfpar_yaml_file  = os.path.expandvars(MAGERR_PDF_DICT['INPUT_FILE'])
    sampler = MagErrSampler(pdfpar_yaml_file, field=field, repair_bad_bins=False)

    config["MAGERR_PDF_FIELD"] = field
    config["MAGERR_PDF_PAR_FILE"] = pdfpar_yaml_file
    config["MAGERR_PDF_SAMPLER"] = sampler

    # Equivalent code is already run in parse_config_magerr_pdf()
    #band_list = config["band_magerr_list_diffsky"]
    #for band in band_list:
    #    if band not in MAGERR_PDF_DICT['BANDMAP_DICT']:
    #        sys.exit(f"ERROR:  {band} band not in MAGERR_PDF_DICT['BANDMAP_DICT']: " \
    #                 f"{MAGERR_PDF_DICT['BANDMAP_DICT']}")
    #config[KEY_MAGERR_PDF] = MAGERR_PDF_DICT
        
    return config

def parse_config_mag_noise(args, config):

    # Created Nov 5 2026 by R.Chen
    # Parse options to add noise to mags (applies to any magerr option):
    #   ADD_NOISE_TO_MAGS (default True; only if mag errors are computed),
    #   NOISE_SEED (default from CONE_REGIONS name, so that each cone gets different randoms),
    #   APPEND_TRUE_MAGS (default False; auto-insert [band]_obs_true rows in HOSTLIB_VARNAMES_MAP).

    add_noise   = bool(config.get(KEY_ADD_NOISE_TO_MAGS, True)) and config['add_magerr']
    append_true = bool(config.get(KEY_APPEND_TRUE_MAGS, False)) and add_noise
    config['add_noise_to_mags']       = add_noise
    config['append_true_mags']        = append_true
    config['true_mag_varlist_diffsky'] = []
    if not add_noise :
        return config

    if KEY_NOISE_SEED in config :
        noise_seed = int(config[KEY_NOISE_SEED])
    else:
        cone_dict = config.get(KEY_CONE, None)
        if cone_dict :
            cone_name  = list(cone_dict)[0]
            noise_seed = NOISE_SEED_BASE + zlib.crc32(cone_name.encode()) % 1000000
        else:
            noise_seed = NOISE_SEED_BASE
    config['noise_seed'] = noise_seed

    config['do_magerr_scatter'] = args.do_magerr_scatter
    
    config['noise_note'] = \
        f"Gaussian flux noise added to mags using magerr at true mag; " \
        f"written magerr evaluated at noised mag; noised flux <= 0 -> " \
        f"mag={MAG_NODETECT}, magerr={MAGERR_NODETECT}; mags <= 0 (e.g. {NULL_VAL}) are unchanged"
    logging.info(f"  {KEY_ADD_NOISE_TO_MAGS} = True with {KEY_NOISE_SEED} = {noise_seed}; " \
                 f"{KEY_APPEND_TRUE_MAGS} = {append_true}")

    if append_true :
        # insert [band]_true row after each band row, then rebuild varname dictionaries
        HOSTLIB_VARNAMES_MAP = config[KEY_HOSTLIB_VARNAMES_MAP]
        hostlib_varname_dict = config['hostlib_varname_dict']
        hostlib_format_dict  = config['hostlib_format_dict']
        for band in config['band_magerr_list_diffsky']:
            if band not in hostlib_varname_dict : continue
            irow = [ row.split()[0] for row in HOSTLIB_VARNAMES_MAP ].index(band)
            band_true    = band + SUFFIX_TRUE
            hostlib_true = hostlib_varname_dict[band] + SUFFIX_TRUE
            HOSTLIB_VARNAMES_MAP.insert(irow+1, f'{band_true}  {hostlib_true}  {hostlib_format_dict[band]}')
            config['true_mag_varlist_diffsky'].append(band_true)
        config = load_varname_dicts(config, HOSTLIB_VARNAMES_MAP)

    return config
# end parse_config_mag_noise


def parse_config_cones(args, config):
    cones       = config.setdefault(KEY_CONE, None)
    select_cone = args.select_cone
    if select_cone:
        if not cones:
            sys.exit(f"ERROR:  --select_cone = {select_cone} but no {KEY_CONE} in config file")
        if select_cone not in list(cones):
            sys.exit(f"ERROR:  --select_cone = {select_cone} but not found in {KEY_CONE}")
        # Drop keys not in select_cone
        for key in list(cones):
            if key != select_cone:
                cones.pop(key)
    #sys.exit(f"xxx cones = {cones}")
    config[KEY_CONE] = cones
    
    return config


def parse_config_varname_map(config):

    logging.info('')
    logging.info(f"Parse {KEY_HOSTLIB_VARNAMES_MAP}" )

    # read map from user input and covert to dictionarys
    HOSTLIB_VARNAMES_MAP = config.setdefault(KEY_HOSTLIB_VARNAMES_MAP,None)
    CONE_REGION          = config.setdefault(KEY_CONE,None)

    if not HOSTLIB_VARNAMES_MAP:
        sys.exit(f"\n ERROR: config file is missing required {KEY_HOSTLIB_VARNAMES_MAP}")

    # Added Nov 9 by J.Medoff to avoid reliance on MAGERR_PDF
    #BANDMAP_INPUT = config['band_magerr_list_diffsky']
    #BANDMAP_INPUT = ['des_g', 'des_r', 'des_i', 'des_z']
    MAGERR_PDF_check = config.get(KEY_MAGERR_PDF)
    MAGERR_SNR_check = config.get(KEY_MAGERR_SNR)
    MAGERR_SNR5_check = config.get(KEY_MAGERR_SNR5)
    if MAGERR_PDF_check:
        BANDMAP_DICT = MAGERR_PDF_check['BANDMAP']
        BANDMAP_INPUT = [b.split()[0] for b in BANDMAP_DICT]
    elif MAGERR_SNR_check:
        BANDMAP_INPUT =	[b.split()[0] for b in MAGERR_SNR_check]
    elif MAGERR_SNR5_check:
        BANDMAP_INPUT = [b.split()[0] for b in MAGERR_SNR5_check]
    else:
        # No error model given
        #BANDMAP_INPUT = []
        sys.exit("No MAGERR given in config: either MAGERR_PDF, MAGERR_SNR, or MAGERR_SNR5")   
    #print(f'xxx BANDMAP_INPUT = {BANDMAP_INPUT}')
    
    b_diffsky_m5 = [] # [ '{survey}_{band}_m5' ]
    b_hostlib_m5 = [] # [ '{band}_obs_m5' ]
    for b_str in BANDMAP_INPUT:
        #diffsky_str = b_str.split()[0] # e.g., 'des_g'
        diffsky_m5_str = b_str + '_m5'
        b_diffsky_m5.append(diffsky_m5_str)
        hostlib_str = b_str.split('_')[1] # e.g., 'g'
        hostlib_m5_str = hostlib_str + '_obs_m5'
        b_hostlib_m5.append(hostlib_m5_str)
    
    # if [band]_obs_err are defined as HOSTLIB vars, then automatically add
    # obs_err_min and obs_err_min2
    rownum_list_obs_err = get_rownums_substring(HOSTLIB_VARNAMES_MAP, '_obs_err')
    if len(rownum_list_obs_err) > 0:
        rownum_last = int(rownum_list_obs_err[-1] )
        global ADDCOL_PD_NAMES
        for i, addcol in enumerate(ADDCOL_PD_ERRMIN) :
            rownum_insert = rownum_last + 1 + i
            HOSTLIB_VARNAMES_MAP.insert(rownum_insert, f'{addcol}  {addcol}  6.3f')
            # xxx mark delete Oct 6 2026   ADDCOL_PD_NAMES.append(addcol)
        #b_diffsky_m5  = [ 'des_g_m5', 'des_r_m5', 'des_i_m5', 'des_z_m5']
        #b_hostlib_m5  = [ 'g_obs_m5', 'r_obs_m5', 'i_obs_m5', 'z_obs_m5']
        for i, (addcol_diff, addcol_host) in enumerate(zip(b_diffsky_m5, b_hostlib_m5)) :
            rownum_insert = rownum_last + 1 + i
            HOSTLIB_VARNAMES_MAP.insert(rownum_insert, f'{addcol_diff}  {addcol_host}  6.3f')

    if CONE_REGION:
        rownum_insert = len(HOSTLIB_VARNAMES_MAP)
        HOSTLIB_VARNAMES_MAP.insert(rownum_insert, f'{VARNAME_FIELD}       {VARNAME_FIELD}  10s')
    
    config = load_varname_dicts(config, HOSTLIB_VARNAMES_MAP)

    return config
# end parse_config_varname_map

def load_varname_dicts(config, HOSTLIB_VARNAMES_MAP):

    # Nov 5 2026 R.Chen: moved here from parse_config_varname_map so that the dictionaries
    # can be rebuilt after rows are auto-inserted later (APPEND_TRUE_MAGS).
    hostlib_varname_dict = {}
    hostlib_format_dict  = {}

    HOSTLIB_VARNAMES_STRING = ''
    HOSTLIB_VARNAMES_LIST   = []
    FOUND_GALID = False

    for row in HOSTLIB_VARNAMES_MAP:
        logging.info(f"\t {row}")
        tmp_list = row.split()
        varname_diffsky = tmp_list[0]
        varname_hostlib = tmp_list[1]
        format_hostlib  = tmp_list[2]
        hostlib_varname_dict[varname_diffsky] = varname_hostlib
        hostlib_format_dict[varname_diffsky]  = format_hostlib
        HOSTLIB_VARNAMES_STRING += f"{varname_hostlib} "
        HOSTLIB_VARNAMES_LIST.append(varname_hostlib)
        
        if varname_hostlib == KEY_HOSTLIB_GALID:  FOUND_GALID = True
            
    logging.info('')

    config['hostlib_varname_dict']    = hostlib_varname_dict
    config['hostlib_format_dict']     = hostlib_format_dict
    config['HOSTLIB_VARNAMES_STRING'] = HOSTLIB_VARNAMES_STRING
    config['HOSTLIB_VARNAMES_LIST']   = HOSTLIB_VARNAMES_LIST    
    config['FOUND_GALID']             = FOUND_GALID
    
    return config
# end load_varname_dicts



def get_rownums_substring(rowlist, substr):
    # return list of row numbers containing "substr" string
    # E.g., rowlist = [ 'hello', 'bye', apple',  'app' ] and substr='app',
    # then this function returns [ 2, 3]
    
    rownum_list = []

    rownum = 0
    for row in rowlist:
        if substr in row:
            rownum_list.append(rownum)
        rownum += 1
        
    return rownum_list
# end get_rownums_substring

def parse_config_hostlib_info(config):

    # parse list of HOSTLIBs;
    # for each output HOSTLIB file, store area fraction to include.
    
    HOSTLIB_VARNAMES_STRING = config['HOSTLIB_VARNAMES_STRING'] 
    hostlib_dict = {}

    area_frac_list = []
    HOSTLIB_FILE_LIST = config[KEY_HOSTLIB_FILE]
    for row in HOSTLIB_FILE_LIST:
        hostlib_file = row.split()[0]
        area_frac    = float(row.split()[1])            
        hostlib_dict[hostlib_file] = {
            'area_frac'  : area_frac ,
            'ra_range'   : [] ,  # to be computed and filled later ..
            'dec_range'  : []
        }
        area_frac_list.append(area_frac)

    area_frac_max  = max(area_frac_list)
    n_hostlib      = len(HOSTLIB_FILE_LIST)

    # store more goodies on config blocl
    config['n_hostlib']      = n_hostlib
    config['hostlib_dict']   = hostlib_dict
    config['area_frac_max']  = area_frac_max
        
    return config
# end parse_config_hostlib_info


def parse_config_override(config):

    if KEY_OVERRIDE_FILE not in config:
        return config  # nothing to do here

    logging.info("")
    logging.info(f"Prepare {KEY_OVERRIDE_FILE} {config[KEY_OVERRIDE_FILE]}")
    
    override_file = os.path.expandvars(config[KEY_OVERRIDE_FILE])
    if not os.path.exists(override_file):
        sys.exit(f"\n ERROR: cannot find {KEY_OVERRIDE_FILE}: \n\t {override_file}")

    if KEY_OVERRIDE_COL not in config:
        sys.exit(f"\n ERROR: missing {KEY_OVERRIDE_COL} key to define columns in {KEY_OVERRIDE_FILE}")

    
    override_varlist_orig    = config[KEY_OVERRIDE_COL].split()
    override_varlist_diffsky = []
    nvar_override = len(override_varlist_orig)
    nvar_found    = 0
    count_dict = { VARTYPE_HOSTLIB: 0, VARTYPE_DIFFSKY: 0 }
    varlist_missing = []
    
    for var in override_varlist_orig:
        vartype, (varname_diffsky, varname_hostlib) = get_vartype(var,config)
        if vartype:
            override_varlist_diffsky.append(varname_diffsky)
            count_dict[vartype] += 1
            nvar_found += 1
            logging.info(f"   Identified {vartype} varname for {var} : varname_diffsky = {varname_diffsky}")
        else:
            varlist_missing.append(var)
            logging.info(f"ERROR: could not find overide var {var} in {KEY_HOSTLIB_VARNAMES_MAP}")
    # - - - -
    if nvar_found != nvar_override:
        sys.exit(f"\n ERROR: expect {nvar_override} OVERRIDE COLUMNS, \n" \
                 f"\t but found {nvar_found} override vars in {KEY_HOSTLIB_VARNAMES_MAP}.\n" \
                 f"\t Missing override vars: {varlist_missing}")

    if count_dict[VARTYPE_HOSTLIB] > 0 and count_dict[VARTYPE_DIFFSKY] > 0:
        sys.exit(f"\n ERROR: cannot mix DIFFSKY & HOSTLIB varnames in {KEY_OVERRIDE_COL}")

    config['override_varlist']         = override_varlist_orig  # varlist in OVERRIDE_FILE
    config['override_varlist_diffsky'] = override_varlist_diffsky # diffsky names
    
    PRINT_DEBUG = False
    if PRINT_DEBUG :
        print(f" xxx ")
        print(f" xxx count_dict = {count_dict}")
        print(f" xxx override_varlist_orig = {override_varlist_orig}")
        print(f" xxx override_varlist_diffsky = {override_varlist_diffsky}")
        sys.exit(f"\n xxx bye")

    return config
# end parse_config_override

def get_vartype(varname, config):

    vartype = None
    hostlib_varname_dict = config['hostlib_varname_dict']
    for varname_diffsky, varname_hostlib in hostlib_varname_dict.items():
        if varname ==  varname_diffsky:
            vartype = VARTYPE_DIFFSKY
            return VARTYPE_DIFFSKY, (varname_diffsky,varname_hostlib)
        if varname == varname_hostlib:
            return VARTYPE_HOSTLIB, (varname_diffsky,varname_hostlib)
            
    return None, (None,None)


def parse_config_magerr_pdf(args,config):

    MAGERR_PDF_DICT = config.setdefault(KEY_MAGERR_PDF,None)
    if not MAGERR_PDF_DICT:
        config[MAGERR_PDF_DICT] = None
        return config


    BANDMAP_INPUT = MAGERR_PDF_DICT['BANDMAP']  # user input map
    BANDMAP_DICT  = {}
    for b_string in BANDMAP_INPUT:
        b_diffsky  = b_string.split()[0]
        b_modelpar = b_string.split()[1]
        BANDMAP_DICT[b_diffsky] = b_modelpar

    #sys.exit(f"\n xxx MAGERR_MODELPAR_DICT = \n{MAGERR_MODELPAR_DICT}\n xxx ERRMAP_DICT = \n{ERRMAP_DICT}")    
    MAGERR_PDF_DICT['BANDMAP_DICT'] = BANDMAP_DICT

    config[KEY_MAGERR_PDF] = MAGERR_PDF_DICT
    config['band_magerr_list_diffsky'] = list(BANDMAP_DICT.keys())
    
    #sys.exit(f"\n xxx band_magerr_list(MAGERR_PDF) = \n{config['band_magerr_list_diffsky']}\n xxx MAGERR_MODELPAR_DICT = \n{MAGERR_MODELPAR_DICT}")
    
    return config

def parse_config_magerr_snr(args,config):

    # Created Jul 14 2026
    # parse MAG_SNR block if the form
    # MAG_SNR:
    # - [band]  [m0] [snr0]   [m1] [snr1]  [sig_m]  
    # - ... etc

    MAGERR_SNR = config.get(KEY_MAGERR_SNR, [])
    MAGERR_SNR_USE = []
    magerr_snr_dict = {}

    
    for row in MAGERR_SNR:
        words = row.split()
        band  = words[0]

        # if user defines HOSTLIB mag names, convert back to diffksy mag names
        vartype, (band_diffsky, band_hostlib) = get_vartype(band, config)
        
        mag_list = [ float(words[1]), float(words[3]) ]
        snr_list = [ float(words[2]), float(words[4]) ]

        if args.do_magerr_scatter:
            std_mag  = float(words[5])
            row_use = row
        else:
            std_mag  = 0.0
            row_use = row.replace(words[5],'0')
            
        magerr_snr_dict[band_diffsky] = \
            { 'mag_list': mag_list, 'snr_list':snr_list, 'std_mag': std_mag }
        config['band_magerr_list_diffsky'].append(band_diffsky)

        MAGERR_SNR_USE.append(row_use)

    # - - - - - - 
    config['magerr_snr_dict'] = magerr_snr_dict
    config[KEY_MAGERR_SNR]    = MAGERR_SNR_USE
    
    return config
#end parse_config_magerr_snr

def parse_config_magerr_snr5(args,config):    
    """ parse and load m5sig dictionaries and m5sig_bands list to config.
    """
    MAGERR_SNR5 = config.get(KEY_MAGERR_SNR5, [])
    MAGERR_SNR5_USE = []
        
    m5sig_dict     = {}
    m5sig_std_dict = {}

    for row in MAGERR_SNR5:
        words = row.split()
        band  = words[0]
        mag   = words[1]
        std   = 0.0
        if len(words) > 2 and args.do_magerr_scatter:
            std = words[2]

        # if user defines HOSTLIB mag names, convert back to diffksy mag names
        vartype, (band_diffsky, band_hostlib) = get_vartype(band, config)
        
        m5sig_dict[band_diffsky]     = float(mag)
        m5sig_std_dict[band_diffsky] = float(std)
        config['band_magerr_list_diffsky'].append(band_diffsky)

        row_use = f"{band}  {mag}  {std}"
        MAGERR_SNR5_USE.append(row_use)
        
    # - - - - 
    config['m5sig_dict']     = m5sig_dict
    config['m5sig_std_dict'] = m5sig_std_dict
    config['m5sig_bands']    = list(m5sig_dict.keys())  # to become obsolete
    config[KEY_MAGERR_SNR5]  = MAGERR_SNR5_USE  # in case disable_magerr_scatter override
    
    return config
#end parse_config_magerr_snr

def inject_override_columns(df_cat, config):
    ### Jun, 2026. AI + AMITRA
    """Inject pre-computedd magnitude columns into df_cat from the OVERRIDE_FILE parquet.

    Join key: gal_id (opencosmo, int64) ↔ serial_tag (mag output file, int64).
    gal_id is unique across real and synthetic cores (synthetic have core_tag=-1).
    df_cat must contain a 'gal_id' column (added temporarily by
    convert_galaxy_cat_to_pandas when OVERRIDE_FILE is set); it is dropped after join.
    Mag errors are recomputed from MAG_5SIG after the merge.

    Jul 15 2026 RK - refactor to use initialized lists and work for any variables, not just mags.
    """

    override_file = os.path.expandvars(config[KEY_OVERRIDE_FILE])

    if override_file.endswith('.parquet'):
        logging.info(f"inject_override_columns: reading parquet {override_file}")
        df_ov = pd.read_parquet(override_file)
    else:
        logging.info(f"inject_override_columns: reading HOSTLIB text {override_file}")
        
        open_func = gzip.open if override_file.endswith(".gz") else open
        with open_func(override_file, "rt", encoding="utf-8") as f:
            iline_varnames = 0 
            for i, line in enumerate(f):
                if line.startswith("VARNAMES:"):
                    iline_varnames = i
                    break

        logging.info(f"\t Skip {iline_varnames} lines before VARNAMES key")
        df_ov = pd.read_csv(override_file, sep=r"\s+", skiprows=iline_varnames, header=0)

    logging.info(f"  inject table: {len(df_ov):,} rows, columns: {list(df_ov.columns)}")

    # Determine which  columns to pull from the parquet
    hostlib_varname_dict = config['hostlib_varname_dict']   # diffsky → hostlib

    override_varlist          =  config['override_varlist']          # names in OVERRIDE_FILE
    override_varlist_diffsky  =  config['override_varlist_diffsky']  # diffsky names
    cols_to_merge = ['serial_tag']
    rename_map = {}
    
    for var_orig, var_diffsky in zip(override_varlist,override_varlist_diffsky) :
        
        if var_orig in df_ov.columns:
            cols_to_merge.append(var_orig)
            if var_orig != var_diffsky:
                rename_map[var_orig] = var_diffsky
        else:
            logging.warning(f"  inject_override_columns: '{var}' not in " \
                            f"{KEY_OVERRIDE_FILE} — filling {NULL_VAL}")
            df_cat[var_orig] = NULL_VAL

    # if override names are hostlib names, remap to diffsky names
    if rename_map:
        df_ov         = df_ov.rename(columns=rename_map)
        cols_to_merge = [rename_map.get(c, c) for c in cols_to_merge]

    # Left-merge on gal_id (df_cat) ↔ serial_tag (mag output) — both int64, exact match.
    # gal_id is unique across real + synthetic cores; replaces core_tag as join key
    # because synthetic cores all have core_tag=-1 (not usable as a key).
    # Deduplicate serial_tag first: light-cone periodic replicas can share gal_id.
    n_dup = df_ov['serial_tag'].duplicated().sum()
    if n_dup > 0:
        logging.warning(f"  inject_override_columns: dropping {n_dup} duplicate serial_tag rows "
                        f"from override table (light-cone periodic replicas); "
                        f"affected galaxies get first-occurrence magnitudes")
        df_ov = df_ov.drop_duplicates(subset=['serial_tag'], keep='first')

    # - - - -
    n_before = len(df_cat)
    df_cat = df_cat.merge(
        df_ov[cols_to_merge].rename(columns={'serial_tag': 'gal_id'}),
        on='gal_id', how='left'
    )

    # Drop gal_id — it was added temporarily for the join, not a HOSTLIB output column
    df_cat = df_cat.drop(columns=['gal_id'])

    n_missing = df_cat[override_varlist_diffsky[0]].isna().sum() if override_varlist_diffsky else 0
    if n_missing > 0:
        logging.warning(f"  inject_override_columns: {n_missing}/{n_before} galaxies have no mag match "\
                        f"— filling {NULL_VAL}")
        for var in override_varlist_diffsky:
            df_cat[var] = df_cat[var].fillna(NULL_VAL)

    logging.info(f"  inject_override_columns: merged for {n_before - n_missing:,}/{n_before:,} galaxies")

    return df_cat
# end inject_override_columns

def add_col_pd(df_cat, config):
    """Add columns via simple pandas arithmetic (after HDF5→pandas conversion).
    Called after inject_mag_columns so mag values are present in both modes."""

    logging.info('')
    logging.info('========== COMPUTE/APPEND COLUMNS (pandas) ===============')

    t0 = time.time()

    # - - - - -
    # logsfr = logssfr + logmass. Must be done before logsm_obs is replaced
    # with surviving mass, because diffsky logssfr_obs = SFR / mass FORMED.
    colnames = list(df_cat)

    logging.info("  Append logsfr_obs = logssfr_obs + logsm_obs")

    if VARNAME_LOGSSFR in colnames and VARNAME_LOGMASS in colnames:
        df_cat[VARNAME_LOGSFR] = df_cat[VARNAME_LOGSSFR] + df_cat[VARNAME_LOGMASS]
        print_proc_time(t0, "ADDCOL_LOGSFR", None)

    t0 = time.time()
    if VARNAME_LOGMASS == VARNAME_LOGMASS_INTEGRATED and VARNAME_LOGMASS in colnames:
        config['replace_col_logmass'] = True
        df_cat = replace_col_logmass(df_cat, config)
        print_proc_time(t0, "REPLACE_COL_LOGMASS", None)

        # JM - Dec 7 2026 - Reapply CUTWIN logmass cut now that logsm_obs is surviving mass
        for row in config.get(KEY_CUTWIN, []):
            cutvar, cutmin, cutmax = row.split()[0], float(row.split()[1]), float(row.split()[2])
            if cutvar == VARNAME_LOGMASS:
                n_before = len(df_cat)
                df_cat = df_cat[(df_cat[cutvar] > cutmin) & (df_cat[cutvar] < cutmax)].reset_index(drop=True)
                logging.info(f"  Reapply cut {cutmin} < {cutvar} < {cutmax} on surviving mass: " \
                             f"{n_before:,} -> {len(df_cat):,} rows")
                logging.warning(f"  Initial {cutvar} < {cutmax} cut was on formed mass; " \
                                f"some galaxies with surviving mass just below {cutmax} may already have been removed")
                if len(df_cat) == 0:
                    sys.exit(f"\n ABORT on zero rows after surviving-mass {cutvar} cut")


    # RK - Jul 14 2026 - define wrapper to add mag errors
    t0     = time.time()    
    df_cat = add_col_magerr(df_cat, config)
    df_cat = add_col_m5(df_cat, config) # Added Oct. 26 by J.Medoff
    df_cat = add_col_field(df_cat, config)
    
    print_proc_time(t0, "ADDCOL_MAGERR", None)
    
    return df_cat  # end add_col_pd

def replace_col_logmass(df_cat, config):

    # Created Nov 20 2026 by R.Kessler, J.Tweddle, Claude ...
    # Replace logsm_obs column values with surviving mass values.
    # Note "replace", not append column, so that downstream code
    # is not impacted.
    # Eventually diffsky team plans to add a surviving mass column,
    # so this method is hopefully only temporary.
    
    # Dec 01 2026 J.Tweddle: compute surviving mass from the diffsky SFH:
    #  + rebuild in-situ SFR(t) with diffstar.calc_sfh_galpop from the stored
    #    Diffstar + Diffmah params, in the mock's own cosmology
    #  + M_form,in-situ = int_0^t_obs SFR dt
    #    M_surv,in-situ = int_0^t_obs SFR(t) f_surv(t_obs - t) dt,
    #    f_surv = dsps surviving_mstar with KROUPA_PARAMS (the mock's SSP IMF)

    logging.info(f"  Replace {VARNAME_LOGMASS} with surviving mass")

    from diffstar import calc_sfh_galpop, DiffstarParams
    from diffmah  import DEFAULT_MAH_PARAMS
    from dsps.cosmology import flat_wcdm
    from dsps.imf.surviving_mstar import surviving_mstar, KROUPA_PARAMS

    varlist_diffstar, varlist_diffmah = get_sfh_param_names()

    # cosmology from the catalog (stored in convert_galaxy_cat_to_pandas)
    cosmo = config['diffsky_cosmology']
    cp    = flat_wcdm.CosmoParams(Om0 = cosmo.Om0,
                                  w0  = getattr(cosmo, 'w0', -1.0),
                                  wa  = getattr(cosmo, 'wa',  0.0),
                                  h   = cosmo.H0.value / 100.0)
    t0_gyr = float(flat_wcdm.age_at_z0(*cp))
    lgt0   = np.log10(t0_gyr)
    fb     = cosmo.Ob0 / cosmo.Om0
    tarr   = np.linspace(SFH_TMIN, t0_gyr, SFH_NTGRID)
    dt     = np.diff(tarr)

    zarr   = df_cat[VARNAME_REDSHIFT].to_numpy(dtype=np.float64)
    sfh_par = { v: df_cat[v].to_numpy() for v in varlist_diffstar + varlist_diffmah }

    n_gal  = len(df_cat)
    dlogsm = np.full(n_gal, np.nan)  # log10(M_surv / M_form), in-situ
    logging.info(f"    SFH integration: {n_gal:,} galaxies, {SFH_NTGRID} time steps, " \
                 f"t0 = {t0_gyr:.4f} Gyr, batch size {SFH_BATCH}")

    def cumtrapz(y):  # cumulative trapezoid integral of y(tarr) along axis 1
        c = np.cumsum(0.5 * (y[:, 1:] + y[:, :-1]) * dt, axis=1)
        return np.concatenate([np.zeros((len(y), 1)), c], axis=1)

    for i0 in range(0, n_gal, SFH_BATCH):
        idx = np.arange(i0, min(i0 + SFH_BATCH, n_gal))
        n   = len(idx)
        # pad to fixed batch size so that JAX compiles only once
        pad = np.concatenate([idx, np.full(SFH_BATCH - n, idx[0])]) if n < SFH_BATCH else idx
        sfh_params = DiffstarParams(*[sfh_par[v][pad] for v in varlist_diffstar])
        mah_params = DEFAULT_MAH_PARAMS._make([sfh_par[v][pad] for v in varlist_diffmah])
        sfh = np.asarray(calc_sfh_galpop(sfh_params, mah_params, tarr, lgt0=lgt0, fb=fb),
                         dtype=np.float64)[:n]
        sfh = np.clip(sfh, 0.0, None)   # Msun/yr

        # age of universe at each galaxy's redshift [Gyr]; evaluated per batch
        # because age_at_z needs ~16 kB per galaxy (~33 GB for 2M galaxies at once)
        to = np.asarray(flat_wcdm.age_at_z(zarr[pad], *cp), dtype=np.float64)[:n]
        # stellar age at t_obs for stars formed at tarr; clip to >= 1e5 yr
        # (only the grid point straddling t_obs is affected; f_surv ~ 0.995 there)
        lg_age_yr = np.log10(np.clip(to[:, None] - tarr[None, :], 1e-4, None) * 1e9)
        fsurv = np.asarray(surviving_mstar(lg_age_yr, **KROUPA_PARAMS), dtype=np.float64)

        m_cum = cumtrapz(sfh)          # mass formed by t       [1e9 Msun]
        s_cum = cumtrapz(sfh * fsurv)  # mass surviving at t_obs [1e9 Msun]

        # evaluate both at t_obs by linear interpolation on the grid
        j    = np.clip(np.searchsorted(tarr, to) - 1, 0, SFH_NTGRID - 2)
        f    = (to - tarr[j]) / (tarr[j + 1] - tarr[j])
        rows = np.arange(n)
        m_obs = m_cum[rows, j] * (1 - f) + m_cum[rows, j + 1] * f
        s_obs = s_cum[rows, j] * (1 - f) + s_cum[rows, j + 1] * f
        with np.errstate(divide='ignore', invalid='ignore'):
            dlogsm[idx] = np.where((m_obs > 0) & (s_obs > 0), np.log10(s_obs / m_obs), np.nan)

    n_bad = int(np.sum(~np.isfinite(dlogsm)))
    if n_bad > 0:
        logging.warning(f"    {n_bad:,} galaxies with no in-situ SFH: keep {VARNAME_LOGMASS} = formed mass")
    dlogsm = np.where(np.isfinite(dlogsm), dlogsm, 0.0)

    logging.info(f"    log10(M_surv/M_form): median {np.median(dlogsm):.3f}, " \
                 f"5-95% range [{np.percentile(dlogsm, 5):.3f}, {np.percentile(dlogsm, 95):.3f}]")

    df_cat[VARNAME_LOGMASS] = df_cat[VARNAME_LOGMASS] + dlogsm

    # drop SFH param columns that were selected only for this calculation
    df_cat = df_cat.drop(columns=config.get('sfh_param_cols_temp', []))

    return df_cat

def get_sfh_param_names():
    # Return lists of Diffstar and Diffmah parameter column names in the
    # diffsky catalog, as defined by the installed diffstar/diffmah versions.
    from diffstar import DEFAULT_DIFFSTAR_PARAMS
    from diffmah  import DEFAULT_MAH_PARAMS
    return list(DEFAULT_DIFFSTAR_PARAMS._fields), list(DEFAULT_MAH_PARAMS._fields)

def add_col_field(df_cat, config):
    # Be aware this only works for a single cone
    # May need to update later for multiple cones
    
    add_field = config[KEY_CONE]
    if not add_field:
        return df_cat

    field_name = list(config[KEY_CONE])[0]
    logging.info(f"Append Field = {field_name}")

    df_cat[VARNAME_FIELD] = field_name

    return df_cat

def add_col_m5(df_cat, config):
    # Added Oct. 26 by J.Medoff
    # Determines m5 from magerr distribution around magerr = 0.217
    # magerr at SNR 5 = 2.5/ln(10) / 5 = 0.217
    band_list = config['band_magerr_list_diffsky']

    for band in band_list:
        mag     = df_cat[band]
        band_err = band + '_err'
        magerr  = df_cat[band_err]
        magerr_cut = (magerr > 0.20) & (magerr < 0.235)
        m5 = np.median(mag[magerr_cut])

        band_m5 = band + '_m5'
        df_cat[band_m5] = m5

    return df_cat

def add_col_magerr(df_cat, config):

    add_magerr = False
    config['magerr_eval'] = {}   # band -> function(mag, rows) returning magerr; filled by each magerr option
    
    m5sig_dict      = config['m5sig_dict']
    if len(m5sig_dict) > 0:
        df_cat = add_col_magerr_snr5(df_cat,config)
        add_magerr = True
        
    magerr_snr_dict = config['magerr_snr_dict']
    if len(magerr_snr_dict) > 0:
        df_cat = add_col_magerr_snr(df_cat,config)
        add_magerr = True

    
    #if jonah_method:
    if config[KEY_MAGERR_PDF]:
        df_cat = add_col_magerr_pdf(df_cat,config)
        add_magerr = True

    # Nov 5 2026 R.Chen: add noise to mags (default); must come before add_col_magerr_min
    # because magerr is re-evaluated at the noised mags.
    if add_magerr and config['add_noise_to_mags'] :
        df_cat = fluctuate_col_mag(df_cat, config)

    # - - - - - - -  -
    # add auto-computed columns for min and 2nd min error among bands
    if add_magerr:
        add_col_magerr_min(df_cat, config)
        
    return df_cat


def add_col_magerr_min(df_cat, config):

    # auto-add colummn for min mag error, 2nd min, and 3rd min.
    band_list     = config['band_magerr_list_diffsky']
    band_err_list = [ b + '_err' for b in band_list ]

    logging.info(f"Add {ADDCOL_PD_ERRMIN} among bands ... ")

    sorted_vals = np.sort(df_cat[band_err_list].values, axis=1)
    for rank, addcol in enumerate(ADDCOL_PD_ERRMIN):
        df_cat[addcol] = sorted_vals[:, rank]
    
    #for rank, addcol in enumerate(ADDCOL_PD_ERRMIN):
    #    df_cat[addcol] = df_cat[band_err_list].apply(lambda row: sorted(row)[rank], axis=1)

    return df_cat

def add_col_magerr_pdf(df_cat,config):

    # Created Sep 11 2026 by R.Kessler and J.Medoff
    # add error columns based on random drawings from PDF,
    # where PDF in each band is estimated by parameters.

    logging.info(f"Add MAGERR using {KEY_MAGERR_PDF}")
    
    MAGERR_PDF_DICT = config[KEY_MAGERR_PDF]
    if not MAGERR_PDF_DICT:
        return

    # sampler created in parse_config_magerr and already has field information
    sampler = config["MAGERR_PDF_SAMPLER"]
    field = config["MAGERR_PDF_FIELD"]
    pdfpar_yaml_file = config["MAGERR_PDF_PAR_FILE"]

    band_list = config['band_magerr_list_diffsky']
    rng = np.random.default_rng(42) # Setting rng to make it repeatable
    
    for band in band_list:
        mag     = df_cat[band]
        band_pdfpar_yaml = MAGERR_PDF_DICT['BANDMAP_DICT'][band]
        #print(f'xxx band_pdfpar_yaml = {band_pdfpar_yaml}')

        if args.do_magerr_scatter:
            # Nov 5 2026 R.Chen: draw percentile explicitly (same draw as inside sampler) so that
            # magerr can be re-evaluated at the noised mag with the same percentile (fluctuate_col_mag).
            u_ran   = rng.random(len(mag))
            mag_err = sampler.sample(band_pdfpar_yaml, mag, u=u_ran, check_bin_means=0.5) # band string needs to match pdfpar_yaml_file
            # check_bin_means is fragile for samples with few events; instead of being a fixed number,
            # check_bin_means should depend on number of events
            config['magerr_eval'][band] = \
                lambda m, rows, b=band_pdfpar_yaml, u=u_ran: sampler.sample(b, m, u=u[rows])
        else:
            with open(pdfpar_yaml_file) as f:
                pdfpar_yaml_contents = yaml.safe_load(f.read())
            median_err = np.array(pdfpar_yaml_contents[field][band_pdfpar_yaml]['MEDIAN'])
            mag_min, mag_max, binsize = pdfpar_yaml_contents['MAG_BINS']
            n_bins = int(np.ceil((mag_max - mag_min) / binsize))
            # Turning these last few lines into a function so it's compatible with config['magerr_eval'][band]
            #mag = np.asarray(mag)
            #bin_index = ((mag - mag_min) // binsize).astype(int)
            #bin_index = np.clip(bin_index, 0, n_bins - 1)
            #mag_err = median_err[bin_index]
            def median_magerr(m, rows=None, median_err=median_err, mag_min=mag_min,
                              binsize=binsize, n_bins=n_bins):
                m = np.asarray(m)
                bin_index = ((m - mag_min) // binsize).astype(int)
                bin_index = np.clip(bin_index, 0, n_bins - 1)
                return median_err[bin_index]
            mag_err = median_magerr(mag)
            config['magerr_eval'][band] = median_magerr
        
        #mag_err = 0.01*mag   # test
        band_err = band + '_err'
        df_cat[band_err] = mag_err
    
    return df_cat 

def fluctuate_col_mag(df_cat, config):

    # Created Nov 5 2026 by R.Chen
    # Add Gaussian flux noise to the mags of each band in band_magerr_list_diffsky, for any
    # magerr option (MAGERR_SNR5, MAGERR_SNR, MAGERR_PDF), with
    #   sigma_flux = flux * err_true / FAC_DFDM
    # where err_true is the magerr already computed at the true mag. The written magerr is then
    # re-evaluated at the noised mag with config['magerr_eval'][band] (same percentile for
    # MAGERR_PDF, same per-galaxy m5/zp draw for MAGERR_SNR5/MAGERR_SNR), as for measured mags.
    #
    # Noised flux <= 0 -> mag = MAG_NODETECT and magerr = MAGERR_NODETECT.
    # Only valid mags (0 < mag < MAG_NODETECT, magerr finite and >= 0) are noised;
    # others (e.g., NULL_VAL for galaxies with no OVERRIDE_FILE match) are unchanged.
    # A Gaussian random is drawn for every row so that the randoms do not depend on
    # which rows are valid. If APPEND_TRUE_MAGS, the true mags are kept in [band]_true.
    #
    # Inputs:
    #   df_cat : pandas catalog with [band] and [band]_err columns
    #   config : uses band_magerr_list_diffsky, magerr_eval, noise_seed, append_true_mags
    #
    # Returns df_cat with noised [band] and re-evaluated [band]_err columns

    FAC_DFDM = 2.5 / math.log(10.0)   # = 1.0857; dmag/(dflux/flux)

    band_list   = config['band_magerr_list_diffsky']
    magerr_eval = config['magerr_eval']
    rng         = np.random.default_rng(config['noise_seed'])
    logging.info(f"  Add noise to mags with {KEY_NOISE_SEED} = {config['noise_seed']}")

    for band in band_list:
        band_err  = band + '_err'
        mag_true  = df_cat[band].values.astype(float)
        err_true  = df_cat[band_err].values.astype(float)
        if config['append_true_mags'] :
            df_cat[band + SUFFIX_TRUE] = mag_true

        gauran    = rng.normal(loc=0.0, scale=1.0, size=len(mag_true))
        valid     = (mag_true > 0.0) & (mag_true < MAG_NODETECT) & \
                    np.isfinite(err_true) & (err_true >= 0.0)

        flux        = np.pow(10.0, -0.4 * np.where(valid, mag_true, 0.0))
        sigma_flux  = flux * np.where(valid, err_true, 0.0) / FAC_DFDM
        flux_noised = flux + gauran * sigma_flux
        detect      = valid & (flux_noised > 0.0)
        nodetect    = valid & ~detect

        mag_noised           = mag_true.copy()
        mag_noised[detect]   = -2.5 * np.log10(flux_noised[detect])
        mag_noised[nodetect] = MAG_NODETECT

        magerr_noised           = err_true.copy()
        magerr_noised[nodetect] = MAGERR_NODETECT
        if detect.any() :
            magerr_noised[detect] = magerr_eval[band](mag_noised[detect], detect)

        df_cat[band]     = mag_noised
        df_cat[band_err] = magerr_noised
        logging.info(f"\t {band}: noised mags; {nodetect.sum()} of {len(mag_true)} with flux <= 0 " \
                     f"-> mag={MAG_NODETECT}, err={MAGERR_NODETECT}; " \
                     f"{(~valid).sum()} without valid mag are unchanged")

    return df_cat

# end fluctuate_col_mag

def add_col_magerr_snr(df_cat,config):

    # add magerr column using MAG_SNR block that provides two mag,snr pairs
    # to compute an effective ZP and sigSky.

    magerr_snr_dict = config['magerr_snr_dict']
    if len(magerr_snr_dict) == 0:
        return df_cat

    rng    = np.random.default_rng(seed=42)
    len_df = len(df_cat)

    # compute gauss random for each galaxy, with sigma=1
    gauran = rng.normal(loc=0.0, scale=1.0, size=len_df)
    
    band_list = config['band_magerr_list_diffsky']
    
    logging.info('  Append mag error columns using {KEY_MAGERR_SNR}:')

    for band in band_list:
        mag_list = magerr_snr_dict[band]['mag_list']
        snr_list = magerr_snr_dict[band]['snr_list']
        std_mag  = magerr_snr_dict[band]['std_mag']
        noise    = gauran * std_mag
        
        m0   = mag_list[0] + noise  # mag ref per event with noise
        m1   = mag_list[1] + noise
        snr0 = snr_list[0]  # scalar
        snr1 = snr_list[1]  # scalar

        # compute effective zp and sigsky for each galaxy
        tmp_p0    = np.pow(10.0,-0.4*m0)
        tmp_p1    = np.pow(10.0,-0.4*m1)
        tmp_numer = (tmp_p0 - tmp_p1)
        tmp_denom = (tmp_p0/snr0)**2 - (tmp_p1/snr1)**2
        tmp_ratio = tmp_numer/tmp_denom
        n_tot = len(tmp_ratio)

        # xxx mark n_neg = sum(1 for x in tmp_ratio if x < 0)
        n_neg = int((tmp_ratio < 0).sum())

        if n_neg > 0:
            sys.exit(f"\n ERROR: {n_neg} of {n_tot} {band} galaxies have neg arg for log in ZP calc.")
            
        #print(f" xxx {band} :  n_tot = {n_tot}  | n_neg = {n_neg} | m0 = {m0[0:4]}")
        zp        = 2.5*np.log10(tmp_numer/tmp_denom)

        f0        = np.pow(10.0,-0.4*(m0-zp))
        covsky    = (f0/snr0)**2 - f0

        flux      = np.pow(10.0,-0.4*(df_cat[band].values-zp))
        magerr    = 1.086 * np.sqrt(covsky+flux)/flux

        band_err   = band + '_err'  # key name to add
        df_cat[band_err] = np.clip(magerr, a_min=None, a_max=5.0)
        
        # Nov 5 2026 R.Chen: same formula with this galaxy's zp and covsky, for magerr at noised mag
        def eval_magerr_snr(m, rows, zp=zp, covsky=covsky):
            f = np.pow(10.0, -0.4*(m - zp[rows]))
            return np.clip(1.086 * np.sqrt(covsky[rows] + f)/f, a_min=None, a_max=5.0)
        config['magerr_eval'][band] = eval_magerr_snr
        
    #sys,exit(f"\n xxx bye from add_col_magerr_snr")
    return df_cat

#end add_col_magerr_snr

def add_col_magerr_snr5(df_cat,config):
    
    # mag errors from MAGERR_SNR5 (applies in both OVERRIDE_FILE and native-mag modes).
    # Beware that sky-dominated bkg is assumed, which becomesa poor approx
    # as source becomes brighter.
    #
    MAGERR_SNR5 = config.get(KEY_MAGERR_SNR5, []) 
    SNR5_INV = 0.2
    FAC_DFDM = 1.086  # 2.5/ln(10)
    MXMAGERR = 5.0

    m5sig_bands  = config['band_magerr_list_diffsky']
    if len(m5sig_bands) == 0 :
        return df_cat   # return unchanged cat

    # - - - - - - -
    m5sig_dict      = config['m5sig_dict']
    m5sig_std_dict  = config['m5sig_std_dict']
    rng             = np.random.default_rng(seed=42)
    len_df          = len(df_cat)
    
    logging.info('  Append mag error columns using {KEY_MAGERR_SNR5}:')

    for band in m5sig_bands :
        band_err   = band + '_err'
        m5sig      = m5sig_dict[band]
        m5sig_std  = m5sig_std_dict[band]

        if m5sig_std > 0 :
            m5sig_noisy = rng.normal(loc=m5sig, scale=m5sig_std, size=len_df)
        else:
            m5sig_noisy = m5sig  
            
        #m5sig_noisy = np.random.normal(m5sig, m5_err)

        logging.info(f"\t append {band_err} using m5sig = {m5sig} with std = {m5sig_std}")    
        powm5            = FAC_DFDM * SNR5_INV * np.pow(10.0, -0.4 * m5sig_noisy)
        err_values       = powm5 * np.power(10.0, 0.4 * df_cat[band].values)
        df_cat[band_err] = np.clip(err_values, a_min=None, a_max=MXMAGERR)

        # Nov 5 2026 R.Chen: same formula with this galaxy's m5sig draw, for magerr at noised mag
        def eval_magerr_snr5(m, rows, powm5=np.broadcast_to(powm5, (len_df,))):
            return np.clip(powm5[rows] * np.power(10.0, 0.4 * m), a_min=None, a_max=MXMAGERR)
        config['magerr_eval'][band] = eval_magerr_snr5


    return df_cat
# end add_col_magerr_snr5

def check_Sersic_definitions(config):

    # sanity check to make sure that a,b,n are defined for each sersic component,
    # and that number of weights is n_profile - 1.
    # Check HOSTLIB names that well-defined.

    sersic_list_dict = get_Sersic_list(config)

    val_list_a = sersic_list_dict['a']
    parnames_a = [ f"a{x}_Sersic" for x in val_list_a ]
    for par_Sersic, val_list in sersic_list_dict.items() :
        if par_Sersic == 'w' : continue
        if val_list != val_list_a:
            parnames = [ f"{par_Sersic}{x}_Sersic" for x in val_list ]
            sys.exit(f"\n ERROR: {par_Sersic} has Sersic components {parnames} \n" \
                     f"\t but a has {parnames_a} \n" \
                     f"Each Sersic component must have a, b, n")

    # - - - - -
    num_w = len(sersic_list_dict['w'])
    num_a = len(sersic_list_dict['a'])

    if num_a-1 != num_w :
        sys.exit(f"\n ERROR: expected {num_a-1} Sersic weights (w#_Sersic), but found {num_w}\n")
        
    return  # end check_Sersic_definitions

def get_Sersic_list(config):

    # return dictionary of lists for a, b, n, w
    # where a_list = [0,1] --> a0_Sersic and a1_Sersic are defined

    HOSTLIB_VARNAMES_MAP = config[KEY_HOSTLIB_VARNAMES_MAP]
    
    sersic_list_dict = { 'a': [],  'b': [],  'n': [],  'w':[]}

    for row in HOSTLIB_VARNAMES_MAP:
        varname_hostlib = row.split()[1]
        if '_Sersic' in varname_hostlib:
            par_Sersic = varname_hostlib[0:1] # a or b or n or w
            j      = varname_hostlib[1:2]  # 2nd char is 0, 1, etc 
            sersic_list_dict[par_Sersic].append(j)

    # sort each list in case user inputs strange ordering
    for par_Sersic, val_list in sersic_list_dict.items() :
        sersic_list_dict[par_Sersic] = sorted(val_list)
    
    return sersic_list_dict


# mag errors are computed at the pandas level in add_col_pd

def add_col_diffsky(cat_inp, config):
    """Add columns that require the HDF5/opencatalogs API (distances, Sersic geometry, GALID).
    Simple arithmetic columns (logsfr, mag errors) are deferred to add_col_pd."""

    logging.info('')
    logging.info('========== COMPUTE/APPEND COLUMNS (HDF5) ===============')

    cat_out = cat_inp

    # add GALID tag
    cat_out = addcol_galid(cat_out, config)

    cat_out = addcol_distances(cat_out, config)

    # add sersic indices
    cat_out = addcol_sersic_indices(cat_out, config)

    # add sersic angular sizes computed from physical sizes
    cat_out = addcol_sersic_sizes(cat_out, config)

    return cat_out  # end add_col_diffsky


def read_galaxy_cat(args, config):

    logging.info('')
    t0 = time.time()
    cat_dir  = config[KEY_CAT_DIR]
    
    if not os.path.exists(cat_dir):
        sys.exit(f"\n ERROR: cannot find galaxy catalog dir:\n\t{cat_dir}")

    # if symbolic link, then print resolved file
    cat_path = Path(cat_dir)
    if cat_path.is_symlink():
        cat_dir_symlink = cat_dir
        cat_path_resolved = cat_path.resolve()
        cat_dir           = str(cat_path_resolved)
        logging.info(f"Resolve catalog dir symlink:")
        logging.info(f"\t {cat_dir_symlink}")
        logging.info(f"\t  --->")
        logging.info(f"\t {cat_dir}")
        logging.info('')
        config[KEY_CAT_DIR] = cat_dir
        
    # fragile-alert reading catalog files with specific prefix

    if args.wildcard_lc:
        wildcard = f"{cat_dir}/lc_cores-*{args.wildcard_lc}*.hdf5"  
    else:
        wildcard = f"{cat_dir}/lc_cores-*.hdf5"  

    #args.lc_wildcard

    catalog_files = sorted( glob.glob(wildcard) )

    # - - - -
    # check columns in first file
    ds0 = oc.open( *[ catalog_files[0] ] )
    if args.print_column_substring:
        print_columns(args.print_column_substring, ds0.columns, ds0.descriptions)        
    
    check_diffsky_columns(config, ds0)
    del ds0
    # - - - -
        
    n_file = len(catalog_files)
    
    logging.info(f"Read {n_file} galaxy catalog files from {cat_dir}")

    ds = oc.open(*catalog_files, synth_cores=True)

    n_row = len(ds)
        
    logging.info(f"Done reading dataset with {n_row:,} rows")
    print_proc_time(t0,"READ_CATALOG", n_row)
        
    # - - - - - - 
    return ds

    # end read_galaxy_cat

def check_diffsky_columns(config, ds):

    # abort if user-requested diffksy column is not available
    hostlib_varname_dict = config['hostlib_varname_dict']

    # these are computed and hence don't exist in catalog
    # xxxx mark delete exception_list = [ 'serial', 'err', 'n_', 'D_A', 'Sersic', 'logsfr', ADDCOL_PD_FIELD ]
    exception_list = ABORT_EXCEPTION_LIST

    # if OVERRIDE_FILE is configured,  columns are not in HDF5 — skip them
    if KEY_OVERRIDE_FILE in config:
        exception_list    += config['override_varlist_diffsky']

    # Nov 5 2026 R.Chen: true-mag columns (APPEND_TRUE_MAGS) are computed, not in catalog
    exception_list = exception_list + config['true_mag_varlist_diffsky']

    nerr = 0
    for varname in list(hostlib_varname_dict):

        SKIPIT = False
        for e in exception_list:
            if e in varname:
                SKIPIT = True

        VALID = varname in ds.columns or SKIPIT
        if not VALID:
            print(f" ERROR: column {varname} is not available in catalog\n\tCheck exception_list = {exception_list}")
            nerr+=1
    if nerr > 0:
        sys.exit(f"\n FATAL ERROR: {nerr} missing columns.")
    return

def apply_cuts(cat_inp, config):

    # cat_inp is returned earlier from oc.open(*catalog_files, synth_cores=True)
    
    t0 = time.time()
    cat_out = cat_inp

    n_row_inp    = len(cat_inp)
    CUTWIN       = config.setdefault(KEY_CUTWIN,[])
    CONE_REGIONS = config[KEY_CONE]
    
    APPLY_CUTS   = len(CUTWIN) > 0  or CONE_REGIONS
    
    if not  APPLY_CUTS:
        return cat_out

    # fetch list of cut-var names to quickly check what's in it
    cutvar_list, cutwin_list = set_cutvar_list(CUTWIN)  # .xyz

    # xxx mark xxx
    #has_redshift = VARNAME_REDSHIFT  in cutvar_list
    #sys.exit(f" xxx cutvar_list = {cutvar_list} \n xxx cutwin_list = {cutwin_list}")
    # xxxxxx
    
    logging.info(f"")
    logging.info(f"Apply cuts:")

    # Aug 2026: check for cone regions (e.g., Roman)
    # Sep 2026: Updated by J.Medoff to account for new CONE_REGIONS format

    if CONE_REGIONS:
        for field, row in CONE_REGIONS.items():
            ra_cen       = float(row.split()[0])
            dec_cen      = float(row.split()[1])
            radius_cone  = float(row.split()[2])
            label        = f"cone_ra{ra_cen}_dec{dec_cen}"
            logging.info(f"Select cone region around RA={ra_cen:7.2f}  DEC={dec_cen:7.2f} " \
                         f"  RADIUS={radius_cone} deg")
            cone     = oc.make_cone( (ra_cen,dec_cen), radius_cone)  # default unit is degrees
            cat_cone = cat_out.bound(cone)
            n        = len(cat_cone)
            logging.info(f"\t n_galaxies in cone : {n:,} ")
            if n == 0 : continue
        cat_out = cat_cone

    # - - - - -
    for cutvar, cutwin in zip(cutvar_list, cutwin_list):
        cutmin = cutwin[0]
        cutmax = cutwin[1]
        logging.info(f"   Apply cut {cutmin} < {cutvar} < {cutmax} ")

        if cutvar == VARNAME_REDSHIFT:
            # specialized "with_redshift_range" is more efficient than general .filter
            cat_out = cat_out.with_redshift_range(cutmin,cutmax) 
        else:
            cat_out = cat_out.filter(oc.col(cutvar)<cutmax).filter(oc.col(cutvar)>cutmin)
            
        n_row_out = len(cat_out)
        logging.info(f"\t n_row after {cutvar} cut: {n_row_out:,} ")
        
    # - - - - - - - 
    n_row_out = len(cat_out)
    logging.info('')
    logging.info(f" Cuts reduce {n_row_inp:,} rows to {n_row_out:,} rows")

    if n_row_out == 0 :
        sys.exit(f"\n ABORT on zero rows after cuts")

    print_proc_time(t0, "APPLY_CUTS", None)
    
    return cat_out   # end apply_cuts

def set_cutvar_list(CUTWIN):
    cutvar_list = []
    cutwin_list = []
    for row in CUTWIN:
        cutvar = row.split()[0]
        cutmin = float(row.split()[1])
        cutmax = float(row.split()[2])
        cutvar_list.append(cutvar)
        cutwin_list.append( (cutmin,cutmax) )

    # if redshift is not first cutvar, re-sort so that redshift is
    # first on the list ... it is more efficient for applying cuts.
    k = cutvar_list.index(VARNAME_REDSHIFT)
    if k > 0:  # skip if k==0 since redshift is already first on the list
        cutvar_list = [cutvar_list[k]] + cutvar_list[:k] + cutvar_list[k+1:]
        cutwin_list = [cutwin_list[k]] + cutwin_list[:k] + cutwin_list[k+1:] 

    #sys.exit(f"\n xxx cutvar_list = {cutvar_list} \n xxx cutwin_list = \n{cutwin_list}")
    
    return cutvar_list, cutwin_list

def print_columns(substring, column_list, descript_list):

    # inputs:
    #   substring      : print columns containing this substring
    #   column_list    : list of all available columns
    
    if substring == 'all' :
        filtered_list = column_list
    else:
        filtered_list = [x for x in column_list if substring in x]
               
    print(f"\n DIFFSKY Columns:")

    for col in filtered_list:
        descript = descript_list[col]
        print(f"   {col:20s}:  {descript}")
        
    sys.exit("\nDone listing columns")
    
    return   # end print_columns

def write_hostlib_header(fp, hlib_file, ngal, config):

    # write DOCUMENTATION block and VARNAMES

    hostlib_dict            =  config['hostlib_dict']
    HOSTLIB_VARNAMES_STRING =  config['HOSTLIB_VARNAMES_STRING'] 
    HOSTLIB_VARNAMES_MAP    =  config[KEY_HOSTLIB_VARNAMES_MAP]
    do_magerr_scatter       =  config['do_magerr_scatter']
    replace_col_logmass     =  config.setdefault('replace_col_logmass', False)

    cat_dir      = config[KEY_CAT_DIR]
    cat_dir_base = os.path.basename(cat_dir)
    
    USERNAME     = os.environ['USER']
    HOSTNAME     = os.uname()[1]
    
    tnow        = datetime.datetime.now()
    TSTAMP      = f"{tnow.year:04d}-{tnow.month:02d}-{tnow.day:02d}"
    CODE        = os.path.basename(sys.argv[0])

    # prepare strings for hostlib's DOCANA
    ra_range  = hostlib_dict[hlib_file]['ra_range']
    dec_range = hostlib_dict[hlib_file]['dec_range']
    str_ra    = f"{ra_range[0]:6.1f}   {ra_range[1]:6.1f}"
    str_dec   = f"{dec_range[0]:6.1f}   {dec_range[1]:6.1f}"
    
    fp.write(f"DOCUMENTATION: \n")
    fp.write(f"  PURPOSE: host galaxy library for SNANA simulation \n")

    fp.write(f"  REF: \n")
    for ref, item_list in REF_DICT.items():
        AUTHOR = item_list[0]
        ADS    = item_list[1]
        fp.write(f"  - AUTHOR: {AUTHOR}\n")
        fp.write(f"    ADS:    {ADS}\n")
        
    fp.write(f"  USAGE_KEY:  HOSTLIB_FILE \n")
    fp.write(f"  USAGE_CODE: snlc_sim.exe \n")
    fp.write(f"  \n")
    fp.write(f"  DIFFSKY_NOTES: \n")
    fp.write(f"    CATALOG:    {cat_dir_base} \n")
    fp.write(f"    NGAL:       {ngal} \n")
    fp.write(f"    RA_RANGE:   {str_ra}      # degrees \n")
    fp.write(f"    DEC_RANGE:  {str_dec}     # degrees \n")
    fp.write(f"    MAGERR_SCATTER:     {do_magerr_scatter} \n")
    fp.write(f"    REPLACE_LOGMASS:    {replace_col_logmass}  " \
             f"# replace integrated logmass with surviving mass\n")
    if config['USE_SERIAL_TAG'] :
        fp.write("#   WARNING: GALID is sequential number unrelated to diffsky cat\n")

    # - - - -
    # Oct 6 2026: write list of misc config blocks
    key_name_list = [ KEY_HOSTLIB_VARNAMES_MAP, KEY_MAGERR_SNR5, KEY_MAGERR_SNR, KEY_MAGERR_PDF,
                      KEY_MAGERR_DUMMY, KEY_CUTWIN, KEY_CONE ]
    for KEY in key_name_list:
        d = config.setdefault(KEY,None)
        if d:
            fp.write(f"\n")
            fp.write(f"  {KEY}: \n")
            if isinstance(d,list):
                for row in d:
                    fp.write(f"  - {row} \n")
            if isinstance(d,dict):
                for key, item in d.items():
                    fp.write(f"    {key}: {item} \n")

    # Nov 5 2026 R.Chen: document noise on mags (only written when noise is added)
    if config['add_noise_to_mags'] :
        fp.write(f"\n")
        fp.write(f"  MAG_NOISE: \n")
        fp.write(f"    {KEY_ADD_NOISE_TO_MAGS}: True \n")
        fp.write(f"    {KEY_NOISE_SEED}: {config['noise_seed']} \n")
        fp.write(f"    {KEY_APPEND_TRUE_MAGS}: {config['append_true_mags']} \n")
        fp.write(f"    NOTE: {config['noise_note']} \n")
    # - - - - -  -
    SNANA_VERSION = get_snana_version()
    fp.write(f"\n")
    fp.write(f" PROVENANCE: \n")
    fp.write(f"  - creation code  {CODE} \n")
    fp.write(f"  - creation date  {TSTAMP} \n")
    fp.write(f"  - created by user={USERNAME} on node={HOSTNAME}  \n")
    fp.write(f"  - SNANA_VERSION       {SNANA_VERSION} \n")
    fp.write(f"  - OPENCOSMO_VERSION   {oc.__version__} \n");
    fp.write(f"DOCUMENTATION_END: \n")
    fp.write(f"\n")


    fp.write(f"VARNAMES: {HOSTLIB_VARNAMES_STRING} \n")

    fp.flush()
    
    return  # end write_hostlib_header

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

def downcast_df(df_cat, config):
    """Aug 2026 
    Downcast numeric columns to smallest safe dtype (Cluade) ... except for RA and DEC (RK)
    """
    for col in df_cat.select_dtypes(include='float64').columns:
        is_coord = 'RA' in col or 'DEC' in col
        if not is_coord:
            df_cat[col] = pd.to_numeric(df_cat[col], downcast='float')   # float64 → float32
            
    for col in df_cat.select_dtypes(include='int64').columns:
        df_cat[col] = pd.to_numeric(df_cat[col], downcast='integer')  # int64 → int32/int16
    return df_cat

def convert_galaxy_cat_to_pandas(galaxy_cat, config):

    logging.info(f"Convert galaxy catalog to pandas: ")

    hostlib_varname_dict = config['hostlib_varname_dict']
    cat_var_list         = list(hostlib_varname_dict.keys())

    exclude_var_list = []
    # exclude columns computed at pandas level — not present in HDF5 catalog
    exclude_var_list += ADDCOL_PD_NAMES

    # Always exclude mag error columns — not in HDF5, computed in add_col_pd
    exclude_var_list += [b + '_err' for b in config['band_magerr_list_diffsky'] ]
    exclude_var_list += [b + '_m5' for b in config['band_magerr_list_diffsky'] ]
    exclude_var_list += config['true_mag_varlist_diffsky']   # APPEND_TRUE_MAGS (Nov 5 2026 R.Chen)
    
    if KEY_OVERRIDE_FILE in config:
        # Also exclude raw mag band columns — not in HDF5, will be injected from parquet
        exclude_var_list += config['override_varlist_diffsky']
        
        # Add gal_id temporarily — needed as join key in inject_override_columns
        # (gal_id is unique across real + synthetic cores; core_tag=-1 for all synthetic)
        if 'gal_id' not in cat_var_list:
            cat_var_list.append('gal_id')
        logging.info(f"  (OVERRIDE_FILE mode: exclude override vars from HDF5 select, adding gal_id for join)")

    # exclude some columns from final cat_var_list
    cat_var_list = [v for v in cat_var_list if v not in exclude_var_list ]

    # Dec 01 2026 JT: if logsm_obs will be replaced by surviving mass (replace_col_logmass),
    # temporarily select the Diffstar+Diffmah params and store the catalog cosmology.
    config['sfh_param_cols_temp'] = []
    if VARNAME_LOGMASS == VARNAME_LOGMASS_INTEGRATED and VARNAME_LOGMASS in cat_var_list:
        varlist_diffstar, varlist_diffmah = get_sfh_param_names()
        sfh_cols_temp = [v for v in varlist_diffstar + varlist_diffmah if v not in cat_var_list]
        cat_var_list += sfh_cols_temp
        config['sfh_param_cols_temp'] = sfh_cols_temp
        config['diffsky_cosmology']   = galaxy_cat.cosmology
        logging.info(f"  (select SFH params for surviving mass: {sfh_cols_temp})")

    t0     = time.time()
    df_cat = galaxy_cat.select(cat_var_list).get_data().to_pandas()
    print_proc_time(t0, "CONVERT_TO_PANDAS", None )
    logging.info(f"")

    # convert radians to degrees
    if 'RAD' in DIFFSKY_ANGLE_UNIT:
        convert_angle_unit_degrees(df_cat)

    return df_cat

def convert_angle_unit_degrees(df_cat):

    # convert angle units from rad to degree; keep same column name
    substr             = DIFFSKY_ANGLE_PREFIX
    colname_angle_list = df_cat.columns[df_cat.columns.str.contains(substr)].tolist()

    n_col              = len(colname_angle_list)
    if n_col == 0:
        logging.info(f"WARNING: did not find {substr} column ")
        return
    
    colname_angle      = colname_angle_list[0]
    if n_col > 1:
        sys.exit(f"\n ERROR: ambiguous angle column: \n" \
                 f"\t {colname_angle_list} all contain '{substr}'\n")
        
    df_cat[colname_angle] = np.degrees(df_cat[colname_angle])
    return
    
def get_hostlib_row_format(row_val_list , config):

    # for input row, return row for HOSTLIB with user-specified format per item        
    hostlib_format_dict  = config['hostlib_format_dict']
    var_hlib_list  = list(hostlib_format_dict.keys() )
    fmt_hlib_list  = list(hostlib_format_dict.values() )

    row_hostlib = ''   
    for val, fmt in zip(row_val_list, fmt_hlib_list) :
        row_hostlib += f"{val:{fmt}} "

    #sys.exit(f"\n xxx row = \n{row_val_list} \n\t --> \n {row_hostlib} ")
    
    return row_hostlib  # end get_hostlib_row_format

def print_proc_time(t0, comment, N):
    t1 = time.time()
    dt = t1-t0

    key =  f"CPU({comment}):"

    msg = f"{key:<22} {dt:7.1f} sec"

    if N:
        rate = int(float(N)/dt)
        msg += f"  ({rate:,} per sec)"
        
    logging.info(f"\t {msg}")
    
    return

def translate_dec_costh(opt, x):

    # opt > 0 -> x=dec (deg), return cos(theta)
    # opt < 0 -> x=cos(th),   return dec in degrees

    if opt > 0 :
        th   = 90 - x
        y    = math.cos(np.radians(th))
    else:
        y    = 90 - np.degrees(math.acos(x)) 
        #sys.exit(f" xxx x=cos(th)={x}  y=dec={y}")
    return y

def get_coord_ranges(df_cat, config):

    # if there is a user cut on ra, dec, use each area_frac to compute
    # inner ra/dec range. If no user cuts, determine full ra/dec range from df_cat.

    logging.info(f" ======================================================= ")
    logging.info(f"Get RA,DEC coord range for each HOSTLIB")
    
    hostlib_dict         = config['hostlib_dict'] 
    hostlib_varname_dict = config['hostlib_varname_dict']
    cat_var_list = list(hostlib_varname_dict.keys())

    epsilon  = 1.0e-5
    ra_min         = df_cat[VARNAME_RA].min() - epsilon
    ra_max         = df_cat[VARNAME_RA].max() + epsilon
    dec_min        = df_cat[VARNAME_DEC].min() - epsilon
    dec_max        = df_cat[VARNAME_DEC].max() + epsilon
    
    ra_cen         = 0.5*(ra_max+ra_min)
    ra_half_range  = 0.5*(ra_max - ra_min)
     
    x_min          = translate_dec_costh(+1, dec_min)    
    x_max          = translate_dec_costh(+1, dec_max)
    x_cen          = 0.5 * ( x_max + x_min )
    x_half_range   = 0.5 * ( x_max - x_min )    
    
    #print(f" xxx full coord range: {ra_min:.4f} < ra {ra_max:.4f} " \
    #      f"| {dec_min:.4f} < dec < {dec_max:.4f}")
        
    for hlib_file, hlib_dict in hostlib_dict.items():
        area_frac     = hlib_dict['area_frac']
        tmp           = math.sqrt(area_frac)
        ra_tmp_min    = ra_cen - tmp * ra_half_range
        ra_tmp_max    = ra_cen + tmp * ra_half_range
        x_tmp_min     = x_cen  - tmp * x_half_range
        x_tmp_max     = x_cen  + tmp * x_half_range
        dec_tmp_min   = translate_dec_costh(-1, x_tmp_min)
        dec_tmp_max   = translate_dec_costh(-1, x_tmp_max)   
        hostlib_dict[hlib_file]['ra_range']  = [ ra_tmp_min,  ra_tmp_max ]
        hostlib_dict[hlib_file]['dec_range'] = [ dec_tmp_min, dec_tmp_max ]        

        str_ra  = f"{ra_tmp_min:.1f} <= ra <= {ra_tmp_max:.1f}"
        str_dec = f"{dec_tmp_min:.1f} <= dec <= {dec_tmp_max:.1f}" 
        logging.info(f"    {hlib_file:<36} : {str_ra} & {str_dec}   ")
        #print(f"\t\t xxx area_frac = {area_frac:.3f}  tmp={tmp:.4f}")
        #print(f"\t\t xxx x range: {x_tmp_min:.4f}  to {x_tmp_max:.4f}  | halfrange = {x_half_range:.4f} ")
    # - - - - - -     
    return hostlib_dict

def get_n_update_stdout(nrow_cat):

    n_update_stdout = 10000
    if nrow_cat >  500000:  n_update_stdout *= 10
    if nrow_cat > 5000000:  n_update_stdout *= 10
    
    return n_update_stdout

def write_hostlib_files(args, config, df_cat):
    
    t0 = time.time()
    
    hostlib_format_dict = config['hostlib_format_dict']
    hostlib_dict = config['hostlib_dict']
    FOUND_GALID  = config['FOUND_GALID']
    n_hostlib    = config['n_hostlib']
    var_list  = list(hostlib_format_dict.keys() )
    # xxx mem hog  row_list  = df_cat[var_list].values.tolist()
    nrow_tot  = len(df_cat)

    logging.info("")
    logging.info(f"Prepare writing {n_hostlib} HOSTLIB files ")

    nrow_cat = len(df_cat)
    n_update_stdout = get_n_update_stdout(nrow_cat)
    
    # check for random subsets
    ngal_write_dict  = {}
    ngal_expect_dict = {}    
    ngal_write_list = []
    row_mask        = {}

    for hlib_file, hlib_dict in hostlib_dict.items():

        logging.info(f"\t prepare row mask and DOCANA header for {hlib_file} ...")

        if '.gz' in hlib_file :
            fp      = gzip.open(hlib_file,"wt")
        else:
            fp      = open(hlib_file,"wt")
            
        hlib_dict['fp'] = fp  # store for GAL keys below
        ra_min  = hlib_dict['ra_range'][0]
        ra_max  = hlib_dict['ra_range'][1]
        dec_min = hlib_dict['dec_range'][0]
        dec_max = hlib_dict['dec_range'][1]                


        row_mask[hlib_file] = \
            (df_cat[VARNAME_RA]>=ra_min)   & (df_cat[VARNAME_RA]<=ra_max) & \
            (df_cat[VARNAME_DEC]>=dec_min) & (df_cat[VARNAME_DEC]<=dec_max)

        # xxxx Claude says this row_mask algorithm takes less memory, but it causes crash later
        #ra  = df_cat[VARNAME_RA].values
        #dec = df_cat[VARNAME_DEC].values
        #row_mask[hlib_file] = (ra >= ra_min) & (ra <= ra_max) & (dec >= dec_min) & (dec <= dec_max)
        # xxxxxxxx
        
        ngal                        = int(row_mask[hlib_file].sum())
        ngal_expect_dict[hlib_file] = ngal
        ngal_write_dict[hlib_file]  = 0
        hlib_file_maxevt = max(ngal_expect_dict, key=ngal_expect_dict.get) # hostlib with max rows
        write_hostlib_header(fp, hlib_file, ngal, config)
    # - - - -

    n_row_tot = len(df_cat)
    logging.info(f"  Start writing {n_row_tot:,} GAL rows to HOSTLIB(s) ... ")
    nrow = -1
    nrow_wr = 0

    CHUNK = n_update_stdout   # read in small-ish chunks to reduce memory (Claude's suggestion)
    for start in range(0, n_row_tot, CHUNK):
        chunk = df_cat.iloc[start:start + CHUNK]
        for hlib_file, hlib_dict in hostlib_dict.items():
            mask  = row_mask[hlib_file].iloc[start:start + CHUNK]
            sub   = chunk[mask]
            if sub.empty:   continue

            lines = []
            for item_list in sub[var_list].values.tolist():
                nrow += 1
                # convert comma-sep list into HOSTLIB-formatted row
                row_hostlib = get_hostlib_row_format(item_list,config)
        
                if not FOUND_GALID:
                    GALID = 1000000 + nrow
                    row_hostlib  = f"{GALID}  {row_hostlib}"
                    
                lines.append(f"GAL:  {row_hostlib} \n")
            # - - - -
            hlib_dict['fp'].writelines(lines)
            ntmp_wr = len(lines)
            ngal_write_dict[hlib_file] += ntmp_wr

            # update to stdout for HOSTLIB with max number of rows
            if hlib_file == hlib_file_maxevt:
                nrow_wr  = ngal_write_dict[hlib_file] 
                logging.info(f"\t Finished writing {nrow_wr:12,} rows to {hlib_file}")

    # - - - -  -
    # use unix sed utility to update DOCANA values now that we have ngal per hostlib

    logging.info('' )
    logging.info('Summary' )
        
    for hlib_file, hlib_dict in hostlib_dict.items():
        hlib_dict['fp'].close()
        ngal      = ngal_write_dict[hlib_file]        
        # print ngal to stdout
        logging.info(f"  {hlib_file:40}   ngal = {ngal:10,}  ")
        ngal_write_list.append(ngal)
        
        
    # - - - -
    nmax_gal = max(ngal_write_list)
    print_proc_time(t0, "WRITE_HOSTLIB", nmax_gal )
        
    return  # end write_hostlib_files




# ===================================================
def main():
    setup_logging()
    logging.info("# ========== BEGIN make_simsed_binaries ===============")

    t_start = time.time()
    args    = get_args() 
    config  = read_yaml(args.config_file)

    # parse config and add more stuff for easier access below
    config = parse_config_driver(args, config)

    # - - - - - - - - - 
    import opencosmo as oc
    logging.info(f"")
    logging.info(f"# ===============================================")
    logging.info(f"      opencosmo version: {oc.__version__}")
    logging.info(f"# ===============================================")
    
    # fetch entire galaxy catalog from HDF5
    galaxy_cat  = read_galaxy_cat(args, config)

    # apply cuts
    galaxy_cat  = apply_cuts(galaxy_cat, config)

    # add columns that need the HDF5/opencatalogs API (distances, Sersic geometry, GALID)
    galaxy_cat = add_col_diffsky(galaxy_cat, config)

    logging.info('==================================================')
    logging.info('')

    df_cat = convert_galaxy_cat_to_pandas(galaxy_cat, config)
    del galaxy_cat
    #df_cat = downcast_df(df_cat, config)  # 64 bit -> 32 bit | NO; messes up RA & DEC
    
    if KEY_OVERRIDE_FILE in config:
        # Inject pre-computed mags from parquet; join on core_tag ↔ serial_tag (both int64)
        df_cat = inject_override_columns(df_cat, config)

    # add columns via pandas arithmetic (logsfr, mag errors) — works in both modes
    df_cat = add_col_pd(df_cat, config)

        
    # figure out coordinate range for each hostlib
    config['hostlib_dict'] = get_coord_ranges(df_cat, config)

    # write hostlib file(s)
    write_hostlib_files(args, config, df_cat)

    print_proc_time(t_start, "TOTAL", None)
    
    logging.info("Done.")
    
    return

# =============================
if __name__ == "__main__":
    main()

    # === END: ===
    
