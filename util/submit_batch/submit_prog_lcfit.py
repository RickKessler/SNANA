# Created July 2020 by R.Kessler & S. Hinton
#
# xxx TO-DO : gzip merged ROOT file along with move; not in final wrapup
#
# Oct 12 2023 RK - begin refactor/update to allow stand-alone BayeSN-python LCFIT code.
#                  See dependence on LCFIT_SUBCLASS.
#
# Feb 14 2024 RK 
#    + rename NEVT_SNANA_CUTS to NEVT_LC_CUTS to have a more generic
#                  name for SALT3 and BayeSN.
#    + minor tweaks to post-process for subclass LCFIT_BAYESN.
#    + auto-set kill_on_fail flag if sync-event flag is set to avoid infinite 
#      wait-for-file if FITOPT000.FITRES is never created.
#
# Aug 28 2024 RK
#    + allow new kind of FITOPT to give JOBNAME <jobname> to easily run tests
#      over many old code versions. See -H LCFIT for help.
#
# Sep 18 2024 M.Grayling, RK
#    + check private_data_path for bayesn.
#
# Jun 18 2025: set n_split=n_core if only single FITOPT000
#
# Aug 27 2025: put import f90mnl in try/except block so that generic submit_batch
#              works without full snana setup.
#
# Sep 03 2025:
#   + for --merge_reste, untar remaining PIP*.tar.gz files
#   
# Feb 18 2026: add 'PDF' to list of table extensions (for marginalized PDF)
# Jun 05 2026: rename COLNUM_FIT_MERGE_XXX to COLNUM_LCFIT_MERGE_XXX
# Sep 02 2026: if FLAG_USE_SAME_EVENTS is used intead of OPT_SNCID_LIST, then
#              pass FLAG_USE_SAME_EVENTS key to snlc_fit (instead of legacy OPT_SNCID_LIST).
#              Note that snana.F90 was modified to accept FLAG_USE_SAME_EVENTS or OPT_SNCID_LIST.
#
# Oct 7 2026: 
#     + begin integrating SYST tables into merge process
#     + remove HBOOK stuff
#
# Nov 18 2026: integrate NPZ into BayeSN and SNANA class
#              Define TEXT, ROOT, NPZ for all classes, and then set
#              unavailable class to None in lists.
#
# Nov 25 2026: global FORCE_TEXTFILE_PREFIX = False so that user must specify
#              TEXTFILE_PREFIX or NPZFILE_PREFIX. No more forcing TEXTFILE_PREFIX.
#
# - - - - - - - - - -

import os, sys, shutil, yaml, glob
import logging
#import coloredlogs
import datetime, time, subprocess
import submit_util as util
import pandas as pd

try:
    import f90nml
except:
    pass

from   submit_params import *
from   submit_prog_base import Program

# =======================================

# Set flag to change FITOPTnnn.FITRES => FITOPTnnn.FITRES.TEXT so that it
# matches FITOPTnnn.FITRES.NPZ naming structure.
# Defaut is False; for development, set to true with --devel_flag 1120
# All pipeline codes must be tested with this flag before switching default to true.
APPEND_TABLE_TEXT_SUFFIX = False   # False --> text table has XXX.FITRES.tz, not XXX.FITRES.TEXT.gz

# set flag to force TEXTFILE_PREFIX even if user input is missing this key (legacy = True)
# With addition of NPZ table option, this flag should be set false
FORCE_TEXTFILE_PREFIX    = False

REFAC_MERGE_TEXT    = True   # gzip after each text table move instead of waiting until the end
REFAC_SNTABLE_DUMP  = True

# define dictionary of special/temp flags to print in banner
ALERT_LIST_DICT = {
    'REFAC_MERGE_TEXT'   : REFAC_MERGE_TEXT,
    'REFAC_SNTABLE_DUMP' : REFAC_SNTABLE_DUMP
}
ALERT_STRING = '  '.join( [ f"{x}={y}" for x,y in ALERT_LIST_DICT.items() ] )


LCFIT_SNANA  = 'SNANA'    # default uses SNANA's snlc_fit.exe
LCFIT_BAYESN = 'BAYESN'   # begin integratoin, Oct 2023
LCFIT_SALT3  = 'SALT3'    # placeholder for future ??
LCFIT_SUBCLASS  = None    # see prep_subclass to determine this from progam name

# - - - - - 
# define output table-format info 
ITABFMT_TEXT  = 0
ITABFMT_ROOT  = 1
ITABFMT_NPZ   = 2  # Oct 2026

TABLE_FORMAT_DICT = {
    FORMAT_TEXT: ITABFMT_TEXT,
    FORMAT_ROOT: ITABFMT_ROOT,
    FORMAT_NPZ : ITABFMT_NPZ
}

FORMAT_GZIP_LIST = [ FORMAT_TEXT, FORMAT_ROOT ] # list of formats to gzip (Dec 20 2026)

TABLE_EXTENSION_DICT = {
    FORMAT_TEXT:  '.gz' ,
    FORMAT_NPZ:   '.NPZ' 
}

FORMAT_REQUIRE_LIST  = [ FORMAT_TEXT, FORMAT_NPZ ]    # require at least one of these formats

TABLE_NAME_LIST    = [ SUFFIX_FITRES, SUFFIX_SNANA, SUFFIX_LCPLOT, SUFFIX_PDF, SUFFIX_SYST ] # for TEXT format only


# these globals will be updated in prep_subclass
TABLE_INPKEY_LIST  = []   # input key per format
TABLE_FORMAT_LIST  = list(TABLE_FORMAT_DICT.keys())   # format is used as suffix for file names
NTABLE_FORMAT      = 0 

KEY_SUBCLASS_DICT = {
    'version_photometry' :  {  # key for folder name for real or sim data 
        LCFIT_SNANA  : 'VERSION_PHOTOMETRY',
        LCFIT_BAYESN : '--version_photometry',
        LCFIT_SALT3  : None
    },

    'jobsplit' :  {   # used to internally select independent subsets
        LCFIT_SNANA  : 'JOBSPLIT',
        LCFIT_BAYESN : '--jobsplit',
        LCFIT_SALT3  : None
    },    
        
    'sim_prescale' : {   # optional prescale based on --fast or --faster command line input
        LCFIT_SNANA  : 'SIM_PRESCALE',
        LCFIT_BAYESN : '--sim_prescale',
        LCFIT_SALT3  : None
    },

    # outfile specifications
    'outfile_prefix' :  {
        LCFIT_SNANA  : 'TEXTFILE_PREFIX',
        LCFIT_BAYESN : '--textfile_prefix',
        LCFIT_SALT3  : None
    },

    'outfile_root' :  {
        LCFIT_SNANA  : 'ROOTFILE_OUT',
        LCFIT_BAYESN : None,
        LCFIT_SALT3  : None
    },

    'outfile_npz' :  {
        LCFIT_SNANA  : 'NPZFILE_PREFIX',
        LCFIT_BAYESN : '--npzfile_prefix', 
        LCFIT_SALT3  : None
    },

    'dummy_nocomma' : None
}

# - - - - - - - 
# here are a few things for SNANA &SNLCINP namelist,
# but NOT for other sub-classes.
# list of supplemental file inputs to copy IF no path is specified.
COPY_SNLCINP_FILES = \
    [ "KCOR_FILE", "FLUXERRMODEL_FILE", "HEADER_OVERRIDE_FILE", \
      "MAGCOR_FILE", "SIM_MAGCOR_FILE", "SNCID_LIST_FILE",  \
      "NONLINEARITY_FILE", "USERTAGS_FILE" ]

# abort if any of these &SNLCINP inputs are specified 
ABORT_ON_SNLCINP_INPUTS =  \
  [ "OUT_EPOCH_IGNORE_FILE",  "SNMJD_LIST_FILE", "SNMJD_OUT_FILE", \
    "SIMLIB_OUT", "SIMLIB_OUTFILE" ]

# - - - - - - -
# define columns in merge file
COLNUM_LCFIT_MERGE_STATE           = 0  # STATE required in col=0
COLNUM_LCFIT_MERGE_VERSION         = 1
COLNUM_LCFIT_MERGE_FITOPT          = 2
COLNUM_LCFIT_MERGE_NEVT_ALL        = 3  # NEVT0
COLNUM_LCFIT_MERGE_NEVT_LC_CUTS    = 4  # NEVT1
COLNUM_LCFIT_MERGE_NEVT_LCFIT_CUTS = 5  # NEVT2
COLNUM_LCFIT_MERGE_CPU             = 6

NMAX_STATE_CHANGE = 10  # max number of state changes per merge task (Nov 15 2022)

# hard-code option to validate each version; later pass as CONFIG arg
# 1->weak check on README file, 2->strong check, run snana.exe job
OPT_VALIDATE_VERSION = 1

# all merged files names have MERGE prefix before moving them
# to VERSION subdir and removing MERGE prefix.
PREFIX_MERGE = "MERGE"  

# CONFIG key options to append output FITRES file
KEY_APPEND_TABLE_VARLIST  = "APPEND_TABLE_VARLIST"
KEY_APPEND_TABLE_TEXTFILE = "APPEND_TABLE_TEXTFILE"

# prefix for short snana jobs to validate each version
PREFIX_TEMP_SNANA = "TEMP_SNANA"

# define script to dump number of events in table (for hbook & root)
if REFAC_SNTABLE_DUMP:
    SCRIPT_SNTABLE_DUMP = f"sntable_dump.py"
else:
    # Dec 20 2026:  obsolete ... delete this soon
    SCRIPT_SNTABLE_DUMP    = f"sntable_dump_obsolete.py"   # use this script ...
    Cprogram_SNTABLE_DUMP  = f"sntable_dump.exe"           # which calls this underlying program

# define program to merge text-fitres files
PROGRAM_COMBINE_FITRES = f"combine_fitres.exe"
NULLVAL_COMBINE_FITRES = -9191   # value for missing CID in extern file

PROGRAM_SNANA = 'snana.exe'

# flags for debug utility to force table-merge failure
FLAG_FORCE_MERGE_TABLE_MISSING = 1
FLAG_FORCE_MERGE_TABLE_CORRUPT = 2

FITOPT_STRING = "FITOPT"

# optional part of FITOPT label to exclude from BBC reject list
# and to exclude from using CID list from FITOPT000
FITOPT_STRING_NOREJECT = "NOREJECT" 

# key to use FITOPT000 sample for all other FITOPTs; for CONFIG and snlc_fit
#                        pippin/submit key       snlc_fit key name
KEYLIST_FLAG_USE_SAME_EVENTS  = [ 'FLAG_USE_SAME_EVENTS', 'OPT_SNCID_LIST' ]

# ====================================================
#    BEGIN FUNCTIONS
# ====================================================

class LightCurveFit(Program):
    def __init__(self, config_yaml):

        config_prep = {}
        config_prep['program'] = PROGRAM_NAME_LCFIT
        super().__init__(config_yaml, config_prep)

    def set_output_dir_name(self):
        CONFIG     = self.config_yaml['CONFIG']
        input_file = self.config_yaml['args'].input_file  # for msgerr
        msgerr     = []
        if 'OUTDIR' in CONFIG :
            output_dir_name = os.path.expandvars(CONFIG['OUTDIR'])
        else:
            msgerr.append(f"OUTDIR key missing in yaml-CONFIG")
            msgerr.append(f"Check {input_file}")
            util.log_assert(False,msgerr) # just abort, no done stamp

        return output_dir_name,SUBDIR_SCRIPTS_LCFIT
        # end set_output_dir_name

    def submit_prepare_driver(self):
        
        CONFIG       = self.config_yaml['CONFIG']
        input_file   = self.config_yaml['args'].input_file 

        # check which subclass/code-type (SNANA, BayeSN, SALT3
        self.fit_prep_subclass()

        # read/store &SNLCINP namelist (for SNANA subclass only
        self.config_prep['snlcinp'] = None
        if LCFIT_SUBCLASS == LCFIT_SNANA:
            nml = f90nml.read(input_file)
            self.config_prep['snlcinp'] = nml['snlcinp']
            self.fit_prep_check_SNLCINP()
        elif LCFIT_SUBCLASS == LCFIT_BAYESN:
            # M. Grayling, Sep 2024
            tmp = util.extract_yaml(input_file, None, None)
            del tmp['CONFIG']  # Avoid confusion with submit_batch keys
            self.config_prep['snlcinp'] = tmp


        # assemble list all possible paths where data/sim could be
        self.fit_prep_path_list()

        # get list of versions to fit, along with path to each version
        self.fit_prep_VERSION()

        # get list of FITOPT-options
        self.fit_prep_FITOPT()

        # compute and store indexing for split jobs
        self.fit_prep_index_lists()

        # check output table options
        self.fit_prep_table_options()

        # copy supplemental input files that don't have a path
        self.fit_prep_copy_files()

        # check SAME-EVENT (SYNC) option to use same SNe as in FITOPT000
        self.fit_prep_same_sncid()

        # end submit_prepare_driver

        return
    # end submit_prepare_driver

    def fit_prep_subclass(self):
        # Created Oct 2023
        # Default LCFIT_SUBCLASS = LCFIT_SNANA;
        # here check program name for bayesn and salt3 subclass.

        CONFIG       = self.config_yaml['CONFIG']
        args         = self.config_yaml['args']
        program_name = self.config_prep['program'].lower()

        global LCFIT_SUBCLASS, TABLE_FORMAT_LIST, NTABLE_FORMAT, TABLE_INPKEY_LIST
        global APPEND_TABLE_TEXT_SUFFIX ; APPEND_TABLE_TEXT_SUFFIX = ( args.devel_flag == 1120 )

        if 'bayesn' in program_name :
            LCFIT_SUBCLASS    = LCFIT_BAYESN  
            
        elif 'salt3' in program_name :
            LCFIT_SUBCLASS = LCFIT_SALT3  # placeholder for future addition ??
            
        else :
            # default is SNANA lcfit
            LCFIT_SUBCLASS    = LCFIT_SNANA

        NTABLE_FORMAT     = len(TABLE_FORMAT_LIST) 
        
        if len(ALERT_LIST_DICT) > 0:
            util.print_loud_banner(f"ALERT: {ALERT_STRING}")

        # load input key(s) TABLE_INPKEY_LIST for each format
        outfile_key_subclass_dict = {
            FORMAT_TEXT : 'outfile_prefix',
            FORMAT_ROOT : 'outfile_root' ,
            FORMAT_NPZ  : 'outfile_npz'
        }
        for fmt in TABLE_FORMAT_LIST:
            key_subclass_dict = outfile_key_subclass_dict.setdefault(fmt,None)
            if not isinstance(key_subclass_dict,str):
                sys.exit(f"\n ERROR: Invalid key_subclass_dict={key_subclass_dict} for fmt={fmt}")
            key_input_file = KEY_SUBCLASS_DICT[key_subclass_dict][LCFIT_SUBCLASS] # key in fit-input file
            TABLE_INPKEY_LIST.append(key_input_file)
            #logging.info(f"\t format {fmt} --> pass {LCFIT_SUBCLASS} key = {key_input_file}")
                
        # - - - - - - - 
        msg = f"\n\t !!!! LCFIT_SUBCLASS = {LCFIT_SUBCLASS} !!!! \n"
        logging.info(msg)
        return
        # end fit_prep_subclass
        # - - - - - - - - - 

    def fit_prep_same_sncid(self):

        # Created Jan 8 2021
        # if user sets OPT_SNCID_LIST in CONFIG, then use FITOPT000.FITRES
        # (.gz or .NPZ) as event mask for all successive FITOPTs so that
        # all re-analyses use the same events. However, if NOREJECT
        # is part of FITOPT label, ignore OPT_SNCID_LIST.
        #
        # Dec 17 2026: fix to work with NPZ or TEXT format
        
        CONFIG           = self.config_yaml['CONFIG']
        opt_same_events  = self.config_prep['opt_same_events']  
        key_same_events  = self.config_prep['key_same_events']  
        use_table_format = self.config_prep['use_table_format']
        primary_table_format = self.config_prep['primary_table_format']
        
        KEY_FILE = 'SNCID_LIST_FILE'       # key for snlc_fit
        argdict_same_sncid = {}

        sncid_base_file = f"FITOPT000.{SUFFIX_FITRES}" + TABLE_EXTENSION_DICT[primary_table_format]

        # xxx mark delete 12.18 2026 xxxxxxx
        if not REFAC_MERGE_TEXT and primary_table_format == FORMAT_TEXT:  # legacy
            sncid_base_file = f"FITOPT000.{SUFFIX_FITRES}"                # legacy
        # xxxxxxxx end mark xxxxxxxxxxx

        if opt_same_events > 0 :         
            # make list of reference FITOPT000.FITRES file for each 
            # data version
            print(f"\n  PREPARE {key_same_events} to USE SAME EVENTS " \
                  f"FOR ALL FITOPTs\n")
            arg_opt       = f"{key_same_events} {opt_same_events}"
            arg_file_list = []
            output_dir    = self.config_prep['output_dir']
            version_list  = self.config_prep['version_list']   
            for version in version_list :
                sncid_file = f"../{version}/{sncid_base_file}"  
                arg_file_list.append(f"{KEY_FILE} {sncid_file}")

            argdict_same_sncid['arg_opt']        = arg_opt
            argdict_same_sncid['arg_file_list']  = arg_file_list

        # load the goodies
        self.config_prep['argdict_same_sncid'] = argdict_same_sncid

        # end fit_prep_same_scnid


    def fit_prep_copy_files(self):

        # if supplemental input file (passed from &SNLCINP, &FIT, ... ) 
        # has no path (i., not '/'),
        #  + make sure that it exists (abort if not)
        #  + copy to SPLIT_JOBS_LCFIT where split-jobs run
        #
        # Ignore null strings so that things like
        #    MY_WHATEVER_FILE = ''
        # are ignored and doesn't abort.
        #
        # Full paths should be included for all input files defined
        # inside &SNLCINP, in which case this function does nothing.
        # For testing, however, it may be convenient to work with
        # local files; in this case, such files are copied to 
        # SPLIT_JOBS_LCFIT where the split-jobs are run.
        #
        # Oct 13 2023: update to select copy files based on subclass

        script_dir  = self.config_prep['script_dir']
        input_file  = self.config_yaml['args'].input_file 

        # always copy primary input file
        shutil.copy(input_file,script_dir)

        # fetch list of files to copy based on sub-class

        if LCFIT_SUBCLASS == LCFIT_SNANA:
            copy_list = self.get_copy_file_list_SNANA()

        elif LCFIT_SUBCLASS == LCFIT_BAYESN:
            copy_list = self.get_copy_file_list_BAYESN()

        elif LCFIT_SUBCLASS == LCFIT_SALT3:
            copy_list = self.get_copy_file_list_SALT3()


        if len(copy_list) > 0 :
            copy_list_string = " ".join(copy_list)
            msg = f" Copy these input files to {SUBDIR_SCRIPTS_LCFIT}:\n" \
                  f"   {copy_list_string} \n"
            logging.info(msg)
            os.system(f"cp {copy_list_string} {script_dir}/")

        # fit_prep_copy_files

    def get_copy_file_list_SNANA(self):

        # return list of files to copy into script_dir.
        # These are files with no path; files with a full path
        # are not copied (because they can be large)

        snlcinp     = self.config_prep['snlcinp']
        msgerr      = []
        copy_list   = []
        for key_infile in COPY_SNLCINP_FILES :
            if key_infile in snlcinp :
                infile     = snlcinp[key_infile]
                no_path    = "/" not in infile
                if no_path and len(infile) > 0 : 
                    if not os.path.isfile(infile):
                        msgerr.append(f" Missing input file for "\
                                      f"{key_infile} = '{infile}'")
                        msgerr.append(f"Check &SNLCINP in {input_file}")
                        self.log_assert(False,msgerr)
                    copy_list.append(infile)
        return copy_list

        # end get_copy_file_list_SNANA

    def get_copy_file_list_BAYESN(self):
        return []
        # end get_copy_file_list_BAYESN

    def get_copy_file_list_SALT3(self):
        return []
        # end get_copy_file_list_SALT3

        
    def fit_prep_check_SNLCINP(self):

        # Abort on particulare SNLCINP inputs that are not allowed
        # to run in batch mode.

        snlcinp    = self.config_prep['snlcinp']
        key_list_invalid = ""
        for key in ABORT_ON_SNLCINP_INPUTS :
            if key in snlcinp :
                key_list_invalid += f"{key} "
        
        if len(key_list_invalid) > 0 :
            msgerr = []
            msgerr.append(f"Found &SNLCINP keys not allowed in batch mode:")
            msgerr.append(f"  {key_list_invalid} ")
            self.log_assert(False,msgerr)

        # end fit_prep_check_SNLCINP

    def fit_prep_path_list(self):

        # find all possible paths where data or sim could be
        # Store array path_check_list
        #
        # Oct 12 2023: 
        #   refactor to find private_data_path with aribtrary SUBCLASS.

        path_sim_default    = f"{SNDATA_ROOT}/SIM"
        path_data_default   = f"{SNDATA_ROOT}/lcmerge"
        path_sim_list_file  = f"{path_sim_default}/PATH_SNDATA_SIM.LIST"
        path_check_list = []
        
        path_check_list.append(path_data_default)
        path_check_list.append(path_sim_default)

        # check private_data_path, and beware that input is based on LCFIT_SUBCLASS        
        key      = 'private_data_path'
        private_data_path       = None

        if LCFIT_SUBCLASS == LCFIT_SNANA or LCFIT_SUBCLASS == LCFIT_BAYESN:
            snlcinp  = self.config_prep['snlcinp']
            if key in snlcinp :
                private_data_path = snlcinp[key] # keep env in path name

        elif LCFIT_SUBCLASS == LCFIT_SALT3 :
            pass        

        # add private path to list if not accidentally re-defining default path
        # (i.e., ignore mistake to specify PRIVATE_DATA_PATH = SNDATA_ROOT/lcmerge)
        self.config_prep[key] = private_data_path
        if private_data_path is not None:
            path_expand = os.path.expandvars(private_data_path)
            if path_expand != path_data_default: 
                path_check_list.append(path_expand)

        # - - - - 
        with open(path_sim_list_file,"r") as f :
            for line in f:
                path_expand = os.path.expandvars(line.rstrip("\n"))
                path_check_list.append(path_expand)
                
        #print(f" xxx path_check_list = {path_check_list} ")

        self.config_prep['path_check_list']   = path_check_list
        # end fit_prep_path_list

    def fit_prep_VERSION(self):        

        # read/store each VERSION and path where it is locaated; 
        # if wildcard, go fishing in data areas and sim areas 
        # specified in $SNDATA_ROOT/SIM/PATH_SNDATA_SIM.LIST
        # Finally, create output_dir/[VERSION] for each version ...
        # this is where merged table files end up.
        #
        # Oct 7 2025: fix to allow partial path versions e.g, DES-SN3YR/DES-SN3YR_LOWZ

        input_file      = self.config_yaml['args'].input_file 
        path_check_list = self.config_prep['path_check_list']
        output_dir      = self.config_prep['output_dir']
        CONFIG          = self.config_yaml['CONFIG']
        KEYLIST         = [ 'VERSION' ]
        version_list_tmp = util.get_YAML_key_values(CONFIG,KEYLIST)

        # for each version, check all paths ... expand
        # version wildcards and make sure that each version
        # appears once and only once.

        version_list      = []
        path_version_list = []
        msg_list          = []
        version_notFound_list = [] # for err msg only
        msgerr  = []
        nerr_validate = 0
        opt_validate  = OPT_VALIDATE_VERSION
        
        logging.info("\n Search for VERSION wildcards and paths: ")

        for v_tmp in version_list_tmp :  # may include wild cards
            found     = False

            for path in path_check_list :  
                path_plus_v = f"{path}/{v_tmp}"
                v_list  = sorted(glob.glob(path_plus_v))

                for v in v_list:
                    found   = True
                    version = os.path.basename(v)
                    folder  = os.path.dirname(v)  # 10.07.2025

                    # avoid tar files and gz files
                    if '.tar' in v : continue
                    if '.gz'  in v : continue

                    validate,msg_status = \
                        self.fit_validate_VERSION(opt_validate, folder, version)

                    msg = f"   Found VERSION {version}    {msg_status}"
                    logging.info(f"{msg}")
                    if validate is False :
                        nerr_validate += 1  # store all errors before abort
                    version_list.append(version)
                    path_version_list.append(path)
                    msg_list.append(msg)  # used below in case of log_assert

            if not found :
                logging.info(f"   ERROR: could not find {v_tmp} ")
                version_notFound_list.append(v_tmp)

        if len(version_notFound_list) > 0 :
            msgerr.append("Could not find the following VERSION(s)")
            for v in version_notFound_list :
                msgerr.append(f"   {v} ")
            self.log_assert(False,msgerr)

        # check for duplicates 
        n_dupl_list,dupl_list = util.find_duplicates(version_list)
        n_list = len(n_dupl_list)
        if n_list > 0 :
            msgerr.append("Invalid multiple VERSIONs")
            for i in range(0,n_list):
                dupl   = dupl_list[i]
                n_dupl = n_dupl_list[i]
                msgerr.append(f"\t Found {n_dupl} {dupl} directories")
            msgerr.append(f"Only one VERSION directory allowed.")
            msgerr.append(f"Check these directories:")
            for path in set(path_version_list):
                msgerr.append(f"\t {path}")
            self.log_assert(False,msgerr)

        # abort on validation errors, otherwise remove TEMP_SNANA files
        # Note that errors above are stored so that here ALL errors
        # are printed in abort message.
        if nerr_validate > 0 :
            msgerr.append(f"Validation error on {nerr_validate} versions; ")
            msgerr += msg_list
            self.log_assert(False,msgerr)
        else :
            cmd = f"cd {output_dir}; rm {PREFIX_TEMP_SNANA}* 2>/dev/null"
            os.system(cmd)
            #print(f" xxxx cmd to remove TEMP_SNANA, \n {cmd} ")

        # finally, create subdir for each version
        for v in version_list :
            v_dir = f"{output_dir}/{v}"
            os.mkdir(v_dir)

        # load lists for version and path_version
        self.config_prep['n_version']         = len(version_list)
        self.config_prep['version_list']      = version_list
        self.config_prep['path_version_list'] = path_version_list

        logging.info("")

        # end fit_prep_VERSION

    def fit_validate_VERSION(self, opt, path, version):
        # Driver to select version-validaton based on input opt.
        validate=True ;   msg= ''
        if opt == 1 :
            validate,msg = self.fit_validate1_VERSION(path,version)
        if opt == 2 :
            validate,msg = self.fit_validate2_VERSION(path,version)

        return validate,msg
        # end fit_validate_VERSION

    def fit_validate1_VERSION(self, path, version):

        # validate based on README file in path.
        # Validation fails if README does not exist,
        # or if FAIL appears on first line of README.

        validate      = True  # default is validation success
        string_status = ""    # no string needed for success
        readme_file = f"{path}/{version}/{version}.README"

        # if no README file, it's a no-brainer failure
        if os.path.isfile(readme_file) is False :
            validate = False
            string_status = "Validate ERROR:  missing README"

        # check if first word in readme file is FAIL 
        # left by sim-submission.
        with open(readme_file,"r") as r :
            line = r.readline().rstrip("\n")
            if 'FAIL' in line :
                validate = False
                string_status = "Validate ERROR : 'FAIL' found in README"

        return validate, string_status
        # end fit_validate1_VERSION

    def fit_validate2_VERSION(self, path, version):

        # Strong validation method:
        # run short snana.exe job on input  version and create
        # YAML file; if NEVT_TOT=0, or YAML file is not produced,
        # return False. If NEVT_TOT > 0, return True
        # Also return comment string; SUCCESS for True,
        # and error msg for False.

        snana_dir       = self.config_yaml['args'].snana_dir
        output_dir      = self.config_prep['output_dir']
        cddir           = f"cd {output_dir}"
        key_nevt        = 'NEVT_TOT'
        nevt_proc       = 10  # process this many to validate
        validate        = True 

        textfile_prefix = f"{PREFIX_TEMP_SNANA}_{version}"
        log_file        = f"{textfile_prefix}.LOG"
        yaml_file       = f"{textfile_prefix}.YAML"

        program_snana  = util.get_SNANA_program_path(snana_dir, SNANA_SUBDIR_BIN, PROGRAM_SNANA)
        cmd_snana = f"{program_snana} NOFILE  "  
        cmd_snana += f"VERSION_PHOTOMETRY {version}  "
        cmd_snana += f"MXEVT_PROCESS {nevt_proc}  "
        cmd_snana += f"JOBSPLIT 1 1  "
        cmd_snana += f"TEXTFILE_PREFIX {textfile_prefix}  " \
                     f"SNTABLE_LIST '' " 

        os.system(f"{cddir} ; {cmd_snana} > {log_file} ")

        # read and parse yaml file
        YAML_FILE = f"{output_dir}/{yaml_file}"
        string_status = "Validate SUCCESS"  # default status

        if os.path.isfile(YAML_FILE) :
            snana_yaml = util.extract_yaml(YAML_FILE, None, None )
            nevt       = snana_yaml[key_nevt]
            if nevt == 0 :
                validate      = False
                string_status = f"Validate ERROR: NEVT=0"
        else:
            validate      = False
            string_status = f"Validate ERROR: cannot analyze with snana"

        return validate, string_status

        # end fit_validate2_VERSION

    def fit_prep_FITOPT(self) :

        # read/store list of FITOPT options, along with 'fitnums'
        # FITOPT000, FITOPT001, etc ... These fitnums are used 
        # to create file names.
        # If there is a lable in /LABEL/, strip it out and store it
        # in SUBMIT_INFO, FITOPT.README along with fitopt and fitnum,
        #
        # Jan 24 2021: refactor using prep_jobopt_list utility

        output_dir        = self.config_prep['output_dir']
        CONFIG            = self.config_yaml['CONFIG']
        args              = self.config_yaml['args']
        ignore_fitopt     = args.ignore_fitopt

        if ignore_fitopt: 
            # user option to ignore FITOPTs
            fitopt_rows = []
        else:
            # default: read FITOPT info
            KEYLIST       = [ FITOPT_STRING ]    # key under CONFIG
            fitopt_rows   = util.get_YAML_key_values(CONFIG,KEYLIST)

        # check for OPT_SNCID_LIST ... just store it here for later
        # Check multiple key-options
        opt_same_events = 0
        key_same_events = None
        for key in KEYLIST_FLAG_USE_SAME_EVENTS:
            if key in CONFIG :  
                opt_same_events = CONFIG[key]
                key_same_events = key
                if opt_same_events > 0 and args.nomerge:
                    msgerr = []
                    msgerr.append(f"nomerge option does not work " \
                                  f" with {key}")
                    self.log_assert(False,msgerr)
            
        # - - - - - -
        fitopt_dict = util.prep_jobopt_list(fitopt_rows,FITOPT_STRING,1,None)

        fitopt_arg_list   = fitopt_dict['jobopt_arg_list']
        fitopt_num_list   = fitopt_dict['jobopt_num_list']
        fitopt_label_list = fitopt_dict['jobopt_label_list']
        n_fitopt          = fitopt_dict['n_jobopt']

        # - - - - - - - - - 
        # update list for symbolic links to FITOPT000 [DEFAULT]
        link_FITOPT000_list = []
        for arg,num in zip(fitopt_arg_list,fitopt_num_list) :
            if self.is_sym_link(arg) :
                link_FITOPT000_list.append(num)

        # - - - - - - - -
        logging.info(f"  Found {n_fitopt-1} FITOPT variations.")
        logging.info(f"  link_FITOPT000_list: {link_FITOPT000_list}")
        logging.info('')
        self.config_prep['n_fitopt']            = n_fitopt
        self.config_prep['fitopt_num_list']     = fitopt_num_list
        self.config_prep['fitopt_arg_list']     = fitopt_arg_list
        self.config_prep['fitopt_label_list']   = fitopt_label_list
        self.config_prep['link_FITOPT000_list'] = link_FITOPT000_list
        self.config_prep['n_fitopt_link']       = len(link_FITOPT000_list)
        self.config_prep['opt_same_events']     = opt_same_events
        self.config_prep['key_same_events']     = key_same_events

        # end fit_prep_FITOPT

    def fit_prep_index_lists(self):

        # Construct 1D sparse lists of                   
        #   version   index iver    0 to n_job_tot 
        #   fitopt    index iopt    0 to n_job_tot 
        #   split-job index isplit  0 to n_job_tot 
        #                                                  
        # These 1D arrays can be used in 1D loops in range(0,n_job_tot)
        # instead of 3D for blocks.
        #
        # Notation warning: 
        #   n_job_tot is number of real jobs that are NOT sym links.
        #   n_fitopt  is total number of FITOPS that includes sym links
        #   n_fitopt_link is number of FITOPTs that are sym links
        #
        n_version        = self.config_prep['n_version']
        n_fitopt_tot     = self.config_prep['n_fitopt']  # all FITOPT
        n_fitopt_link    = self.config_prep['n_fitopt_link'] # links to FITOPT000
        version_list     = self.config_prep['version_list']
        fitopt_arg_list  = self.config_prep['fitopt_arg_list']
        n_core           = self.config_prep['n_core']
        opt_same_events  = self.config_prep['opt_same_events']
        do_dump = True

        # first figure out how many split jobs
        n_fitopt_tmp = n_fitopt_tot - n_fitopt_link # number of FITOPTs to process
        n_job_tmp    = n_version * n_fitopt_tmp  # N_job if no splitting
        n_job_split  = int(n_core/n_job_tmp)
        
        # - - - - - - -
        # check special cases to alter n_job_split

        # require at least 1 job
        if n_job_split == 0 : n_job_split = 1

        # Jun 18 2025: if only 1 FITOPT, set n_job_split=n_core so that each
        #  data version gets lots of cores (e.g., fitting many ELASTICC samples)
        if n_fitopt_tmp == 1: n_job_split = n_core

        # if waiting for FITOPT000, distribute over all cores to avoid
        # long wait for FITOPT000. But no more than 100 splits
        if opt_same_events > 0 :
            n_job_split = n_core
            if n_job_split > 100: n_job_split = 100

        # note that n_job_tot does NOT include symbolic links
        n_job_tot = n_job_split * n_job_tmp


        logging.info(f"  Prepare index lists:")
        logging.info(f"    Determine number of split jobs that are not sym links:")
        logging.info(f"    n_version x n_fitopt = {n_version} x {n_fitopt_tmp} "\
                     f"= {n_job_tmp}   # excludes sym links")
        logging.info(f"    n_job[tot,split] = {n_job_tot},{n_job_split}" \
                     f" for {n_core} cores   # excludes sym links" )
        logging.info("")

        # create sparse index lists that include sym links
        iver_list=[] ;  iopt_list=[];   isplit_list=[]
        size_sparse_list = 0

        # Loop over iopt (fitopt) first to ensure that all FITOPT000
        # are processed first ... matters when using OPT_SNCID_LIST.
        for iopt in range(0,n_fitopt_tot):
            for iver in range(0,n_version):
                for isplit in range(0,n_job_split):
                    iver_list.append(iver)
                    iopt_list.append(iopt)
                    isplit_list.append(isplit)
                    size_sparse_list += 1  # n_job(proc+links)

        self.config_prep['n_job_tot']     = n_job_tot  # excluded symLinks
        self.config_prep['n_done_tot']    = size_sparse_list # proc+links
        self.config_prep['n_job_split']   = n_job_split
        self.config_prep['iver_list']     = iver_list
        self.config_prep['iopt_list']     = iopt_list
        self.config_prep['isplit_list']   = isplit_list

        # store number of jobs that are simply symbolic links
        n_job_link = n_version * n_fitopt_link * n_job_split
        self.config_prep['n_job_link']    = n_job_link

        # Mar 2025; check to reorder lists to be more optimal when
        #           only subset of cores can run simultaneously
        self.reorder_index_list()

        # end fit_prep_index_lists

    def fit_prep_table_options(self):
        
        # check table options in &SNLCINP namelist or BayeSN config, and set
        # logical flag for each table format: TEXT, ROOT, NPZ.
        # In &SNLCINP, existance of ROOTFILE_OUT is a logical flag
        # to create an output ROOT file;
        # TEXT format is always output  for back-compatibility.
        #
        # Nov 18 2026: adapt to work for BayeSN-NPZ
        
        msgerr = []
        snlcinp     = self.config_prep['snlcinp']   # valid for SNANA and BayeSN !     
        script_dir  = self.config_prep['script_dir']
        args        = self.config_yaml['args']
    
        self.config_prep['use_table_format'] = [ False ] * NTABLE_FORMAT

        use_table_format = []
        found_required_fmt = False
        for key, fmt in zip(TABLE_INPKEY_LIST, TABLE_FORMAT_LIST):
            use = False
            if key:
                # note that BayeSN command-line input key has dashes, but SNANA doesn;t;
                # -> remove dashes so that keys can be compared for command-line or config.                
                key_nodash = key.replace('-','')
                if fmt == FORMAT_TEXT and FORCE_TEXTFILE_PREFIX:
                    use = True  

                if key_nodash in snlcinp :
                    use = True  # check for other defined format
                    if fmt in FORMAT_REQUIRE_LIST: found_required_fmt = True 

            use_table_format.append(use)
            logging.info(f"  Write {fmt:6s} output table : {use}   ({LCFIT_SUBCLASS} key = {key})")

        # - - - - - -
        if not found_required_fmt:
            sys.exit(f"\n ERROR: did not find a required output table format among {FORMAT_REQUIRE_LIST} \n" \
                     f"\t Add appropriate {LCFIT_SUBCLASS} key(s) (see few lines above) to {args.input_file}")
        # - - - - - - 

        # set primary table format in case both NPZ and TEXT are requested
        if use_table_format[ITABFMT_NPZ]:
            primary_table_format = FORMAT_NPZ  # NPZ has priority over TEXT
        elif use_table_format[ITABFMT_TEXT]:
            primary_table_format = FORMAT_TEXT

        # - - - - -
        self.config_prep['use_table_format']     = use_table_format
        self.config_prep['primary_table_format'] = primary_table_format
        
        # get list of tables in SNTABLE_LIST

        if LCFIT_SUBCLASS == LCFIT_SNANA:
            # SNANA tables include SNANA, FITRES, LCPLOT, OUTLIER,  ...
            sntable_string = snlcinp['sntable_list'] 
        else:
            # only one kind of table for non-SNANA fitters?
            sntable_string = SUFFIX_FITRES  # .xyz what about SYST ?

        sntable_list = sntable_string.split()

        logging.info(f"  SNTABLE_LIST = {sntable_list} ")

        if LCFIT_SUBCLASS == LCFIT_SNANA:
            self.check_options_SNANA_table()

        logging.info("")

        return
        # end fit_prep_table_options

    def check_options_SNANA_table(self):

        # Created Oct 2023
        # sanity checks for SNANA tables

        script_dir       = self.config_prep['script_dir']
        use_table_format = self.config_prep['use_table_format']

        msgerr = []
        # if appending variables to FITRES file, make sure that ROOT table is specified
        CONFIG    = self.config_yaml['CONFIG']
        key       = KEY_APPEND_TABLE_VARLIST
        if key in CONFIG :
            require = False
            if use_table_format[ITABFMT_ROOT]:
                require = True
            if not require:
                msgerr.append(f" {key} found in CONFIG input")
                msgerr.append(f" but could not find {FORMAT_ROOT}. ")
                self.log_assert(False,msgerr)
            
        # for LCFIT_SNANA
        # if APPEND_TABLE_TEXTFILE is defined, make sure that it exists
        # and that it has a full path.
        key = KEY_APPEND_TABLE_TEXTFILE
        if key in CONFIG :
            delim = None
            if ',' in CONFIG[key]: delim=','
            for text_file in CONFIG[key].split(delim):
                text_file = os.path.expandvars(text_file)
                msg = f"  Every output FITRES file will be appended with: \n"\
                      f"    {text_file} "
                logging.info(msg)

                if not os.path.isfile(text_file):
                    msgerr.append(f"{text_file} does not exist.")
                    msgerr.append(f"Check {key} argument under CONFIG block.")
                    self.log_assert(False,msgerr)

                if '/' not in text_file :
                    shutil.copy(text_file,script_dir)


        return
        # end check_options_SNANA_table

    def write_command_file(self,icpu,f):

        # For this icpu, write full set of LCFIT commands to
        # already-opened command file with pointer f. 
        # Function returns number of jobs for this cpu 

        # loop over version, fitopt
        n_job_tot        = self.config_prep['n_job_tot']  # does NOT include symlinks
        iver_list        = self.config_prep['iver_list']
        iopt_list        = self.config_prep['iopt_list']
        isplit_list      = self.config_prep['isplit_list']
        opt_same_events  = self.config_prep['opt_same_events']

        n_version        = self.config_prep['n_version']
        n_fitopt         = self.config_prep['n_fitopt']
        version_list     = self.config_prep['version_list']
        fitopt_arg_list  = self.config_prep['fitopt_arg_list']
        fitopt_num_list  = self.config_prep['fitopt_num_list']
        n_core           = self.config_prep['n_core']
        n_job_cpu        = 0

        n_job_local = 0 ;   n_job_real=0 

        for iver, iopt, isplit in zip(iver_list, iopt_list, isplit_list):

            index_dict = {
                'iver':iver, 'iopt':iopt, 'isplit':isplit, 'icpu':icpu
            }  
            n_job_local += 1

            # Dec 16 2026: always skip sym links, even for opt_same_events > 0.
            #   Running a real job for a sym-link FITOPT passes the bare
            #   arg 'FITOPT000' to snlc_fit (ABORT on un-used command-line arg),
            #   and the job writes its LOG through the symlink to the FITOPT000 LOG.
            #   The sym-link .DONE files already count as done for the merge.
            if self.is_sym_link(fitopt_arg_list[iopt]) : 
                continue

            n_job_real += 1  # use this to skip links

            if ( (n_job_real-1) % n_core ) == icpu :

                n_job_cpu += 1

                job_info_fit   = self.prep_JOB_INFO_lcfit(index_dict)
                util.write_job_info(f, job_info_fit, icpu)

                job_info_merge = \
                    self.prep_JOB_INFO_merge(icpu,n_job_real,False) 
                util.write_jobmerge_info(f, job_info_merge, icpu)

        # - - - - 

        if n_job_real != n_job_tot :
            msgerr = []
            msgerr.append(f"Expected {n_job_tot} total jobs;")
            msgerr.append(f"but found {n_job_local} jobs.")
            self.log_assert(False,msgerr)

        return n_job_cpu

        # end write_command_file

    def reorder_index_list(self):

        # Created Mar 27 2025
        # Called for event-sync to FITOPT000 
        # re-order lists (data version, FITIOT, split) to run more efficiently
        # when only a small subset of slurm jobs run at any given time.
        # The goal is to run each data version on only a few cores to ensure
        # that they finish if cluster does not run all NCORE core simultaneously.

        opt_same_events   = self.config_prep['opt_same_events']
        if opt_same_events <= 0 : return

        n_core           = self.config_prep['n_core']
        n_version        = self.config_prep['n_version']
        n_fitopt         = self.config_prep['n_fitopt']  # all FITOPT

        # default logic is n_core_per_version = n_core, but here we
        # allocate only a few cores per version
        n_core_per_version = max(int(n_core/n_version),1)
        n_core_use         = n_core_per_version * n_version

        # Dec 2026: sym links are not real jobs (see write_command_file),
        # so exclude them from n_job_tot but include them in n_done_tot
        n_fitopt_link       = self.config_prep['n_fitopt_link']
        n_job_split         = n_core_per_version
        n_job_tot           = n_job_split * n_version * (n_fitopt - n_fitopt_link)
        n_done_tot          = n_job_split * n_version * n_fitopt
        iver_list_reorder   = [] 
        iopt_list_reorder   = []
        isplit_list_reorder = []

        logging.info(f"  Re-order index lists to optimize subset of cores running simultaneously.")
        logging.info(f"    allocate {n_core_per_version} cores per version -> " \
                     f"use {n_core_use} of {n_core} requested cores.")
        logging.info(f"    Update n_job[tot,split] --> {n_job_tot},{n_job_split} for {n_core_use} cores.")
        logging.info('')

        for iopt in range(0,n_fitopt):
            for iver in range(0,n_version):
                for isplit in range(0,n_job_split):
                    iver_list_reorder.append(iver)
                    iopt_list_reorder.append(iopt)
                    isplit_list_reorder.append(isplit)

        dump = False
        if dump:
            print(f"\n xxx -------------------------------------")
            print(f" xxx n_core = {n_core}   n_version={n_version}")
            print(f" xxx iver_list -> \n{iver_list_reorder}")
            print(f" xxx iopt_list -> \n{iopt_list_reorder}")
            print(f" xxx ispl_list -> \n{isplit_list_reorder}")  

        # ---- reload globals ----

        self.config_prep['iver_list']     = iver_list_reorder
        self.config_prep['iopt_list']     = iopt_list_reorder
        self.config_prep['isplit_list']   = isplit_list_reorder

        self.config_prep['n_core']        = n_core_use
        self.config_prep['n_job_tot']     = n_job_tot 
        self.config_prep['n_done_tot']    = n_done_tot
        self.config_prep['n_job_split']   = n_job_split
        self.config_prep['n_job_link']    = n_version * n_fitopt_link * n_job_split

        #sys.exit(f"\n xxx DEBUG BYE BYE xxx ")

        return 

        # end reorder_index_list

    def is_sym_link(self,fitopt_arg):
        # for input fitopt argument, return True if it means
        # symbolic link to FITOPT000.
        if fitopt_arg == f"{FITOPT_STRING}000"    : return True
        if fitopt_arg == 'DEFAULT'                : return True
        return False

    def prep_JOB_INFO_lcfit(self,index_dict):
        # Return JOB_INFO dictionary with 
        #   cd job_dir
        #   program arg_list  > log_file
        #   touch TMP_[xxx].DONE
        #
        # Inputs
        #   index_dict = dictionary of indices for this job
        #
        # May 13 2021: fix bug setting NOREJECT and OPT_SNCID_LIST option

        # strip off indices from input dictionary
        iver   = index_dict['iver']  # version index for data or sim
        iopt   = index_dict['iopt']  # FITOPT index
        isplit = index_dict['isplit']+1  # fortran like index for file names
        icpu   = index_dict['icpu']      # cpu index

        CONFIG        = self.config_yaml['CONFIG']
        args          = self.config_yaml['args']
        input_file    = args.input_file 
        kill_on_fail  = args.kill_on_fail
        check_abort   = args.check_abort
        program       = self.config_prep['program']
        output_dir    = self.config_prep['output_dir']
        script_dir    = self.config_prep['script_dir']
        version       = self.config_prep['version_list'][iver]
        fitopt_arg    = self.config_prep['fitopt_arg_list'][iopt]
        fitopt_num    = self.config_prep['fitopt_num_list'][iopt]
        fitopt_label  = self.config_prep['fitopt_label_list'][iopt]
        #fitopt_global = CONFIG.setdefault('FITOPT_GLOBAL',None)
        fitopt_global = self.get_fitopt_global(version)

        # Aug 28 2024: check FITOPT that is actually a different program name,
        #              such as an older code version; e.g., 
        #    FITOPT:
        #    - /v11_04e/  JOBNAME  /products/SNANA_v11_04e/bin/snlc_fit.exe
        #
        if 'JOBNAME' in fitopt_arg:
            program = os.path.expandvars(fitopt_arg.split()[1])
            fitopt_arg = ''
            
        use_table_format = self.config_prep['use_table_format']
        n_job_split   = self.config_prep['n_job_split']
        split_num     = f"SPLIT{isplit:03d}"
        prefix        = f"{version}_{fitopt_num}_{split_num}"
        done_file     = f"{prefix}.DONE"
        log_file      = f"{prefix}.LOG"
        yaml_file     = f"{prefix}.YAML"
        arg_list      = []
        JOB_INFO      = {}

        JOB_INFO['job_dir']     = script_dir  # where to run job
        JOB_INFO['program']     = program
        JOB_INFO['input_file']  = input_file
        JOB_INFO['log_file']    = log_file
        JOB_INFO['done_file']   = done_file
        JOB_INFO['all_done_file'] = f"{output_dir}/{DEFAULT_DONE_FILE}"
        JOB_INFO['kill_on_fail']  = kill_on_fail
        JOB_INFO['check_abort']   = check_abort

        # set command line arguments

        key = KEY_SUBCLASS_DICT['version_photometry'][LCFIT_SUBCLASS]
        arg_list.append(f"  {key} {version}")

        key = KEY_SUBCLASS_DICT['jobsplit'][LCFIT_SUBCLASS]
        arg_list.append(f"  {key} {isplit} {n_job_split}")
            
        # check fast option to prescale sims by 10 (data never pre-scaled)
        if args.prescale > 1 :
            key = KEY_SUBCLASS_DICT['sim_prescale'][LCFIT_SUBCLASS]
            arg_list.append(f"  {key} {args.prescale}")
            
        if args.require_docana :
            arg_list.append(f"  REQUIRE_DOCANA 1")

        # tack on outFile for each table format. For TEXT and NPZ, do NOT
        # include suffix in TEXTFILE_PREFIX [NPZFILE_PREFIX] argument
        
        for itab in range(0,NTABLE_FORMAT) :
            if use_table_format[itab] :
                key    = TABLE_INPKEY_LIST[itab] 
                fmt    = TABLE_FORMAT_LIST[itab]

                if not key: continue  # skip unavailable format
                                
                arg    = f"{key:<16} {prefix}"
                no_suffix = fmt == TABLE_FORMAT_LIST[ITABFMT_TEXT] or fmt == TABLE_FORMAT_LIST[ITABFMT_NPZ]
                add_suffix = not no_suffix
                if add_suffix:
                    arg += f".{fmt}"  # format is suffix
                arg_list.append(f"  {arg}")

        
        # user-define FITOPT options. 
        if fitopt_global is not None:
            arg_list.append(f"  {fitopt_global}")

            
        arg_list.append(f"{fitopt_arg}")

        # Jan 8, 2021: option to use CID list from FITOPT000
        opt_same_events = self.config_prep['opt_same_events']

        if args.check_abort: 
            arg_list.append("MXEVT_CUTS 1")
            opt_same_events = 0  # disable event-sync feature

        if fitopt_label is None:
            NOREJECT = None
        else:
            NOREJECT = FITOPT_STRING_NOREJECT in fitopt_label

        # for sync-event feature, each FITOPT must wait for FITOPT000
        # to get its cid list.
        if iopt > 0 and opt_same_events > 0  and NOREJECT is False :
            argdict_same_sncid = self.config_prep['argdict_same_sncid']
            arg_opt   = argdict_same_sncid['arg_opt']             # KEY OPT
            arg_file  = argdict_same_sncid['arg_file_list'][iver] # KEY FILE
            wait_file = arg_file.split()[1]  # just the FILE name
            arg_list.append(f"{arg_file}")
            arg_list.append(f"{arg_opt}")
            JOB_INFO['wait_file']     = wait_file
            JOB_INFO['kill_on_fail']  = True
            args.kill_on_fail         = True   # avoid infinite wait on FITOPT000 failure

        # - - - 
        JOB_INFO['arg_list']   = arg_list

        # - - - - - - - - 
        # On FITOPT000, check to create sym links from other FITOPTs
        # The sym links are created AFTER FITOPT000 finishes to 
        # ensure time-ordered file creation for merge process.
        link_FITOPT000_list = self.config_prep['link_FITOPT000_list']
        n_link              = len(link_FITOPT000_list)
        if iopt == 0 and n_link > 0 :
            sym_link_dict = { 
                'version':version, 'prefix_file':prefix, 
                'fitopt_num':fitopt_num }
            JOB_INFO['sym_link_list'] = self.get_sym_link_list(sym_link_dict)
        # - - - - - - - - 
            
        return JOB_INFO

        # end prep_JOB_INFO_lcfit

    def get_fitopt_global(self,version):
        # Created Aug 29 2024
        # Return fitopt_global st
        CONFIG        = self.config_yaml['CONFIG']
        key_fitopt_pairs = [(key,value) for key,value in \
                            CONFIG.items() if key.startswith("FITOPT_GLOBAL")]

        if len(key_fitopt_pairs) == 0:
            fitopt_global = None
        else:
            fitopt_global = ''            
            for key, fitopt  in key_fitopt_pairs:       
                version_pattern = util.extract_arg(key)
                if version_pattern == '' or version_pattern in version:
                    fitopt_global += f"{fitopt}  "

        LDMP = False
        if LDMP:
            print(f" xxx ------------------------------------------- ")
            print(f" xxx get_fitopt_global DUMP for version = {version} :")
            print(f" xxx key_fitopt_pairs = \n{key_fitopt_pairs}")        
            print(f" xxx fitopt_global = \n{fitopt_global}")
                
        
        return fitopt_global
        # end get_fitopt_global
        
    def get_sym_link_list(self,sym_link_dict):
        # prepare commands for symbolic links from FITOPTnnn to FITOPT000,
        # where nnn > 0
        # This function is called when user input includes example such as
        # FITOPT:
        #  - bla bla
        #  - bla2 bla2
        #  - FITOPT000  
        # Here the sym link commands are created for DONE, LOG, YAML 
        # outputs, and for FITOP003 -> FITOPT000

        link_FITOPT000_list = self.config_prep['link_FITOPT000_list']
        version             = sym_link_dict['version']
        fitopt_num          = sym_link_dict['fitopt_num']
        prefix_file         = sym_link_dict['prefix_file']
        suffix_link_list    = [ 'LOG ', 'DONE', 'YAML' ]
        sym_link_list   = []  # init return arg list

        for fitopt_link in link_FITOPT000_list : # e.g., FITOPT003
            prefix_link  = prefix_file.replace(fitopt_num,fitopt_link)
            for suffix in suffix_link_list :
                orig_file   = f"{prefix_file}.{suffix}" # with FITOPT000
                link_file   = f"{prefix_link}.{suffix}" # with FITOPTnnn
                sym_link    = f"ln -s {orig_file} {link_file}"
                sym_link_list.append(sym_link)

        return sym_link_list
        # end get_sym_link_list


    def append_info_file(self,f):

        # Create SUBMIT.INFO file for merge task and also for
        # downstream scripts.

        CONFIG               = self.config_yaml['CONFIG']
        n_job_link           = self.config_prep['n_job_link']
        output_dir           = self.config_prep['output_dir']
        n_fitopt             = self.config_prep['n_fitopt']
        version_list         = self.config_prep['version_list']
        fitopt_arg_list      = self.config_prep['fitopt_arg_list']
        fitopt_num_list      = self.config_prep['fitopt_num_list']
        fitopt_label_list    = self.config_prep['fitopt_label_list']
        link_FITOPT000_list  = self.config_prep['link_FITOPT000_list']
        use_table_format     = self.config_prep['use_table_format']
        ignore_fitopt        = self.config_yaml['args'].ignore_fitopt
        private_data_path    = self.config_prep['private_data_path']
        opt_same_events      = self.config_prep['opt_same_events']
        key_same_events      = self.config_prep['key_same_events']
        primary_table_format = self.config_prep['primary_table_format']
        
        f.write(f"\n# Fit info\n")
        f.write(f"N_JOB_LINK:            {n_job_link}   " \
                f"# Njob with link to FITOPT000\n")
        f.write(f"JOBFILE_WILDCARD:    '*SPLIT*' \n")
        f.write(f"TABLE_FORMAT_LIST:     {TABLE_FORMAT_LIST} \n")
        f.write(f"USE_TABLE_FORMAT:      {use_table_format} \n")
        f.write(f"PRIMARY_TABLE_FORMAT:  {primary_table_format} \n")
        f.write(f"IGNORE_FITOPT:         {ignore_fitopt}\n")
        f.write(f"PRIVATE_DATA_PATH:     {private_data_path} \n")
        f.write(f"{key_same_events}:     {opt_same_events}   " \
                "# >0 -> FITOPT>0 uses events from FITOPT000\n")

        key_misc_list = [ KEY_APPEND_TABLE_VARLIST, KEY_APPEND_TABLE_TEXTFILE]
        for key in key_misc_list :
            key_yaml = key + ':'
            if key in CONFIG :
                f.write(f"{key_yaml:<22}  {CONFIG[key]} \n")

        f.write("\n")
        f.write("VERSION_LIST: \n")
        for v in version_list :
            f.write(f"  - {v}\n")

        f.write("\n")
        f.write(f"FITOPT_LIST: \n")
        row = [ 0 ] * 3
        for i in range(0,n_fitopt):
            num   = fitopt_num_list[i]
            label = fitopt_label_list[i] 
            arg   = fitopt_arg_list[i]
            row[COLNUM_FITOPT_NUM]   =  num
            row[COLNUM_FITOPT_LABEL] =  label
            row[COLNUM_FITOPT_ARG]   =  arg
            #row   = [ num, label, arg ]
            f.write(f"  - {row} \n")
        f.write("\n")

        f.write(f"LINK_FITOPT000_LIST: {link_FITOPT000_list}\n")
        f.write("\n")

        # end  append_info_file

    def create_merge_table(self,f):

        # Required element of submit process. Before submitting jobs,
        # create initial merge file with all WAIT states.
        # This file is read and updated frequently by merge
        # process invoked by -m argument to submit_batch_jobs.sh
        # A locally defined MERGE_INFO structure is passed to 
        # a generic write_MERGE_INFO function to create MERGE.LOG/
        # Uses YAML format, and for human-readability there is a 
        # one line commented header before each YAML table.

        n_version       = self.config_prep['n_version']        
        version_list    = self.config_prep['version_list']
        output_dir      = self.config_prep['output_dir']
        fitopt_num_list = self.config_prep['fitopt_num_list']
        n_job_split     = self.config_prep['n_job_split']

        # create only MERGE table ... no need for SPLIT table
        header_line_merge = \
            " STATE   VERSION  FITOPT  " \
            "NEVT_ALL  NEVT_LC_CUTS NEVT_FIT_CUTS  CPU"

        INFO_MERGE = { 
            'primary_key' : TABLE_MERGE, 'header_line' : header_line_merge,
            'row_list'    : []   }

        STATE = SUBMIT_STATE_WAIT # all start in WAIT state
        for version in version_list :
            for num in fitopt_num_list :
                # define ROW here is fragile in case columns are changed
                ROW_MERGE = [ STATE, version, num, 0, 0, 0, 0.0 ]
                INFO_MERGE['row_list'].append(ROW_MERGE)  
        util.write_merge_file(f, INFO_MERGE, [] ) 

        # end create_merge_file

    def merge_config_prep(self,output_dir):

        self.fit_prep_subclass()  # Feb 15 2024

        # fit-specific settings to config_prep that are needed later.
        submit_info_yaml = self.config_prep['submit_info_yaml'] 

        # restore list of possible table formats for this subclass (Oct 2023)
        global TABLE_FORMAT_LIST, NTABLE_FORMAT
        TABLE_FORMAT_LIST = submit_info_yaml['TABLE_FORMAT_LIST']
        NTABLE_FORMAT     = len(TABLE_FORMAT_LIST)

        ## self.config_prep['output_dir']   = output_dir 

        # end merge_config_prep

    def merge_update_state(self, MERGE_INFO_CONTENTS):

        # read MERGE.LOG, check LOG & DONE files.
        # Return update row list MERGE tables.
        # To continuously update statistics during RUN state,
        # n_state_change is always set > 0 if in RUN state,
        # even if there is not STATE change.

        MERGE_LAST          = self.config_yaml['args'].MERGE_LAST
        submit_info_yaml    = self.config_prep['submit_info_yaml']
        snana_version       = self.config_prep['snana_version']
        script_dir          = submit_info_yaml['SCRIPT_DIR']
        n_job_split         = submit_info_yaml['N_JOB_SPLIT']
        link_FITOPT000_list = submit_info_yaml['LINK_FITOPT000_LIST']
        COLNUM_STATE   = COLNUM_LCFIT_MERGE_STATE 
        COLNUM_VERS    = COLNUM_LCFIT_MERGE_VERSION 
        COLNUM_FITOPT  = COLNUM_LCFIT_MERGE_FITOPT
        COLNUM_NEVT0   = COLNUM_LCFIT_MERGE_NEVT_ALL 
        COLNUM_NEVT1   = COLNUM_LCFIT_MERGE_NEVT_LC_CUTS
        COLNUM_NEVT2   = COLNUM_LCFIT_MERGE_NEVT_LCFIT_CUTS
        COLNUM_CPU     = COLNUM_LCFIT_MERGE_CPU
        
        key_tot, key_tot_sum, key_list = \
                self.keynames_for_job_stats('NEVT_TOT')

        # Beware that this fails for reading snlc_fit.exe from restored git clone
        KEY_YAML = 'NEVT_LC_CUTS' # how to change this for older SNANA versions?
        key_snana, key_snana_sum, key_snana_list = \
                self.keynames_for_job_stats(KEY_YAML)
        
        key_lcfit, key_lcfit_sum, key_lcfit_list = \
                self.keynames_for_job_stats('NEVT_LCFIT_CUTS')
        key_cpu, key_cpu_sum, key_cpu_list = \
                self.keynames_for_job_stats('CPU_MINUTES')
        key_list  = [ key_tot, key_snana, key_lcfit, key_cpu ]

        row_list_merge   = MERGE_INFO_CONTENTS[TABLE_MERGE]

        # init outputs of function
        n_state_change     = 0
        row_list_merge_new = []

        if MERGE_LAST:
            nmax_state_change = 9999999
        else:
            nmax_state_change = NMAX_STATE_CHANGE

        #  - - - - -
        irow = 0
        version_last  = "bla"
        Finished_last = False
 
        for row in row_list_merge :
            row_list_merge_new.append(row) # default output is same as input

            # strip off row info
            STATE       = row[COLNUM_STATE]
            version     = row[COLNUM_VERS]
            fitopt_num  = row[COLNUM_FITOPT]
            search_wildcard = f"{version}_{fitopt_num}_SPLIT*"

            # check if DONE or FAIL ; i.e., if Finished
            Finished = (STATE == SUBMIT_STATE_DONE) or \
                       (STATE == SUBMIT_STATE_FAIL)

            do_check_state = (not Finished  and n_state_change < nmax_state_change)

            # avoid checking FITOPT files that have no chance when last
            # FITOPT didn't finish. Make sure to check again when version updates.
            if version == version_last and not Finished_last and not MERGE_LAST:
                do_check_state = False

            # - - - - - - - - - - - -  -
            if do_check_state :
                NEW_STATE = STATE

                # get list of LOG, DONE, and YAML files 
                log_list, done_list, yaml_list = \
                    util.get_file_lists_wildcard(script_dir,search_wildcard)

                # careful to sum only the files that are NOT None
                NLOG   = sum(x is not None for x in log_list)  
                NDONE  = sum(x is not None for x in done_list)  
                NYAML  = sum(x is not None for x in yaml_list)  

                if NLOG > 0:
                    NEW_STATE = SUBMIT_STATE_RUN
                if NDONE == n_job_split :
                    NEW_STATE = SUBMIT_STATE_DONE
                    
                    job_stats = self.get_job_stats(script_dir, 
                                                   log_list, yaml_list, key_list)
                    # check for failures in snlc_fit jobs.
                    nfail = job_stats['nfail']
                    if nfail > 0 :  NEW_STATE = SUBMIT_STATE_FAIL
                
                    row[COLNUM_STATE]  = NEW_STATE
                    row[COLNUM_NEVT0]  = job_stats[key_tot_sum]
                    row[COLNUM_NEVT1]  = job_stats[key_snana_sum]
                    row[COLNUM_NEVT2]  = job_stats[key_lcfit_sum]
                    row[COLNUM_CPU]    = job_stats[key_cpu_sum]

                    if fitopt_num in link_FITOPT000_list :
                        row[COLNUM_CPU] = 0.0 # zero CPU for sym links

                    row_list_merge_new[irow] = row  # update new row
                    n_state_change += 1             # assume nevt changes

            irow += 1
            version_last  = version
            Finished_last = Finished

        # - - - - - - - 
        # first return arg (row_split) is null since there is 
        # no need for a SPLIT table
        row_list_dict = {
            'row_split_list' : [],
            'row_merge_list' : row_list_merge_new,
            'row_extra_list' : []
        }
        return row_list_dict, n_state_change

        # end merge_update_state

    def task_progress_status(self, MERGE_INFO_CONTENTS): 

        # Created Nov 2026
        #
        # Here a TASK refers to a single row in MERGE.LOG, which consists of multiple SPLIT jobs.
        #
        # WARNING: this method interogates stdout from snlc_fit, which can be fragile.
        # 
        
        # proceed only for SNANA fitting code ... maybe later for BayeSN ?

        if LCFIT_SUBCLASS != LCFIT_SNANA: return
    
        submit_info_yaml   = self.config_prep['submit_info_yaml']
        output_dir         = self.config_prep['output_dir']
        task_progress_log  = self.config_prep['task_progress_log']
        base_task_progress_log = os.path.basename(task_progress_log)


        script_dir         = submit_info_yaml['SCRIPT_DIR']
        n_job_split        = submit_info_yaml['N_JOB_SPLIT']  # n_split per task
        n_job_tot          = submit_info_yaml['N_JOB_TOT']    # total number of expected split jobs

        TASK_LIST          = MERGE_INFO_CONTENTS[TABLE_MERGE]
        n_task             = len(TASK_LIST)


        #word_match = 'Open' # for testing on jobs too short to have 'remain' update
        word_match = 'remain'  # nominal check
            
        # count number of rows in MERGE_INFO_CONTENTS and how many are DONE 
        n_task_tot      = 0
        n_task_done     = 0
        n_job_wait_tot  = 0
        REMAIN_LOG_DICT = {}
        t_remain_list_all   = []

        for row  in TASK_LIST:
            state       = row[COLNUM_LCFIT_MERGE_STATE]
            version     = row[COLNUM_LCFIT_MERGE_VERSION]
            fitopt_num  = row[COLNUM_LCFIT_MERGE_FITOPT]  # e.g., FITOPT001
            n_job_wait  = 0
            n_task_tot += 1
            if state == SUBMIT_STATE_DONE: 
                n_task_done += 1
            else:
                prefix        = f"{version}_{fitopt_num}"
                wildcard_log  = f"{script_dir}/{prefix}*.LOG"
 
                log_list, line_list = util.last_lineMatch_list(wildcard_log, word_match)
                done_list = [ s.split('.LOG')[0] + '.DONE' for s in log_list ]

                n_job_wait      = n_job_split - len(log_list)
                n_job_wait_tot += n_job_wait

                # keep list of remaining time per log file
                t_remain_list   = []
                for line in line_list:
                    if line:
                        t_remain = self.parse_time_remaining(line)                        
                    else: 
                        t_remain = -9  # no "remain" values in log file

                    t_remain_list.append(t_remain)
                    t_remain_list_all.append(t_remain)

                REMAIN_LOG_DICT[prefix] = (log_list, line_list, n_job_wait, t_remain_list )
        # - - - - - -
        if len(t_remain_list_all) > 0:
            t_remain_max = max(t_remain_list_all)
        else:
            t_remain_max = 0

        t_now = time.strftime("%Y-%m-%d  %H:%M:%S")
        #now = datetime.now()
        #str_now = now.strftime("%Y-%m-%d %H:%M:%S")

        with open(task_progress_log,"wt") as t:
            t.write(f"LOCAL_TIME:    {t_now} \n")
            t.write(f"NTASK_TOT:     {n_task_tot:3d}    " \
                    f"# number of rows in MERGE.LOG\n")
            t.write(f"NTASK_DONE:    {n_task_done:3d}    " \
                    f"# number of MERGE.LOG rows labelled DONE\n")
            t.write(f"TMAX_REMAIN: {t_remain_max:6.1f}   " \
                    f"# estimated max remaining time (minutes) among SPLIT-jobs runnng now.\n")
            t.write(f"NJOB_WAIT_TOT:  {n_job_wait_tot:3d}   " \
                    f"# total number of SPLIT-jobs that have NOT yet started \n")

            for prefix, info in REMAIN_LOG_DICT.items():
                log_list      = info[0]
                line_list     = info[1]
                n_job_wait    = info[2]
                t_remain_list = info[3]
                t.write(f"\n{prefix}:\n")
                for log, line, t_remain in zip(log_list, line_list, t_remain_list):
                    # strip off the SPLIT part of LOG file name
                    log   = os.path.basename(log).split('.LOG')[0]
                    split = log.split(prefix+'_')[1]
                    if abs(t_remain) <= 0.001 : line = 'DONE'
                    if t_remain <= -9         : line = 'Did not find remaining time estimate in stdout.'

                    t.write(f"  {split}:  {line} \n")
                t.write(f"  N_JOB_WAIT:   {n_job_wait}   # number of split-jobs not yet started\n")
        # - - - -
        return

    def parse_time_remaining(self,line):
        # Created Nov 2026
        # parse time remaining from stdout line extracted from snlc_fit
        wdlist            = line.split()
        index_str_remain  = next((i for i, s in enumerate(wdlist) if "remain" in s), -1)
        index_time_remain = index_str_remain - 2  # beware fragile !!!

        try:
            t_remain = float(wdlist[index_time_remain])  # minutes
        except:
            logging.info(f"WARNING: unable to parse t_remain value from line = {line}; set to -9.")
            t_remain = -9

        return t_remain

    def merge_job_wrapup(self, irow, MERGE_INFO_CONTENTS):

        # irow is the row to wrapup in MERGE_INFO_CONTENTS
        # One row corresonds to one VERSION and one FITOPT;
        # combine the SPLIT output tables into one merged table file.
        # Merge separately for each table format; ROOT, TEXT ...
        # Also check for symLink option to replace table-merge
        # with sym link to FITOPT000.
        # Oct 7 2026: check for SYST files from BayeSN

        # init name of merged table file for each format
        self.config_prep['merge_table_file_list'] = [''] * NTABLE_FORMAT

        row         = MERGE_INFO_CONTENTS[TABLE_MERGE][irow]
        state       = row[COLNUM_LCFIT_MERGE_STATE]
        version     = row[COLNUM_LCFIT_MERGE_VERSION]
        fitopt_num  = row[COLNUM_LCFIT_MERGE_FITOPT]  # e.g., FITOPT001
        nevt_expect_cuts = row[COLNUM_LCFIT_MERGE_NEVT_LCFIT_CUTS] 
        nevt_expect_all  = row[COLNUM_LCFIT_MERGE_NEVT_ALL]        

        submit_info_yaml = self.config_prep['submit_info_yaml']
        n_job_split      = submit_info_yaml['N_JOB_SPLIT']
        script_dir       = submit_info_yaml['SCRIPT_DIR']
        use_table_format = submit_info_yaml['USE_TABLE_FORMAT']
        msgerr           = []

        version_fitopt = f"{version}_{fitopt_num}"

        # start with idiot check to make sure that state is DONE.
        if state != SUBMIT_STATE_DONE :
            msgerr.append(f"Unexpected STATE = {state}; " \
                          f"expected {SUBMIT_STATE_DONE} state.")
            msgerr.append(f"Check {version_fitopt} files.")
            self.log_assert(False,msgerr)

        logging.info(f" Begin table merge for {version_fitopt} ")

        # check for sym link first
        if self.create_sym_link_tables(version,fitopt_num) :
            return

        # - - - - -
        # make sure we have correct number of files to merge
        for ifmt in range(0,NTABLE_FORMAT):

            if not use_table_format[ifmt]: continue

            suffix         =  self.get_table_file_suffix(SUFFIX_FITRES, ifmt )
            f_wildcard     =  f"{script_dir}/{version_fitopt}*{suffix}"

            if not APPEND_TABLE_TEXT_SUFFIX and ifmt == ITABFMT_TEXT:
                fmt          =  TABLE_FORMAT_LIST[ifmt]
                f_wildcard += f".{fmt}"  # legacy: add .TEXT for snlc_fit output table

            util.check_file_count(n_job_split, f_wildcard )

        # - - - - -
        # create dictionary to pass to merge_table_XXX functions below.
        version_fitopt_dict = {
            'version'             : version,
            'fitopt'              : fitopt_num,
            'version_fitopt'      : version_fitopt,
            f'nevt_expect_{SUFFIX_SNANA}'  : nevt_expect_all,
            f'nevt_expect_{SUFFIX_FITRES}' : nevt_expect_cuts
        }

        # - - - - -
        # merge strategy is to merge split files into temp files 
        # named MERGE_{version_fitopt}.{suffix}; in case of abort,
        # these temp files remain. After NEVT validation,
        # each temp file is moved to {version}/{fitopt}.{suffix}

        if use_table_format[ITABFMT_ROOT] :
            self.merge_table_ROOT(version_fitopt_dict) # all table inside 1 root file
        
        for table_name in TABLE_NAME_LIST :
            if use_table_format[ITABFMT_TEXT] :
                self.merge_table_TEXT(table_name, version_fitopt_dict) # separate TEXT file per table

            if use_table_format[ITABFMT_NPZ] :
                self.merge_table_NPZ(table_name, version_fitopt_dict) # separate NPZ file per table 

        # - - - - -
        # move MERGE files, and remove 'MERGE_' prefix
        self.move_merge_table_files(version_fitopt_dict)

        # Nov 15 2022
        # compress this version_fitopt (inside SPLIT_JOBS) now
        # to reduce file count for big jobs such as 50 sims, each with 20 systematics.
        n_job_split  = submit_info_yaml['N_JOB_SPLIT']
        n_job_link   = submit_info_yaml['N_JOB_LINK']
        do_compress = n_job_split > 2  and n_job_link == 0

        if do_compress :
            suffix_tar_list = self.get_suffix_tar_list_lcfit()
            logging.info(f"  Compress {version_fitopt} for {suffix_tar_list}")
            for suffix in suffix_tar_list :
                wildcard = f"{version_fitopt}*SPLIT*.{suffix}"
                tar_file = f"{version_fitopt}_SPLITALL_{suffix}.tar"
                util.compress_files(+1, script_dir, wildcard, tar_file, "" )    
 
        logging.info("")

        if irow == 11111111:
            sys.exit(f"\n\t xxxxx DEBUG EXIT from fit wrapup ... xxxx ")

        return

        # end merge_job_wrapup 

    def get_table_file_suffix(self, table_name, ifmt ):
        # Created Nov 20 2026
        # INPUTS:
        #    table_name = SNANA or FITRES or LCPLOT etc ...
        #    ifmt       = format index (TEXT, ROOT, NPZ ...)

        fmt   =  TABLE_FORMAT_LIST[ifmt]
        if ifmt == ITABFMT_TEXT or ifmt == ITABFMT_NPZ :
            suffix = f"{table_name}.{fmt}"  # separate file per table 

            if not APPEND_TABLE_TEXT_SUFFIX:
                if ifmt == ITABFMT_TEXT : 
                    suffix = table_name  # legacy text-file name has no .TEXT extension

        else:
            suffix = fmt  # e.g., ROOT filt has all tables in one file

        return suffix

    def get_suffix_tar_list_lcfit(self):

        submit_info_yaml      = self.config_prep['submit_info_yaml']
        use_table_format      = submit_info_yaml['USE_TABLE_FORMAT']

        suffix_tar_list = JOB_SUFFIX_TAR_LIST.copy()
        for use, suffix in zip(use_table_format,TABLE_FORMAT_LIST):
            if use:
                suffix_tar_list.append(suffix)

        return suffix_tar_list
        # end get_suffix_tar_list_lcfit

    def create_sym_link_tables(self, version, fitopt_num):

        # if this fitopt_num (e.g., FITOPT003) is on list of sym links,
        # create sym link for each merged table expected to appear 
        # in ../version.
        # Function returns true of sym links are create; false otherwise.

        output_dir       = self.config_prep['output_dir']
        submit_info_yaml = self.config_prep['submit_info_yaml']

        use_table_format    = submit_info_yaml['USE_TABLE_FORMAT']
        link_FITOPT000_list = submit_info_yaml['LINK_FITOPT000_LIST']
        cdv                 = f"cd {output_dir}/{version}"
        create_links        = False  # init return function arg

        if fitopt_num in link_FITOPT000_list :
            fitopt_ref = f"{FITOPT_STRING}000"
            cmd_link_all = ''

            for ifmt in range(0,NTABLE_FORMAT):
                if not use_table_format[ifmt] : continue
                suf = self.get_table_file_suffix(SUFFIX_FITRES,ifmt)
                if ifmt != ITABFMT_NPZ: suf += '.gz'  # no gzip for NPZ
                cmd_link = f"ln -s {fitopt_ref}.{suf} {fitopt_num}.{suf} ; "
                cmd_link_all += cmd_link
                logging.info(f"   create sym-link to {fitopt_ref}.{suf}")

            cmd = f"{cdv} ; {cmd_link_all}"
            create_links = True
            os.system(cmd)
        
        return create_links
        # end create_sym_link_tables


    def merge_table_NPZ(self, table_name, version_fitopt_dict):

        # Created Nov 20 2026 avec Claude
        # Analog of merge_table_TEXT, but for NPZ table format.

        # Input table_name is 'FITRES', 'SNANA', 'LCPLOT', ... or 'SYST'.
        # SYST tables (BayeSN only) have their own special merge.
        # For all other tables, each split job writes
        #     {version_fitopt}*{table_name}.NPZ
        # where each npz file has one array per column (key = variable name)
        # and a JSON header stored as the zip-archive comment.
        # Merge = concatenate each column over the split files, and
        # copy the header (zip comment) from the first split file.
        # Output file is MERGE_{version_fitopt}.{table_name}.NPZ,
        # which move_merge_table_files moves to {version}/{fitopt}.{table_name}.NPZ

        import zipfile
        import numpy as np

        submit_info_yaml = self.config_prep['submit_info_yaml']
        script_dir       = submit_info_yaml['SCRIPT_DIR']
        version_fitopt   = version_fitopt_dict['version_fitopt']
        ifmt             = ITABFMT_NPZ
        fmt_suffix       = TABLE_FORMAT_LIST[ifmt]
        prefix           = PREFIX_MERGE

        table_wildcard = f"{version_fitopt}*{table_name}.{fmt_suffix}"
        table_list     = sorted(util.glob_wrapper(table_wildcard,script_dir))
        n_split        = len(table_list)

        # if no tables exist, bail out
        if n_split == 0 :
            return

        # check debug option to force merge-table failure
        flag_force_fail = self.flag_force_merge_table_fail(ifmt,version_fitopt)

        out_table_file = f"{prefix}_{version_fitopt}.{table_name}.{fmt_suffix}"
        OUT_TABLE_FILE = f"{script_dir}/{out_table_file}"

        self.config_prep['merge_table_file_list'][ifmt] = out_table_file

        logging.info(f"   merge {n_split} {table_name}.{fmt_suffix} " \
                     f"table files -> {out_table_file}")

        if flag_force_fail != FLAG_FORCE_MERGE_TABLE_MISSING :
            tref = datetime.datetime.now()

            col_dict    = {}    # list of arrays for each column
            varnames_ref = None
            comment_ref  = None
            nevt_find    = 0

            for tb_file in table_list:
                tb_file_full = f"{script_dir}/{tb_file}"
                with np.load(tb_file_full, allow_pickle=False) as data:
                    varnames = list(data.files)
                    arrays   = { v : data[v] for v in varnames }
                with zipfile.ZipFile(tb_file_full) as zf:
                    comment = zf.comment

                nrow = len(arrays[varnames[0]]) if varnames else 0

                # empty file (0 events pass) -> ignore to avoid false mis-match
                if nrow == 0 :
                    continue

                if varnames_ref is None:
                    varnames_ref = varnames
                    comment_ref  = comment
                    for v in varnames: col_dict[v] = []
                elif varnames != varnames_ref:
                    msgerr = [f"NPZ variable-name mis-match for {tb_file}",
                              f"Reference file is: {table_list[0]}"]
                    self.log_assert(False,msgerr)

                for v in varnames:
                    col_dict[v].append(arrays[v])
                nevt_find += nrow

            if varnames_ref is None:
                # all splits empty; copy first file as the merged file
                shutil.copyfile(f"{script_dir}/{table_list[0]}", OUT_TABLE_FILE)
            else:
                out_dict = { v : np.concatenate(col_dict[v]) for v in varnames_ref }
                # np.savez_compressed appends .npz if missing; our name already
                # ends with .NPZ, so write via open file handle to avoid renaming.
                with open(OUT_TABLE_FILE,"wb") as f:
                    np.savez_compressed(f, **out_dict)
                if comment_ref:
                    with zipfile.ZipFile(OUT_TABLE_FILE, "a") as zf:
                        zf.comment = comment_ref

            util.print_elapse_time(tref,f"merge {n_split} table files")

        # - - - - - 
        util.check_file_exists(OUT_TABLE_FILE,["Problem with table-merge"])

        # check options to append FITRES file
        # 1. APPEND_TABLE_VARLIST  -> append extra vars from ROOT file
        # 2. APPEND_TABLE_TEXTFILE -> append extra vars from external file.
        self.append_table_varlist (version_fitopt_dict, table_name, FORMAT_NPZ )
        self.append_table_textfile(version_fitopt_dict, table_name, FORMAT_NPZ)

        # for SNANA & FITRES tables, check that nevt_expect rows are there
        if table_name == SUFFIX_FITRES or table_name == SUFFIX_SNANA :
            nevt_expect = version_fitopt_dict[f'nevt_expect_{table_name}']
            with np.load(OUT_TABLE_FILE, allow_pickle=False) as data:
                nevt_find = len(data[data.files[0]]) if len(data.files) > 0 else 0
            cmd_info = f"merge {table_wildcard} -> {out_table_file} (numpy concatenate)"
            self.nevt_table_check(nevt_expect, nevt_find, out_table_file, cmd_info)

        return
        # end merge_table_NPZ
    
    def merge_table_TEXT(self, table_name, version_fitopt_dict):
        
        # Input table_name is either 'FITRES', 'SNANA', or 'LCPLOT'.
        # Problem with TEXT tables is that each table must be written
        # to separate set of files, so here each table name is processed
        # separately. Usually only the FITRES table is requested, but 
        # sometimes other tables are included.
        # CERN ROOT doesn't have this issue because all tables reside in one file.

        submit_info_yaml = self.config_prep['submit_info_yaml']
        script_dir       = submit_info_yaml['SCRIPT_DIR']
        n_job_split      = submit_info_yaml['N_JOB_SPLIT']
        version          = version_fitopt_dict['version']
        fitopt           = version_fitopt_dict['fitopt']
        version_fitopt   = version_fitopt_dict['version_fitopt']

        ifmt             = ITABFMT_TEXT
        suffix           = TABLE_FORMAT_LIST[ifmt]  # 'TEXT'
        prefix           = PREFIX_MERGE  
        table_wildcard  = f"{version_fitopt}*{table_name}.TEXT"

        # check debug option to force merge-table failure
        flag_force_fail = \
            self.flag_force_merge_table_fail(ifmt,version_fitopt)

        if flag_force_fail == FLAG_FORCE_MERGE_TABLE_CORRUPT :
            table_wildcard += f(" {table_wildcard}") # double output

        # if no tables exist, bail out
        table_list = sorted(util.glob_wrapper(table_wildcard,script_dir))
        if len(table_list) == 0 :
            return

        # check that all of the VARNAMES lists  are the same; else abort
        self.check_table_varnames_TEXT(table_list)

        # construct linux command to catenate TEXT files,
        # and then a special awk command to remove all VARNAMES
        # lines EXCEPT for the first VARNAMES line.
        # Note that output extension is table name, not TEXT
        cddir           = f"cd {script_dir}"

        out_table_file  = f"{prefix}_{version_fitopt}.{table_name}.{suffix}"  

        #if APPEND_TABLE_TEXT_SUFFIX:
        #    out_table_file  = f"{prefix}_{version_fitopt}.{table_name}.{suffix}"  
        #else:
        #    out_table_file  = f"{prefix}_{version_fitopt}.{table_name}"   # legacy has no .TEXT

        out_table_file2 = f"{prefix}2_{version_fitopt}.{table_name}.{suffix}" # for awk

        cmd_cat  = f"cat {table_wildcard} > {out_table_file}"
        cmd_awk  = f"awk '!/^VARNAMES/ || ++n <= 1' {out_table_file} > " \
                   f"{out_table_file2} ; " \
                   f"mv {out_table_file2} {out_table_file}"

        msg = f"   merge {n_job_split} {table_name}.{suffix} table files -> {out_table_file}"
        logging.info(msg) 

        if flag_force_fail != FLAG_FORCE_MERGE_TABLE_MISSING :
            tref = datetime.datetime.now()
            cmd_all = f"{cmd_cat} ; {cmd_awk}"
            os.system(f"{cddir} ; {cmd_all}")  # do the merge
            util.print_elapse_time(tref,f"merge {n_job_split} table files")

        OUT_TABLE_FILE = f"{script_dir}/{out_table_file}"
        util.check_file_exists(OUT_TABLE_FILE,["Problem with table-merge"])

        # - - - - - -
        # for SNANA & FITRES tables, execute  unitarity check to make sure that 
        # nevt_expect rows are really there. Also check options to 
        # append variables to table.

        if table_name == SUFFIX_FITRES or table_name == SUFFIX_SNANA :
            nevt_expect      = version_fitopt_dict[f'nevt_expect_{table_name}']
            OUT_TABLE_FILE   = f"{script_dir}/{out_table_file}"
            nevt_find, n_nan = util.nrow_table(OUT_TABLE_FILE,"SN:")

            if n_nan > 0:
                msgerr = [f"found {n_nan} nan in {OUT_TABLE_FILE}"]
                self.log_assert(False,msgerr) 

            self.nevt_table_check(nevt_expect, nevt_find, out_table_file,
                                  cmd_all)
            self.config_prep['merge_table_file_list'][ifmt] = out_table_file

            # check options to append FITRES file
            # 1. APPEND_TABLE_VARLIST  -> append extra vars from ROOT file
            # 2. APPEND_TABLE_TEXTFILE -> append extra vars from external file.
            self.append_table_varlist (version_fitopt_dict, table_name, FORMAT_TEXT )
            self.append_table_textfile(version_fitopt_dict, table_name, FORMAT_TEXT )
        
        return
        # end merge_table_TEXT

    def check_table_varnames_TEXT(self,table_list):

        # Created Aug 31 2022
        # read VARNAMES list for each file in table_list,
        # and abort if any VARNAMES list differs from first table.
        # Beware that this works only for key (FITRES) format;
        # does not work for CSV formatted tables.

        submit_info_yaml = self.config_prep['submit_info_yaml']
        script_dir       = submit_info_yaml['SCRIPT_DIR']
        msgerr           = []
        n_list = len(table_list)
        if n_list == 1 : return

        KEY_VARNAMES   = 'VARNAMES:'
        VARNAMES_EMPTY = 'EMPTY'  # for empty file where 0 events pass

        varnames_list = []
        for tb_file in table_list:
            tb_file_full = f"{script_dir}/{tb_file}"
            with open(tb_file_full,"rt") as t:
                line_list = t.readlines()
                if len(line_list) == 0:
                    # flag empty FITRES file to avoid false error
                    varnames_list.append(VARNAMES_EMPTY)
                else:
                    for line in line_list:
                        if KEY_VARNAMES in line:
                            varnames = line.split(KEY_VARNAMES)[1]
                            varnames_list.append(varnames)
                            break

        # - - - - - - - 
        n2_list = len(varnames_list)
        if n2_list != n_list:
            msgerr.append(f"Found {n2_list} VARNAMES keys, " \
                          f"but expected {n_list}. ")
            msgerr.append(f"table_list = \n\t{table_list}")
            msgerr.append(f"varnames_list = \n\t{varnames_list}")
            self.log_assert(False,msgerr) 
            
        # find varnames_ref to be first varnames that isn't empty
        varnames_ref = None
        for varnames in varnames_list:
            if varnames != VARNAMES_EMPTY:
                varnames_ref = varnames
                break

        nerr = 0
        for varnames,tb_file in zip(varnames_list, table_list):
            is_empty = (varnames == VARNAMES_EMPTY)
            if is_empty:
                is_match = True
            else:
                is_match = self.match_varnames_list(varnames_ref, varnames)

            if not (is_empty or is_match):
                logging.info(f"ERROR: VARNAMES mis-match for {tb_file}")
                nerr += 1

        # - - - - - 
        if nerr > 0 :
            msgerr.append(f"Found {nerr} VARNAMES mis-matches " \
                          f"among {n_list} split jobs.")
            msgerr.append(f"Reference FITRES file is: {table_list[0]}")
            self.log_assert(False,msgerr) 

        return
        # end check_table_varnames_TEXT

    def match_varnames_list(self,varnames_0, varnames_1):
        # Created Sep 2022 
        # Returns True of the two sets of varnames has the same length
        # and all elements match except those with SIMNULL in the name.
        # For example, a mix of SNIa-SALT2 + SNCC sim will have SIM_SALT2c
        # in the SALT2 fitres file, and SIMNULL2 (or SIM_AV) in the SNCC
        # fitres file. These don't match, but this particular mis-match 
        # should not cause a problem.

        is_match = True
        KEYSTR_SKIP_LIST = [ "SIMNULL", "SIM_SALT2", "SIM_AV", "SIM_RV" ]

        vname_list_0 = varnames_0.split()
        vname_list_1 = varnames_1.split()
        len0 = len(vname_list_0)
        len1 = len(vname_list_1)
        if len0 != len1: 
            logging.info(f" VARNAME Match ERROR: len0={len0} len1={len1}")
            logging.info(f" VARNAME list0 = {vname_list_0}")
            logging.info(f" VARNAME list1 = {vname_list_1}")
            return False

        for vname_0, vname_1 in zip(vname_list_0, vname_list_1):

            # check for keys to skip because they differ for SNIa-SALT2
            # and non-SNIA
            skip = False
            for key_skip in KEYSTR_SKIP_LIST:
                if key_skip in vname_0: skip = True
                if key_skip in vname_1: skip = True
            if skip : 
                continue

            if vname_0 != vname_1 :
                logging.info(f" VARNAME Match ERROR: {vname_0} != {vname_1}")
            
                is_match = False

        return is_match
        # end match_varnames_list


    def append_table_varlist(self, version_fitopt_dict, table_name, table_format) :

        # Check option to extract variables from ROOT file,
        # and append TEXT-FITRES file.
        # See CONFIG key APPEND_TABLE_VARLIST
        #
        # table_name = 'SNANA' or 'FITRES' or 'LCFIT'
        # table_format = 'TEXT' or 'NPZ'
        #
        # Jun 27 2026: pass table_name to work for SNANA or FITRES table
        # Dec 18 206: pass table_format to work for either text or npz

        CONFIG                = self.config_yaml['CONFIG']
        snana_dir             = self.config_yaml['args'].snana_dir
        submit_info_yaml      = self.config_prep['submit_info_yaml']
        merge_table_file_list = self.config_prep['merge_table_file_list']
        script_dir            = submit_info_yaml['SCRIPT_DIR']
        use_table_format      = submit_info_yaml['USE_TABLE_FORMAT']
        version_fitopt        = version_fitopt_dict['version_fitopt']
        nevt_expect           = version_fitopt_dict.setdefault(f'nevt_expect_{table_name}',None)
        
        # use CONFIG from input file (rather than SUBMIT.INFO) in case
        # user updates the APPEND_TABLE_VARLIST after jobs ran.

        varlist_append = self.get_varlist_append(table_name)

        if not varlist_append: return

        # - - - - -

        msgerr = []


        if use_table_format[ITABFMT_ROOT] :
            full_table_file = merge_table_file_list[ITABFMT_ROOT]
        else :
            msgerr.append("Cannot append TEXT table without full table")
            msgerr.append("Must define ROOT to append TEXT table")
            self.log_assert(False,msgerr) 


        append_log_file = f"sntable_append_{PREFIX_MERGE}_{version_fitopt}.log"
        append_out_file = f"sntable_append_{PREFIX_MERGE}_{version_fitopt}.{table_format}"

        itab            = TABLE_FORMAT_DICT[table_format]
        temp_table_file = merge_table_file_list[itab]  # file to append

        tref = datetime.datetime.now()
        logging.info(f"   Append {table_format} table from {full_table_file} ")


        cddir   = f"cd {script_dir}"
        script  = util.get_SNANA_program_path(snana_dir, SNANA_SUBDIR_UTIL, SCRIPT_SNTABLE_DUMP)
        cmd_append = f"{script} {full_table_file} {table_name} " \
                     f"--VERBOSE " \
                     f"-v '{varlist_append}' " \
                     f"-a {temp_table_file} > {append_log_file} 2>/dev/null"

        # xxxxxxxxx mark delete 12.18.2026 xxxxxxxxxx
        if not REFAC_SNTABLE_DUMP:
            # abort if required C program exe is not found within 10 minutes 
            Cprogram_path  = util.get_SNANA_program_path(snana_dir, SNANA_SUBDIR_BIN, Cprogram_SNTABLE_DUMP)
            found_Cprogram = util.program_exists(Cprogram_path, TMAX_EXE_WAIT_ABORT, True) 
        # xxxxxxxxxxx end mark xxxxxxxxxx

        istat = os.system(f"{cddir} ; {cmd_append} ")
        util.print_elapse_time(tref,SCRIPT_SNTABLE_DUMP)

        if istat != 0 :
            msgerr.append(f"Failed to apppend variables with command")
            msgerr.append(f"   {cmd_append}")
            msgerr.append(f"See {append_log_file}")
            self.log_assert(False,msgerr) 

        # replace table file with append file, 
        # and remove sntable* junk files

        temp_debug = False
        if temp_debug:
            found_app_file = os.path.isfile(f"{script_dir}/{append_out_file}")
            logging.info(f" xxx found_app_file = {found_app_file} for ")
            logging.info(f" xxx {script_dir}/{append_out_file}")
            sys.exit(f"\n xxx debug exit  xxx \n")
        # xxxxxxxxxxxxxx

        tref = datetime.datetime.now()
        if os.path.isfile(f"{script_dir}/{append_out_file}") :
            cmd_mv = f"mv {append_out_file} {temp_table_file}"
            cmd_rm = f"rm sntable_*"
            cmd    = f"{cddir}; {cmd_mv} ; {cmd_rm}"
            os.system(cmd)
        else : 
            msgerr.append(f"Failed to find append_out_file: {append_out_file} .")
            msgerr.append(f"Append {table_name} table may have failed with command")
            msgerr.append(f"{cmd_append}")
            msgerr.append(f"Check if these variables are all valid:")
            msgerr.append(f"    {varlist_append}")
            self.log_assert(False,msgerr) 

        # finally, make sure that the number of rows still matches nevt_expect
        if nevt_expect:  # should be None for LCPLOT table
            OUT_TABLE_FILE   = f"{script_dir}/{temp_table_file}"
            nevt_find, n_nan = util.nrow_table(OUT_TABLE_FILE,"SN:")

            if n_nan > 0 :
                msgerr = [f"found {n_nan} nan in {OUT_TABLE_FILE}"]
                self.log_assert(False,msgerr) 

                self.nevt_table_check(nevt_expect, nevt_find, temp_table_file,
                                      cmd_append )
                  
            util.print_elapse_time(tref,"append cleanup & validate")

        return

        # end append_table_varlist

    def get_varlist_append(self,table_name):

        # for table_name = SNANA, return list before semi-colon
        # for table_name = FITRES, return all variables regardless of semi-colon
        #
        # E.g. 
        #  APPEND_TABLE_VARLIST: a b c 
        #       -> return None for SNANA table, return 'a b c' for FITRES table
        #
        #  APPEND_TABLE_VARLIST: a b c ; d e 
        #       -> return 'a b c' for SNANA table, return 'a b c d e' for FITRES table
        #
        #  APPEND_TABLE_VARLIST: a b c ;
        #       -> return 'a b c' for both SNANA and FITRES tables
        #
        # return varlist_append is a string, not a python list

        CONFIG         = self.config_yaml['CONFIG']
        varlist_append =  CONFIG.setdefault(KEY_APPEND_TABLE_VARLIST,None)
        sep            = ';'

        if varlist_append:
            if table_name == SUFFIX_FITRES:
                # return all variables regardless of ;
                varlist_append = varlist_append.replace(sep,'')
            elif table_name == SUFFIX_SNANA:
                # return variables before semi-colon ..
                if sep in varlist_append:
                    varlist_append = varlist_append.split(sep)[0]
                else:
                    varlist_append = None # no semi-colon, so append nothing
            else:
                msgerr = [ 'Invalid table_name = {table_name} for {KEY_APPEND_TABLE_VARLIST} ' ]
                util.log_assert(False,msgerr) # just abort, no done stamp

        return varlist_append

    def append_table_textfile(self,version_fitopt_dict, table_name, table_format ) :

        # Check option to extract and append variables from 
        # external textfile(s). See CONFIG key APPEND_TABLE_TEXTFILE
        #
        # table_format = 'TEXT' or 'NPZ' for table to append.
        # For NPZ, combine_fitres.exe requires that all input files are
        # npz (mix of text and npz aborts), so external text files are
        # first converted to temporary npz files; output is npz.
        #
        # Jun 27 2026; pass table_name = SNANA or FITRES
        # Oct 22 2026: fix bug by define snana_dir
        # Dec 26 2026: work for table_format = NPZ

        submit_info_yaml      = self.config_prep['submit_info_yaml']
        merge_table_file_list = self.config_prep['merge_table_file_list']
        snana_dir             = self.config_yaml['args'].snana_dir
        script_dir            = submit_info_yaml['SCRIPT_DIR']
        version_fitopt        = version_fitopt_dict['version_fitopt']

        # as for TEXT, only FITRES and SNANA tables can be appended
        valid_table_list = [ SUFFIX_SNANA, SUFFIX_FITRES ]
        if table_name not in valid_table_list: return

        nevt_expect = version_fitopt_dict[f'nevt_expect_{table_name}']

        key  = KEY_APPEND_TABLE_TEXTFILE
        if key in submit_info_yaml :
            external_file_list = submit_info_yaml[key]
        else:
            return

        is_npz = (table_format == FORMAT_NPZ)
        itab   = ITABFMT_NPZ if is_npz else ITABFMT_TEXT

        temp_npz_list = []
        if is_npz:
            # combine_fitres.exe aborts on a mix of npz and text, so convert
            # each external non-npz file to a temporary npz file.
            external_file_list, temp_npz_list = \
                self.convert_external_to_npz(external_file_list, script_dir)

        orig_file = merge_table_file_list[itab]  # file to append
        out_file  = "TEMP_" + orig_file
        log_file  = "TEMP_COMBINE.LOG"

        program_path  = util.get_SNANA_program_path(snana_dir, SNANA_SUBDIR_BIN, PROGRAM_COMBINE_FITRES)

        if is_npz:
            opt_out = f"-outfile_npz {out_file} "
        else:
            opt_out = f"-outfile_text {out_file} t "

        cddir = f"cd {script_dir}"
        cmd1  = f"{program_path} {orig_file} {external_file_list} "\
                f"{opt_out}" \
                f"-nullval_float {NULLVAL_COMBINE_FITRES} " \
                f">& {log_file} " 
        cmd2  = f"mv {out_file} {orig_file}"
        cmd3  = f"rm {log_file}"
        cmd   = f"{cmd1} ; {cmd2} ; {cmd3}"
        os.system(f"{cddir} ; {cmd}" )

        # finally, make sure that the number of rows still matches nevt_expect
        ORIG_FILE = f"{script_dir}/{orig_file}"
        if is_npz:
            import numpy as np
            with np.load(ORIG_FILE, allow_pickle=False) as data:
                nevt_find = len(data[data.files[0]]) if len(data.files) > 0 else 0
        else:
            nevt_find, n_nan = util.nrow_table(ORIG_FILE,"SN:")
        self.nevt_table_check(nevt_expect, nevt_find, orig_file, cmd)

        # remove temporary npz files converted from external text files
        for temp_file in temp_npz_list:
            if os.path.isfile(temp_file): os.remove(temp_file)

    # end append_table_textfile

    def convert_external_to_npz(self, external_file_list, script_dir):

        # Dec 26 2026
        # Input external_file_list is a comma- or space-separated string
        # of files. Each file that is not NPZ is read (text or text.gz) and
        # written as TEMP_<name>.NPZ in script_dir. Returns the new
        # space-separated list (base names for files in script_dir)
        # and the list of full paths of temporary files to remove later.

        PATH_SNANA_UTIL = os.path.expandvars(f"{self.config_yaml['args'].snana_dir or '$SNANA_DIR'}/util")
        if PATH_SNANA_UTIL not in sys.path: sys.path.append(PATH_SNANA_UTIL)
        import sntools_table as tb

        delim = ',' if ',' in str(external_file_list) else None
        new_list  = []
        temp_list = []
        for ext_file in str(external_file_list).split(delim):
            ext_file = os.path.expandvars(ext_file.strip())
            if not ext_file: continue
            if ext_file.upper().endswith('.NPZ'):
                new_list.append(ext_file)
                continue

            if '/' in ext_file:  full_file = ext_file
            else:                full_file = f"{script_dir}/{ext_file}"

            base = os.path.basename(ext_file)
            for suf in ['.gz','.TEXT','.text','.FITRES','.fitres','.txt']:
                if base.endswith(suf): base = base[:-len(suf)]
            temp_file = f"{script_dir}/TEMP_{base}.NPZ"

            logging.info(f"   convert external file to NPZ: {ext_file}")
            df, header = tb.read_table_file(full_file)
            tb.write_table_file(df, header, temp_file, verbose=False)
            util.check_file_exists(temp_file,["Problem converting external file to NPZ"])
            new_list.append(os.path.basename(temp_file))
            temp_list.append(temp_file)

        return ' '.join(new_list), temp_list
    # end convert_external_to_npz


    def merge_table_ROOT(self, version_fitopt_dict):

        ifmt = ITABFMT_ROOT
        # call merge program for ROOT to create MERGE*.ROOT, but do not move it.

        version          = version_fitopt_dict['version']
        fitopt           = version_fitopt_dict['fitopt']
        version_fitopt   = version_fitopt_dict['version_fitopt']
        nevt_expect_cuts = version_fitopt_dict[f'nevt_expect_{SUFFIX_FITRES}'] # to check merge

        snana_dir        = self.config_yaml['args'].snana_dir
        submit_info_yaml = self.config_prep['submit_info_yaml']
        script_dir       = submit_info_yaml['SCRIPT_DIR']
        n_job_split      = submit_info_yaml['N_JOB_SPLIT']
        suffix           = TABLE_FORMAT_LIST[ifmt]
        prefix           = PREFIX_MERGE
        msgerr           = []
        tref = datetime.datetime.now()

        # check debug option to force merge-table failure
        flag_force_fail = self.flag_force_merge_table_fail(ifmt,version_fitopt)

        logging.info(f"   merge {n_job_split} {suffix} table files.")
        
        # get name of program
        program_merge = f"merge_{suffix.lower()}.exe"
        program_merge = self.check_program_merge_table_ROOT(program_merge)

        cddir           = f"cd {script_dir}"
        out_table_file  = f"{prefix}_{version_fitopt}.{suffix}"
        log_table_file  = f"{prefix}_{version_fitopt}_{suffix}.LOG"
        f_list          = f"{version_fitopt}*{suffix}"
        if flag_force_fail == FLAG_FORCE_MERGE_TABLE_CORRUPT :
            f_list += f" XXX_FORCE_CORRUPT.{suffix}"

        cmd_merge       = f"{program_merge} {f_list} {out_table_file} "
        cmd             = f"{cmd_merge} &> {log_table_file}  "

        if flag_force_fail != FLAG_FORCE_MERGE_TABLE_MISSING :
            os.system(f"{cddir}; {cmd}" )

        OUT_TABLE_FILE = f"{script_dir}/{out_table_file}"
        util.check_file_exists(OUT_TABLE_FILE, ["Problem with table-merge"])

        # - - - -
        util.print_elapse_time(tref,f"merge {n_job_split} table files")
        

        # ?? check log file for success message ??
        tref = datetime.datetime.now()

        # extract number of events in final ROOT file and check
        # that it matches expection
        NTRY_MAX = 2; ntry=0; nevt_find = -9
        while nevt_find < 0 and ntry < NTRY_MAX :
            nevt_find = self.nrow_table_ROOT(f"{OUT_TABLE_FILE}", SUFFIX_FITRES)
            ntry += 1

        if nevt_find < 0 :
            msgerr.append(f"Cannot get NEVT from merged {suffix} table " \
                          f"after {ntry} attempts; ")
            msgerr.append(f"   {out_table_file}")
            msgerr.append(f"---> table may be corrupted.")
            msgerr.append(f" ")
            msgerr.append(f"Full table-merge command was")
            msgerr.append(f"  {cmd}")
            msgerr.append(f" ")
            self.log_assert(False,msgerr)

        if ntry > 1 :
            msg=(f"\tWARNING: ntry={ntry} to get NEVT for {out_table_file}")
            logging.warning(msg)

        # abort if nevt_find != nevt_expect
        self.nevt_table_check(nevt_expect_cuts, nevt_find, out_table_file, cmd)

        # store merge table file for append_table_text()
        merge_table_file_list       =  self.config_prep['merge_table_file_list']
        merge_table_file_list[ifmt] = out_table_file

        util.print_elapse_time(tref,f"validate NEVT in merge table(s)")

        return
        # end merge_table_ROOT

    def check_program_merge_table_ROOT(self,program_merge):
        # Created Apr 2022 by R.Kessler
        # wait for program_merge to exist as executable (allow for make during processing)
        # Abort if wait is too long.
        
        snana_dir     = self.config_yaml['args'].snana_dir
        program_path  = util.get_SNANA_program_path(snana_dir, SNANA_SUBDIR_BIN, program_merge)
        found_program = util.program_exists(program_path, TMAX_EXE_WAIT_ABORT, True)
                
        return program_path
        # end check_program_merge_table_ROOT

    
    def nrow_table_ROOT(self, table_file, table_name):

        # return number of table rows in CERN-ROOT file that has ROOT extension
        # Return -9 on error.
        # Script prints "NEVT:  <nevt>", so parse the 2nd element.
        # Jun 27 2026: pass table_name to work for any table

        snana_dir  = self.config_yaml['args'].snana_dir
        script    = util.get_SNANA_program_path(snana_dir, SNANA_SUBDIR_UTIL, SCRIPT_SNTABLE_DUMP)
        arg_NEVT  = "--NEVT"


        # xxxxxxxxx mark delete 12.18.2026 xxxxxxxxxx
        if not REFAC_SNTABLE_DUMP:
            # abort if required C program exe is not found within 10 minutes        
            snana_dir      = self.config_yaml['args'].snana_dir
            Cprogram_path  = util.get_SNANA_program_path(snana_dir, SNANA_SUBDIR_BIN, Cprogram_SNTABLE_DUMP)
            found_Cprogram = util.program_exists(Cprogram_path, TMAX_EXE_WAIT_ABORT, True) 
        # xxxxxxxxxxxxxxxxxxxxxx

        cmd_nevt = f"{script} {table_file} {table_name} {arg_NEVT} " \
                   f" | grep 'NEVT:' "
        try: 
            result_line = subprocess.check_output(cmd_nevt, shell=True)
            result_line = (result_line.rstrip()).decode('utf-8')
            nevt_find   = int(result_line.split()[1])
            return nevt_find
        except :
            return -9

        #end nrow_table_ROOT

    def move_merge_table_files(self,version_fitopt_dict):
       
        # move files of the form  MERGE_FITOPTnnn.FORMAT
        # to VERSION/FITOPTnnn.FORMAT
        # (i.e., strip of the MERGE_ prefix that is for debugging)

        version          = version_fitopt_dict['version']
        fitopt           = version_fitopt_dict['fitopt']

        submit_info_yaml = self.config_prep['submit_info_yaml']
        script_dir       = submit_info_yaml['SCRIPT_DIR']

        table_wildcard   = f"{PREFIX_MERGE}_*"
        table_list       = util.glob_wrapper(table_wildcard,script_dir)

        # beware aware of asymmetry between TEXT and NPZ formats.
        # NPZ keeps its '.NPZ' extension in the moved file, but TEXT does not
        # its '.TEXT' extension. However, TEXT format inherits '.gz' extension after gzip.

        logging.info(f"   Move MERGED tables to ../{version}")
        cmd = f"cd {script_dir} ; "
        for tfile in table_list :
            jdot   = tfile.index('.')
            suffix = tfile[jdot+1:]
            suffix_out = suffix
            if FORMAT_TEXT in suffix_out: 
                suffix_out = suffix.split('.')[0] # e.g, FITRES.TEXT -> FITRES

            if suffix == 'LOG' :
                cmd += f"rm {tfile} ; "
            else:
                move_file = f"../{version}/{fitopt}.{suffix_out}"  
                do_gzip = self.do_gzip_format(suffix)
                if REFAC_MERGE_TEXT and do_gzip : move_file += f" && gzip {move_file}" 
                cmd      += f"mv {tfile} {move_file} ; "

        #sys.exit(f"\n xxx STOP xxx")
        os.system(cmd)

        # end move_merge_table_files

    def do_gzip_format(self,suffix):
        # return True of this format is explicitly gzipped by submit_batch_jobs
        do_gzip = any( [ x in suffix for x in FORMAT_GZIP_LIST ] ) # gzip TEXT or ROOT, not NPZ
        return do_gzip

    def nevt_table_check(self, nevt_expect, nevt_find, out_file, cmd):
        # abort if nevt_expect != nevt_find
        # Apr 25 2021: pass command {cmd} and print it on error.
        if nevt_expect != nevt_find :
            msgerr = []
            msgerr.append(f"Found {nevt_find} events in merged {out_file}")
            msgerr.append(f"but expected {nevt_expect} from summing YAML files.")            
            msgerr.append(f"Table merge has a problem. Check command")
            msgerr.append(f"  {cmd}")
            self.log_assert(False,msgerr)
    # end nevt_table_check

    def merge_cleanup_final(self):
        
        # every snlc_fit job succeeded, so here we simply compress output.
        # Before compressing, check that every expected merged table
        # file exists because previous error checking is for snlc_fit,
        # not for merging tables.
        #
        # If any merged table file is missing, 
        #  + print list of missing table files in MERGE.LOG (and to stdout)
        #  + abort and change SUCCESS state to FAIL in global DONE file
        #

        output_dir          = self.config_prep['output_dir']
        submit_info_yaml    = self.config_prep['submit_info_yaml']
        use_table_format    = submit_info_yaml['USE_TABLE_FORMAT']
        link_FITOPT000_list = submit_info_yaml['LINK_FITOPT000_LIST']
        script_dir          = submit_info_yaml['SCRIPT_DIR']        
        subdir              = SUBDIR_SCRIPTS_LCFIT
        tar_file            = f"{subdir}.tar"

        logging.info(f" LCFIT cleanup: check if all merged tables exist.")

        # check that every expected merged table file exits;
        # read status from MERGE file to get list of version & fitopts
        MERGE_LOG_PATHFILE  = f"{output_dir}/{MERGE_LOG_FILE}"
        MERGE_INFO_CONTENTS,comment_lines = \
            util.read_merge_file(MERGE_LOG_PATHFILE)

        row_list  = MERGE_INFO_CONTENTS[TABLE_MERGE]
        msgerr = ['ERROR merging table files: ' ]  
        nerr   = 0
        for row in row_list :
            version = row[COLNUM_LCFIT_MERGE_VERSION]
            fitopt  = row[COLNUM_LCFIT_MERGE_FITOPT]  # e.g., FITOPT002
            if fitopt in link_FITOPT000_list : continue # skip sym links

            for ifmt in range(0,NTABLE_FORMAT):
                if not use_table_format[ifmt]: continue

                do_gzip    = self.do_gzip_format(TABLE_FORMAT_LIST[ifmt])
                suffix     = self.get_table_file_suffix(SUFFIX_FITRES, ifmt)
                table_file = f"{version}/{fitopt}.{suffix}" 
                # xxx mark delete if REFAC_MERGE_TEXT and ifmt == ITABFMT_TEXT: table_file += '.gz'
                if REFAC_MERGE_TEXT and do_gzip: table_file += '.gz'
                TABLE_FILE = f"{output_dir}/{table_file}"
                if not os.path.isfile(TABLE_FILE):
                    nerr += 1
                    msgerr.append(f"    Missing expected {table_file}")

        # - - - -  -
        if nerr > 0 :
            self.log_assert(False,msgerr) # abort and write FAIL to global DONE file.
        else :
            logging.info(f" LCFIT cleanup: all merged tables exist.")

        # if we get here, table-merging seems to have worked so tar and zip
        # use *SPLIT*[suffix] so that it works on *SPLIT*.[suffix]
        # and also on *SPLIT_[suffix].tar

        suffix_tar_list = self.get_suffix_tar_list_lcfit()
        logging.info(f" LCFIT cleanup: tar {suffix_tar_list} under {subdir}/")
        for suffix in suffix_tar_list :
            wildcard = f"*SPLIT*{suffix}*"
            logging.info(f"\t tar {wildcard}")
            util.compress_files(+1, script_dir, wildcard,  suffix, "" )    

        # xxxxxxxxx mark delete 12.20.2026 xxxxxxxxxx
        DO_GZIP_OBSOLETE = False   # Dec 20 2026
        if DO_GZIP_OBSOLETE:
            logging.info(f" LCFIT cleanup: gzip merged tables.")
            fitopt_list = sorted(glob.glob(f"{output_dir}/*/FITOPT*"))

            # Remove NPZ from list since these are already compressed.
            # Also remove .gz files from symbolic link names
            suffix_exclude_list = [ '.NPZ', '.gz' ]
            fitopt_list = [ f for f in fitopt_list if 
                            not any(item in f for item in suffix_exclude_list) ]
            n_gzip = len(fitopt_list)

            logging.info(f"\t Found {n_gzip} unzipped TEXT tables to gzip")

            if n_gzip > 0 :
                fitopt_string = ' '.join(fitopt_list)
                cmd_gzip = f"gzip {fitopt_string} 2>/dev/null"
                os.system(cmd_gzip)  
        # xxxxxxxxxx end mark xxxxxxxxxx


        # - - - - - -
        self.merge_cleanup_script_dir() 

        # end merge_cleanup_final

    def merge_reset(self,output_dir):

        # remove all merge products to allow re-doing the merge with -m option.
        # Renders output_dir as if --nomerge option had been given with
        # original submit command.
        #  + set all STATE values to WAIT
        #  + set all NEVT to 0
        #  + set CPU to 0
        #  + unpack SPLIT_JOBS_LCFIT
        #  + remove merged table files: [VERSION]/FITOPT* files
        #  + remove all-done file
        #
        # Apr 23 2021: check that file/subdir exists before removing it.
        # Sep 02 2025: untar remaining PIP*.tar.gz files

        submit_info_yaml = self.config_prep['submit_info_yaml']
        version_list     = submit_info_yaml['VERSION_LIST']
        script_dir       = submit_info_yaml['SCRIPT_DIR']

        fnam = "merge_reset"

        # read status from MERGE file          
        MERGE_LOG_PATHFILE  = f"{output_dir}/{MERGE_LOG_FILE}"
        colnum_zero_list    = [ COLNUM_LCFIT_MERGE_NEVT_ALL, 
                                COLNUM_LCFIT_MERGE_NEVT_LC_CUTS,
                                COLNUM_LCFIT_MERGE_NEVT_LCFIT_CUTS,
                                COLNUM_LCFIT_MERGE_CPU]
        logging.info(f"  {fnam}: STATE->WAIT and NEVT->0 in {MERGE_LOG_FILE}")
        util.merge_table_reset(MERGE_LOG_PATHFILE, TABLE_MERGE,  \
                               COLNUM_MERGE_STATE, colnum_zero_list)

        # loop over each version and clean out FITOPT* files 
        logging.info(f"  {fnam}: remove FITOPT* from version subdirs")
        for version in version_list :
            v_dir  = f"{output_dir}/{version}"
            cmd_rm = f"rm {v_dir}/FITOPT* 2>/dev/null"
            os.system(cmd_rm)

        # if script_dir is tarred & gzipped, unpack it
        logging.info(f"  {fnam}: unapck {SUBDIR_SCRIPTS_LCFIT}")
        util.compress_subdir(-1, script_dir)

        # untar and unzip file inside SUBDIR_SCRIPTS_LCFIT
        util.untar_script_dir(script_dir)

        # remove lingering temp files in SPLIT_JOBS_LCFIT.
        # Also remove MERGE.LOG_{Nsec} backups, and DONE file

        # define list of wildcards to remove under script_dir and output_dir
        wildcard_script_dir = [ f"{PREFIX_MERGE}*", "sntable*" ]
        wildcard_output_dir = [ f"{MERGE_LOG_FILE}_*", "*.DONE", "BUSY*" ]

        logging.info(f"  {fnam}: remove misc junk files from " \
                     f"{SUBDIR_SCRIPTS_LCFIT}")
        for wildcard in wildcard_script_dir :
            if len(wildcard) < 2: continue  # avoid accidental rm *
            if len(util.glob_wrapper(wildcard,script_dir)) > 0 :
                cmd_rm = f"rm {script_dir}/{wildcard}"
                print(f"\t Remove {wildcard} ")
                os.system(cmd_rm)

        output_base = os.path.basename(output_dir)
        logging.info(f"  {fnam}: remove misc junk files from {output_base}")
        for wildcard in wildcard_output_dir :
            if len(wildcard) < 2: continue  # avoid accidental rm *
            if len(util.glob_wrapper(wildcard,output_dir)) > 0 :
                cmd_rm = f"rm {output_dir}/{wildcard}"
                print(f"\t Remove {wildcard}  ")
                os.system(cmd_rm)
                
        # - - - - -
        # Sep 2025: check to untar PIP*.tar.gz files
        tar_list = util.glob_wrapper("PIP*.tar.gz",script_dir)
        for tar in tar_list:
            logging.info(f"\t untar {tar}")
            cmd_untar = f"cd {script_dir} ; tar -xzf {tar}; rm -r {tar}"
            os.system(cmd_untar)

        return
        # end merge_reset

    def flag_force_merge_table_fail(self, ifmt, version_fitopt):

        # Check CONFIG (user input) for 
        #   FORCE_MERGE_TABLE_MISSING({table_format})
        #   FORCE_MERGE_TABLE_CORRUPT({table_format})
        #
        # and return appropriate flag. This flag is used bu
        # table-merge function to force failure.
        # Goal is to debug error handling on table-merge failures.

        flag   = 0 # init output
        CONFIG = self.config_yaml['CONFIG']

        #if 'FORCE' not in CONFIG :
        #    return flag

        suffix = TABLE_FORMAT_LIST[ifmt]

        key_list = [ f"FORCE_MERGE_TABLE_MISSING({suffix}", 
                     f"FORCE_MERGE_TABLE_CORRUPT({suffix}" ]
        flag_list = [ FLAG_FORCE_MERGE_TABLE_MISSING , 
                      FLAG_FORCE_MERGE_TABLE_CORRUPT  ]

        nkey = len(key_list)

        for ikey in range(0,nkey):
            tmp_key  = key_list[ikey]
            tmp_flag = flag_list[ikey]
            if tmp_key in CONFIG :
                for item in CONFIG[tmp_key] :
                    if item == version_fitopt:
                        flag = tmp_flag
                        msg = f"force {suffix}-table fail for {version_fitopt}"
                        logging.info(msg)
        return flag
        # end force_merge_table_fail

    def get_misc_merge_info(self):
        # return misc info lines to write into MERGE.LOG file .
        # Each line is of the form
        #   KEYNAM:  VALUE

        submit_info_yaml = self.config_prep['submit_info_yaml']
        script_dir       = submit_info_yaml['SCRIPT_DIR']

        opt_same_events = 0 
        for key in KEYLIST_FLAG_USE_SAME_EVENTS :
            if key in submit_info_yaml :
                opt_same_events = submit_info_yaml[key]

        survey,idsurvey  = util.get_survey_info(script_dir,"*SPLIT*.YAML")

        info_lines  = []
        info_lines.append(f"SURVEY:         {survey}")
        info_lines.append(f"IDSURVEY:       {idsurvey}")

        # May 19 2021: count number of common events for option to 
        # use FITOPT000 events in all FITOPTs
        if opt_same_events > 0 :
            version = submit_info_yaml['VERSION_LIST'][0]
            nevt_common = self.get_nevt_common(version)
            info_lines.append(f"NEVT_COMMON:    {nevt_common}     " \
                              f"# among FITOPTs in {version}")

        return info_lines
        # end get_misc_merge_info    

    def get_merge_COLNUM_CPU(self):
        return COLNUM_LCFIT_MERGE_CPU

    def get_nevt_common(self,version):
        output_dir           = self.config_prep['output_dir']
        submit_info_yaml     = self.config_prep['submit_info_yaml']
        args                 = self.config_yaml['args']
        FITOPT_LIST          = submit_info_yaml['FITOPT_LIST']
        PRIMARY_TABLE_FORMAT = submit_info_yaml['PRIMARY_TABLE_FORMAT']
        fitres_dir = f"{output_dir}/{version}"
        combined   = None

        snana_dir     = args.snana_dir or '$SNANA_DIR'
        PATH_SNANA_UTIL = os.path.expandvars("{snana_dir}/util")
        sys.path.append(PATH_SNANA_UTIL)
        import sntools_table as tb

        for row in FITOPT_LIST:
            num   = row[0]  # e.g., FITOPT001
            label = row[1]  
            fitres_file = f"{num}.{SUFFIX_FITRES}" + TABLE_EXTENSION_DICT[PRIMARY_TABLE_FORMAT]
            
            # xxx mark delete 12.18 2026 xxxxxxx
            if not REFAC_MERGE_TEXT and PRIMARY_TABLE_FORMAT == FORMAT_TEXT:  # legacy
                fitres_file = f"{num}.{SUFFIX_FITRES}"                        # legacy
            # xxxxxxxx end mark xxxxxxx

            FITRES_FILE = f"{fitres_dir}/{fitres_file}"

            # Feb 2025: if it's a symbolic link with .gz, resolve it to get realpath
            if os.path.islink(FITRES_FILE+'.gz'):
                real_ff     = os.path.realpath(FITRES_FILE+'.gz')
                FITRES_FILE = real_ff.split('.gz')[0]  # remove .gz

            NOREJECT    = FITOPT_STRING_NOREJECT in label
            if NOREJECT : continue

            # xxx mark del Dec 17 2026  df = pd.read_csv(FITRES_FILE, comment="#", sep=r'\s+' )
            df, header = tb.read_table_file(FITRES_FILE)
            if combined is None:
                combined = df.index
            else:
                combined = combined.intersection(df.index)

        # - - - 
        nevt_common = combined.shape[0]
    
        return nevt_common
        # end get_nevt_common


