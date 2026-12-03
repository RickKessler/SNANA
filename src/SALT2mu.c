/*******************************************
Created by J. Marriner.
Installed into snana v8_38, January 2010.  
 
Program to take output from the SALT fitter dict files and  
1.  Determine alpha and beta parameters
2.  Output a file of bias-corrected distances for cosmological fits

For help, run code with no arguments
  SALT2mu.exe
  SALT2mu.exe | more
  SALT2mu.exe | grep -i pec  
  etc ...

==============HISTORY========================
   

 Jan 6 2020:
   +  use print_preAbort_banner(fnam)
   +  add ABORT logic in sort_IDSAMPLE.

 Jan 09 2020:
   + fix write_fitres to loop over all input data files, not just first one.

 Jan 17. 2020:
   + in makeMap_sigmu_biasCor, fix gamma dimension.
   + fix gamma sign errors. Does not affact BBC5D, but affects BBC7D.

 Jan 23 2020: 
   + add new input nzbin_ccprior 
   + new option force_pIa=perfect (see above)

 Feb 5 2020: ignore gammaDM dimension if >5 bins to allow for a
             physically motivated distribution

 Feb 22 2020:
   + begin refactoring with option to bias-correct MU instead of
     mB,x1,c. See MASK_BIASCOR_MU = 128, and see ILCPAR_MIN, ICLPAR_MAX.
     Invoke mu-bias correction with opt_biascor += 128.

  Feb 27 2020: MXSPLITRAN -> 1000 (was 100)

  Mar 31 2020: abort if a,b,g binning is not the same in each IDSURVEY
             see check_abg_minmax_biasCor().

  Apr 14 2020: 
    + in write_NWARN, add warning about excessive loss from biasCor cut.

  Apr 15 2020: if MINOS errors are zero, report parabolic error.

  May 10 2020: 
   + use new/refactored write_fitres that allows for different
     columns in the input data-fitres files (file= key). 
     Also see new append_varname_missing key to specify which
     columns to append for files that are missing a column.
     Initial motivation is to combined photometric samples
     that have PROB_[classifier] columns and spec samples that
     do not have these columns. 

  May 20 2020: new input fieldlist=<comma sep list>

  May 29 2020:
    + for ALL surveys lumped together (no 64 bit), fix bug where
      IDSAMPLE was not set and was thus -9; set all IDSAMPLE=0.
    + ABORT if surveygroup_biascor includes survey which does
      not exist in the data.

  Jun 8 2020: add abort traps for crazy IDSURVEY

  Jun 11 
   + write SPLITRAN_read_wfit() to check for wfit output in NSPLITRAN summary
   + fix compile warnings with Wall flag
   + allow iflag_duplicate=0 (IGNORE duplicates) for sims 
 
 Jun 17 2020:
   New input surveygroup_biascor_abortflag=0 will NOT abort if  
   surveygroup_biascor includes survey(s) not in the data.

 Jun 24 2020: 
    minor refactor for NSPLITRAN to remove SPLIT[nnn] from file names
    since the files are written to [nnnn]/ sub-directories.
    NSPLITRAN probably doesn't work interactively; only via batch.
     
 Jun 25 2020:
   + when using MU in biasCor (opt_biadcor += 128), fix mu_true
     to be based on measured redshift instead of true redshift.

  Jul 1 2020: abort if NEVT(biasCor)=0 for any IDSAMPLE

  Jul 2 2020
    + add SIM_MUz[ISN] array to better track calc MU at observed zHD.

  Jul 3 2020
    + new option u1=3, u2=3, u3=3 -> force one biasCor bin for 
      continuous distribution.
    + SUBPROCESS refactoring so that SALT2mu can be called by python driver.

 Jul 17 2020: new option to dump all keys and then quit
     SALT2mu.exe KEY_DUMP

  Jul 24 2020: skip reading YAML keys for re-written batch script.

  Jul 29 2020
    + new input option minos=0 (switch to MIGRAD errors)
    + add CPU timer per fit, and write CPU to output fitres file

 Aug 12 2020:
    + new input flag write_yaml=1 to produce YAML file for
      batch-submit script. 
 
 Sep 2 2020:
   + refactor print_contam_CCprior to be computed after the fit,
     instead of during, so that it doesn't need threading logic.

   + new nthread=<n> argument breaks up chi2 calc into threads
     using pthread_create. Default nthread=1 does not use pthread.

 Sep 23 2020: finish subprocess OUTPUT_TABLEs

 Sep 24 2020: 
    + new key cid_reject_file
    + cid_reject_file and cid_select_file can be either FITRES format
      or list without any keys or commas.

 Sep 29 2020: few tweaks to get_fitParBias

 Oct 12 2020: fix rare numerical artifact for COV in merge_duplicates
 Oct 14 2020
    + allow comma-sep list for cid_select_file and cid_reject_file
    + refactor parsing comma-sep lists using new sntools utility
       parse_commaSep_list(...)

 Oct 28 2020:
   +  new input zwin_vpec_check
   +  modify set_DOFLAG_CUTWIN to allow CUTWIN on non-existing 
      PROB* variable for BiasCor sample.
   +  allow "CUTWIN varname_pIa xxx yyy", and make substitution internally

 Nov 12 2020:
   +  dumpflag_nobiascor is now number of events to dump.
      Add ndump_nobiascor key to do same thing.
   +  begin datafile_override feature.
 
 Nov 20 2020: few fixes to avoid conflicts with cat_only option.

 Dec 01 2020: 
    + call diagnostic function M0dif_rebin_check
    + add IZBIN & M0ERR to output FITRES file -->
         enable re-binning for makeCOV
    + write Nz x Nz cov matrix to [prefix].cov

 Dec 4 2020; 
    allow passing output fitres file as input (recycling);
    the original appended variables are excluded.

 Dec 6, 2020: write muerr_renorm to output such that sum of WGT
              in each z-bin matches 1/M0DIFERR^2.

 Dec 10 2020: remove legacy SPLITAN-summary functions; no longer
              needed with submit_batch_jobs script. Interactive
              NSPLITRAN probably won't work any more.

 Dec 11 2020: 
   + read zhel and zhelerr
   + cosmodl: split z arg -> zhel and zcmb.

 Dec 21 2020:   
   + opt_biaskcor += 1024 -> keep event if no valid biasCor; set biasCor=0.

 Jan 27 2021
   + fix few issues related to header_override
   + MXSTORE_DUPLICATE -> 200 (was 20)

 May 02 2021: new input zspec_errmax_idsample
 May 12 2021: move read_data_override call before set_CUTMASK call.
 May 24 2021: disable cuts with "CUTWIN NONE"
 May 25 2021: new debug_malloc=1 input
 Jun 02 2021: replace all errmsg with new errlog that includes
               FP_STDOUT argument.
 Jun 07 2021:
    + write full command
    + new arg SUBPROCESS_STDOUT_CLOBBER=0 to turn off default clobber
    + fix major subprocess bug; reset cut bits for REWGT and PRESCALE
    + debug_flag=68 --> muCOVscale is NOT applied to vpec part of MUERR
    + use hash table for cid_select_file & cid_reject_file.

 Jun 15 2021:
    + release change of NOT applying MUCOVSCALE to vpec part of MUERR.
      debug_flag=-68 to go back.

 Jun 16 2021: 
    + remove LEGACY table functions for SUBPROCESS
    + new input args force_realdata and select_trueIa

 Jun 29 2021: 
   + if interp_biascor_logmass=0, implement for muCOVscale
        as well as biasCor.
   + if no biasCor, disable malloc for lots of mubias arrays;
      needed to save memory for large samples used by SUBPROCESS.

 Aug 02 2021:
   + Dillon added sigint in bins determined from biascor (motivated by BS20).
       Enabled opt_biascor+=4096
       Beware of notable code refactors.

 Sep 14 2021:
   + fix subtle bug by rejecting cells where MUCOVSCALE is not defined.
   + CUTWIN varname matching previous varname replaces it, enabling
     looser cuts on command line.

 Sep 27 2021:  
   + require muCOVadd>0 to use it (function MNCHI2FUN)
   + define MINPERCELL_MUCOVSCALE 5

 Nov 24 2021: new input key prescale_simIa
 Dec 28 2021: few tweaks so that prescale works with HOSTLIB

 Jan 22 2022int REFAC_CCPRIOR;   
    + fix SUBPROCESS bug reading ref sim-input file
    + integrate REFAC_SUBPROC_STD to be default (no more debug_flag=930) 
    + increase DROPLIST array size to avoid overwrite bug

 Feb 26 2022 RK
    + tweak zspec_errmax_idsample to operate on zhelerr rather than zhderr
      because the latter includes VPECERR.

 Mar 02 2022 RK 
    + read zPRIOR[ERR] from data files if zspec_errmax_idsample>0
      so that zSPEC vs zPHOT is determined from originak zSPEC err
      and not from fitted zSPEC err.
    + new IS_SPECZ_TABLEVAR function to determine if event is specz or photoz.
    + improve debug_mucovscale to write two files: info vs. bin and 
        info vs. biasCor event.

 Mar 04 2022 :  see new DUST_FLAG

 Mar 07 2022 M.Vincenzi and R.Kessler
    + set default INPUTS.cmin/cmax/x1min/x1max to nominal SALT2 cuts,
      and add input nbinc_mucovscale with default=3 bins.
      
 Mar 17 2022: few fixes for sigint_fix 

 Mar 25 2022:
    + fix bug and read input sigint_step1
    + new input dchi2red_dsigsint to specify slope so that fewer
      fit-iterations are needed.

 Apr 18 2022: new input izbin_from_cid_file=1 (same as debug_flag=401)
 Apr 22 2022: default minos=0 (was 1) and sigint_step1=0.01 (was .05)
               --> faster fitting

 Jul 13 2022: new function crazy_M0_errors() triggers another BBC fit.
                [this fix is on hold until it can be tested]

 July 20 2022: new function print_biascor_options()

 Sep 21 2022: finally implement crazy_M0_errors() to trigger repeat fit;
              write NWARN_CRAZYERR to yaml output.

 Sep 23 2022: abort if MUCOVADD and sigmB > 0.05 since.

 Nov 16 2022: allow missing varname_pIa in biasCor/ccprior unless
              there is a CUTWIN on pIa.

 Dec 7 2022: refactor selection for sntype_select and idsample_select
             add idsurvey_select input

 Dec 13 2022;
   new sim-input keys CUTWIN_IDSAMPLE and CUTWIN_SURVEY (see HELP menu);
   refactor to call prepare_IDSAMPLE_biasCor before applying cuts to 
   real data.

 Mar 8 2023:
    write VERSION_PHOTOMETRY(type): <version>  to output tables for
    type = DATA, BIASCOR, CCPRIOR. See VERSION_PHOTOMETRY_EVENT_TYPE string.

 Mar 18 2023: replace parameter BIASCOR_MIN_CELL_PER_BIASCOR user-input
              min_per_cell_biascor

 Mar 28 2023: 
   + if simfile_biascor=NONE, disable it -> allows command-line override.
   + write biascor_nevt to output fitres file.

 May 25 2023: new function set_DUST_FLAT_biasCor() determines BS21 dust
              model if SIM_AV > 0 

 Jul 09 2023: begin refactoring to enable input model_lcfit=BAYESN
 Aug 03 2023: display CPUTIME_XXX with print_cputime() utility.
 Aug 14 2023: abort on missing varname_pIa if simfile_CCprior is set

 Dec 19 2023: begin refactor to integrate new WGT_biasCor_population() function

 Jun 24 2024: finally fix recycle feature to write correct output fitres without
              leaving duplicate CUTMASK MU MUMODEL etc ... see IS_RECYCLED

 Sep 26 2024: add PARSHIFT feature to shift value of any parameter in the
              input file.

 Dec 01 2024: fix CONTAM computation to ignore spec-confirmed subsets.
 Feb 06 2025: 
   + tune crazy_M0_errors to account for muCOVscale
   + allow up to 2 repeated fit attempts to avoid crazy M0 errors

 Mar 20 2205: replace a few SIM_TEMPLATE_INDEX>0 with SIM_TEMPLATE_INDEX!=0 ..
              because 91bg is a contaminant with SIM_TEMPLATE_INDEX = -9

 Jun 2 2025: for CUTWIN(BIASCORONLY), skip reading SIM_XXX for data 

 Aug 13 2025: add new input zrate_scale_file

 Aug 29 2025: remove restore_bug_WGTabg (oct 2023)

 Sep 03 2025: 
   + new option CUTWIN(CCPRIORONLY), analogous to CUTWIN(BIASCORONLY); not tested
   + do NOT require pIa variable for biascor to avoid false abort on LOWZ biascor.
       (in function SNTABLE_READPREP_TABLEVAR)

 Nov 10 2025
   + reverse Oct 21 2025 change for adding -M0 to mu
   + remove input M0 (or mag0) and just use M0_DEFAUT everywhere to work
     for SALT3 or BAYESN

  Feb 25 2026: make DO_H0marge a global so that FCN-iflag is set to 3 (instead of 1)
               during applyCut_chi2max(), so that probcc_beams is filled.

  Jun 18 2026: for SN_UNITE analysis:
    + increase MXFILE_XXX = 20 -> 30
    + MXCHAR_DATAFILE_STRING  8*MXPATHLEN -> 10*MXPATHLEN  [2400 -> 3000]

 Aug 05 2026 TZ Tang:
   + implement broken-alpha (two-slope) standardization: new fit params
     alpha1 (p24), dalpha1_dz (p25), x1_cen (p26). For x1 < x1_cen,
     alpha = alpha1 + z*dalpha1_dz (step model); biasCor interpolation
     uses the branch-selected per-event alpha. Feature is inactive unless
     p24/u24 is set --> exact backward compatibility when off.
   + fix fitparName typo dalpah_dlogm -> dalpha_dlogm
   + input alias alpha1= now maps to p24 (was p3, which is now dalpha_dz);
     new aliases dalpha_dz= and dbeta_dz= for p3/p4.
   + optional sigmoid smoothing of the alpha break: new param x1_tau (p27),
     default 0 = hard step; x1_tau > 0 lets the pivot float (u26=1).
     Floating x1_cen with x1_tau=0 aborts. New aliases x1_cen=, x1_tau=.
   + fix muresid_biasCor for BIASCOR_MU: use each biasCor event's own
     true alpha,beta (was one common user-input alpha,beta) so multi-node
     alpha,beta grids do not inflate muCOVscale/muCOVadd/SIGINT_ABGRID.
     BS21 dust grids unaffected. restore_bug_mucov_abg=1 -> old behavior.
   + dustflag_keep_sim_alpha=1: BS21 dust flag keeps per-event SIM_ALPHA
     (SIM_BETA still forced to p2; BS21 predicts no true SIM_BETA, but
     SIM_ALPHA is a genuine sim input). Needed so the muresid_biasCor fix
     and broken-alpha-generated biasCor grids can act on BS21 biasCor
     samples. Default 0 = legacy behavior (force SIM_ALPHA = p1 too).
   + broken alpha on: widen alpha0 bounds to [-0.05,0.40] (kept positive
     for IDEAL COVINT option); warn when a floated physics param is
     railed at or within 2*ERR of a MINUIT bound; write COV_alpha0_alpha1
     and RHO_alpha0_alpha1 to YAML output.

  Aug 14 2026 TZ Tang: new integer option opt_chi2max, default 0 = do nothing
   + chi2max without opt_chi2max -> internally opt_chi2max=1 (legacy cut)
   + opt_chi2max=2: re-score the chi2max cut once against the converged
     fit (from the full sample, so pre-fit rejects can return), then
     refit once; see rescore_chi2max().
   + opt_chi2max=3: iterate membership to a fixed point with the scoring
     denominator anchored at a full-sample fit; see iterate_chi2max().

  Aug 21 2026 RK - set default restore_sn_unite=0 to implement the subtle fix
                   in issue https://github.com/RickKessler/SNANA/issues/1699

  Nov 25 2026 RK -
    + begin testing input NPZ tables. Add INFO_DATA.IFORMAT to store format of
      input data table so that ouput FITRES table has same format.
      Reading tables and doing the fit work fine:  M0DIF(NPZ) - M0DIF(TEXT) vs. 
      zHD agrees to .1 mmag.
      The remaining challenge is the output NPZ table and what to do with all 
      the human-readable comment-mess at the top of the output FITRES (TEXT) files.

 ******************************************************/

#include "sntools.h" 
#include "sntools_cosmology.h" 
#include "sntools_table.h" 
#include <gsl/gsl_fit.h>  // Jun 13 2016
#include <sys/types.h>
#include <sys/stat.h>

#define USE_THREAD   // Sep 2020 : used in SUBPROCESS mode

#ifdef USE_THREAD
#include <pthread.h>
#endif

#define USE_LEGACY_WRITE_FITRES

// ==============================================
// define data types to track selection cuts

//#define BBC_VERSION  2
//#define BBC_VERSION  3   // Jul 3 2020: add SUBPROCESS functions
#define BBC_VERSION  4     // Sep 2020: add pthread option
#define MXTHREAD    20

#define EVENT_TYPE_DATA     1
#define EVENT_TYPE_BIASCOR  2
#define EVENT_TYPE_CCPRIOR  3
#define MXEVENT_TYPE        4


char STRING_EVENT_TYPE[MXEVENT_TYPE][12] = 
  { "NULL", "DATA", "BIASCOR", "CCPRIOR" } ;
bool USE_EVENT_TYPE[MXEVENT_TYPE];

char VERSION_PHOTOMETRY_EVENT_TYPE[MXEVENT_TYPE][MXCHAR_VERSION_PHOTOMETRY];
char BBC_CODE[MXPATHLEN];

char STRING_MINUIT_ERROR[2][8] = { "MIGRAD", "MINOS" };

#define MAXPAR_MINUIT 110  // limit for MINUIT params (Sep 10 2017)

// Jun 18 2026: increase all MXFILE_XXX from 20 -> 30
#define MXFILE_DATA     30  // max number of data files to read
#define MXFILE_BIASCOR  30  // max number of biasCor files to read
#define MXFILE_CCPRIOR  30  // max number of CCprior files to read

#define FLAG_EXEC_STOP   1
#define FLAG_EXEC_REPEAT 2
int     NCALL_SALT2mu_DRIVER_EXEC;

// Aug 2026: opt_chi2max provenance for the YAML output
bool    DID_CHI2MAX_RESCORE = false ;
int     NREJ_CHI2MAX_PASS1  = 0 ;
int     NREJ_CHI2MAX_PASS2  = 0 ;

int     GLOBAL_DEBUG_FLAG;  

// Aug 2026: opt_chi2max=3 state (fixed-point iteration on membership,
// with the SCORING error model anchored to the full-sample fit).
#define KEY_GREP_CHI2MAX_UPDATE   "chi2max_update"  // key to grep for updates
#define MXITER_CHI2MAX_RESCORE 10  // max membership iterations
int     NITER_CHI2MAX_RESCORE = 0 ;   // number of scoring iterations performed
int     NREJ_CHI2MAX_ITER[MXITER_CHI2MAX_RESCORE+2] ; // reject count per iter
bool    CONVERGED_CHI2MAX_RESCORE = false ;
bool    TWOCYCLE_CHI2MAX_RESCORE  = false ;
double *DENOM_CHI2MAX_RESCORE     = NULL ; // frozen per-event scoring muerrsq
bool   *REJ_CHI2MAX_PREV1         = NULL ; // membership_{k-1} (the fitted one)
bool   *REJ_CHI2MAX_PREV2         = NULL ; // membership_{k-2}
bool   *REJ_CHI2MAX_CURR          = NULL ; // membership_k (just scored)
double *SCORE_CHI2MAX_RESCORE     = NULL ; // chi2_score of the current iter

#define MXVAR_OVERRIDE 20

// xxx mark #define MXCHAR_DATAFILE_STRING   8*MXPATHLEN // max len of input dataFile_string
#define MXCHAR_DATAFILE_STRING  10*MXPATHLEN // max len of input dataFile_string

// Maximum number of bins
// Note that 5D biasCor array would take 30*20*20*5*5 = 300,000
// So instead we define a linear array of 50,000 to take less memory,
// especially if we need to raise some of the MAXBIN_ later.
#define MAXBIN_z              85  // 50->85 on 9/11/2017
#define MAXBIN_LOGMASS        25  // Aug 2019
#define MAXBIN_BIASCOR_FITPAR 50  // for biasCor map variables x1,c
#define MAXBIN_BIASCOR_ALPHA   2  // for biasCor map
#define MAXBIN_BIASCOR_BETA    2  // for biasCor map
#define MAXBIN_BIASCOR_GAMMADM 2  // for biasCor map
#define MAXBIN_BIASCOR_1D  500000  // max on total 5D bins for {a,b,z,x1,c}
#define MINPERCELL_BIASCOR_RMS 10  // min per cell for biasCor RMS (not used)
#define MINPERCELL_MUCOVSCALE  5  // min per cell for MUCOVSCALE

// shorter names for local declarations
#define MXz   MAXBIN_z
#define MXm   MAXBIN_LOGMASS
#define MXa   MAXBIN_BIASCOR_ALPHA
#define MXb   MAXBIN_BIASCOR_BETA
#define MXg   MAXBIN_BIASCOR_GAMMADM
#define MXpar MAXBIN_BIASCOR_FITPAR 

#define MXFIELD_OVERLAP  30  // max number of overlapping fields for event

// define biasCor mask-options for user input opt_biascor
#define MASK_BIASCOR_1DZAVG   1     // bit0: interp MUBIAS vs. z (1D), WGT=1
#define MASK_BIASCOR_1DZWGT   2     // bit1: idem, but  WGT=1/muerr^2
#define MASK_BIASCOR_1DZ      4     // bit2: OR of above
#define MASK_BIASCOR_1D5DCUT  8     // bit3: 1DZWGT, but apply 5D cut (test) 
#define MASK_BIASCOR_5D      16     // bit4: 5D map of biasCor
#define MASK_BIASCOR_MUCOVSCALE   32     // bit5: apply MUCOVSCALE vs. z
#define MASK_BIASCOR_SAMPLE  64     // bit6: biasCor vs. IDSAMPLE
#define MASK_BIASCOR_MU     128     // bit7: bias on MU instead of mB,x1,c
#define MASK_BIASCOR_COVINT 256     // bit8: biasCor-covint(3x3) x SCALE
#define MASK_BIASCOR_SIGINT_SAMPLE 512  // bit9: sigint(biasCor) vs. IDSAMPLE
#define MASK_BIASCOR_noCUT  1024    // do NOT reject event if no biasCor
#define MASK_BIASCOR_DEFAULT  MASK_BIASCOR_5D + MASK_BIASCOR_MUCOVSCALE + MASK_BIASCOR_SAMPLE
#define MASK_BIASCOR_MAD    2048 // bit11: median instead of rms in COV scale
#define MASK_BIASCOR_MUCOVADD 4096 // bit12: use error floor for error tuning


#define USEMASK_BIASCOR_COVFIT 1
#define USEMASK_BIASCOR_COVINT 2
#define USEMASK_BIASCOR_COVTOT 3
#define USEMASK_BIASCOR_ZMUERR 4 // include zMUERR(VPECERR) 

#define MASK_CCPRIOR_FUNDMU_GAUSS  1  // Apprimate PDF(DMU) with Gaussian
#define MASK_CCPRIOR_FUNDMU_INTERP 2  // interp sim PDF(DMU); beware, does not preserve integral over PDF
#define MASK_CCPRIOR_FUNDMU_UPDATE 4    // update each fit iter using alpha, beta (default is fixed prior)
#define MASK_CCPRIOR_FUNDMU_LEGACY 128  // use legacy mode: only z bins, a,b = user p1,p2 ...
#define OPT_CCPRIOR_LEGACY    MASK_CCPRIOR_FUNDMU_LEGACY
#define OPT_CCPRIOR_DEFAULT   MASK_CCPRIOR_FUNDMU_GAUSS + MASK_CCPRIOR_FUNDMU_UPDATE


#define IFLAG_DUPLICATE_IGNORE 0
#define IFLAG_DUPLICATE_ABORT  1
#define IFLAG_DUPLICATE_AVG    2  // use weighted avg of SALT2 fit par.
#define MXSTORE_DUPLICATE   5000  // abort if more than this many
#define MXSET_DUPLICATE     20   // abort if more than this many per dupl set

#define MUERR_FITWGT0  8888.8  // MUERR-> this value in fit for FITWGT0 option
#define STRING_FITWGT0 "FITWGT0"

#define MUDIFERR_EMPTY 999.0   // if no events in bin, set error to 999
#define MUDIFERR_ZERO  666.0   // if MUDIFFERR=0, set to 666

int NWARN_MUDIFERR_ZERO ;
int NWARN_MUDIFERR_EMPTY ;
int NWARN_CRAZYERR[4];

FILE *FP_STDOUT ;  // direct stdout to screen (stdout) or log file
char PATH_SNDATA_ROOT[MXPATHLEN];

// define FITRES var names for misc variables
#define VARNAME_VPEC       "VPEC"
#define VARNAME_VPECERR    "VPECERR" 
#define VARNAME_VPECERR2   "VPEC_ERR"
#define VARNAME_zHD        "zHD"
#define VARNAME_zHDERR     "zHDERR"
#define VARNAME_zHEL       "zHEL"
#define VARNAME_zHELERR    "zHELERR"
#define VARNAME_zCMB       "zCMB"
#define VARNAME_zCMBERR    "zCMBERR"
#define VARNAME_LOGMASS    "HOST_LOGMASS"
#define VARNAME_LOGSFR     "HOST_LOGSFR"
#define VARNAME_LOGsSFR    "HOST_LOGsSFR"
#define VARNAME_COLOR      "HOST_COLOR"

#define VARNAME_IZBIN    "IZBIN"
#define VARNAME_dmu      "dmu"

#define VARNAME_SALT2_mB       "mB"
#define VARNAME_SALT2_mx       "mx"
#define VARNAME_SALT2_x1       "x1"
#define VARNAME_SALT2_c        "c"
#define VARNAME_SALT2_mu       "mu"
#define VARNAME_BAYESN_theta   "theta"
#define VARNAME_BAYESN_AV      "AV"
#define VARNAME_BAYESN_mu      "mu"


// B.P.Done - split things like "BIASCOR_MINVAL_LCFIT" into two  
// BIASCOR_MINVAL_SALT & BIASCOR_MINVAL_BAYESN
// Make OG BIASCOR_MINVAL_LCFIT into a global variable set based on ismodel SALT/Bayesn

// hard wire bins to store biasCor 


//                                    mB    x1     c
double  BIASCOR_MINVAL_SALT2[3]  = {  5.0, -4.0, -0.30 } ; // for SALT2/3 ! 
double  BIASCOR_MAXVAL_SALT2[3]  = { 30.0, +4.0, +0.50 } ;
double  BIASCOR_BINSIZE_SALT2[3] = { 25.0,  0.5,  0.05 } ;
char    BIASCOR_NAME_SALT2[3][8] = { VARNAME_SALT2_mB, VARNAME_SALT2_x1, VARNAME_SALT2_c };

double  BIASCOR_MINVAL_BAYESN[3]  = { -9.0, -4.0, +0.00 } ;
double  BIASCOR_MAXVAL_BAYESN[3]  = { -9.0, +4.0, +1.00 } ;
double  BIASCOR_BINSIZE_BAYESN[3] = { -9.0,  0.5,  0.10 } ; //0.1 for now 
char    BIASCOR_NAME_BAYESN[3][8] = { VARNAME_BAYESN_mu, VARNAME_BAYESN_theta, VARNAME_BAYESN_AV} ;
double  SIM_ABG_BAYESN  = 1.0;   // dummy values for SALT2 alpha, beta, gamma

double  BIASCOR_MINVAL_LCFIT[3]  ; //Set to either SALT2 or BAYESN values
double  BIASCOR_MAXVAL_LCFIT[3]  ;
double  BIASCOR_BINSIZE_LCFIT[3] ;
char    BIASCOR_NAME_LCFIT[4][8] ; // extend to allow MU

int     BIASCOR_MINSUM           = 10 ; // at least this many summed in 3x3x3
double  BIASCOR_SNRMIN_SIGINT    = 60. ; //compute biasCor sigInt for SNR>xxx


/* Number of "cosmological" and "SN" parameters  */
#define MXCOSPAR 30  // 22->24 (July 9 2018)

/* Maximum number parameters (must be >=MAXZBIN+MXCOSPAR) */
#define MAXPAR  MAXBIN_z+MXCOSPAR  // RK: compute instead of hard-wire at 30

/* Minimum SN in a bin for bin to be used in fitting */
#define MINEVT_PER_ZBIN_DEFAULT 1

/* Minimum eigenvalue for cov matrix */
#define EIGMIN_COV 0.0001

/* Nominal M0 */
#define M0_DEFAULT_SALT2  -30.0   
#define M0_DEFAULT_BAYESN   0.0   
double  M0_DEFAULT;

// options for uM0
#define M0FITFLAG_CONSTANT     0 // global constant M0 (not floated)
#define M0FITFLAG_ZBINS_FLAT   1 // float constant M0 in each zbin
#define M0FITFLAG_ZBINS_INTERP 2 // idem, but interpolate between z-bins

// max number of sntype to select
#define MXSNTYPE 20

// max number of random split jobs (RK - July 10, 2012)
#define MXSPLITRAN 1000

// B.P.Done - maaayy need to add something here for indices?

// define indices for fit parameters
#define NLCPAR    3  // mB,x1,c
#define INDEX_d   0  // mB for SALT2, MU for BayeSN
#define INDEX_s   1  // generic stretch; x1 for SALT, theta1 for BAYESN
#define INDEX_c   2  // generic colour; c for SALT, AV for BAYESN
#define INDEX_mu  3  // final  mu used in fit (Trip formula or mu)

#define INDEX_z   5  // for internal flags,  not for arrays

#define MXSELECT_VAR 20 // max number of CUTWIN or PARSHIFT keys


#define MXCHAR_LINE 2000 // max character per line of fitres file


// define CUTBIT for each type of cut (lsb=0)
// (bit0->1, bit4->16, bit6->64, bit8->256, bit10->1024,  bit12 --> 4096
#define CUTBIT_z          0    //  CUTMASK=1: zmin - zmax cut
#define CUTBIT_s         1    //   CUTMASK=2: x1min-x1max cut (or cut on BAYESN theta)
#define CUTBIT_c          2    //  CUTMASK=4: cmin - cmax cut (or cut on BAYESN AV)
#define CUTBIT_logmass    3    //  CUTMASK=8: logmass cut
#define CUTBIT_sntype     4    //  sntype cut 
#define CUTBIT_HOST       5    //  required host info
#define CUTBIT_CUTWIN     6    //  user-CUTWIN 
#define CUTBIT_BADERR     7    //  a fit param error is <=0
#define CUTBIT_BADCOV     8    //  bad COV for a fit param
#define CUTBIT_MINBIN     9    //  z-bin with too few to fit 
#define CUTBIT_SPLITRAN  10    //  random subsample for NSPLITRAN
#define CUTBIT_SIMPS     11    //  SIM event from pre-scale 
#define CUTBIT_BIASCOR   12    //  CUTMASK=4096:  valid biasCor (data only)
#define CUTBIT_zBIASCOR  13    //  BIASCOR z cut
#define CUTBIT_sBIASCOR  14    //  BIASCOR x1 cut
#define CUTBIT_cBIASCOR  15    //  BIASCOR c cut
#define CUTBIT_TRUESNIa  16    //  true SNIa 
#define CUTBIT_TRUESNCC  17    //  true !SNIa (i.e., SNCC,SNIax, etc ...)
#define CUTBIT_NMAXCUT   18    //  NMAX-sample cut
#define CUTBIT_DUPL      19    //  duplicate 
#define CUTBIT_IDSAMPLE  20    //  IDSAMPLE
#define CUTBIT_IDSURVEY  21    //  IDSURVEY from SURVEY.DEF file
#define CUTBIT_CHI2      22    //  chi2 outlier (data only)
#define CUTBIT_CID       23    //  for specifying a list of cids to process
#define CUTBIT_FIELD     24    //  see fieldlist= input
#define MXCUTBIT         26  

#define CUTVAL_NONE   -9999.88  // initialize CUTVAL to this value

#define DOFLAG_SELECT_IGNORE  0 // do not apply CUTWIN
#define DOFLAG_SELECT_APPLY   1 // apply CUTWIN
#define DOFLAG_SELECT_FITWGT0 2 // do not apply CUTWIN; deweight instead 

#define dotDashLine "-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-" 
#define dashLine    "- - - - - - - - - - - - - - - - - - - - - - - - - - - - "

#define MAXFITITER 20             // max number of fit iterations
#define FITFLAG_DONE         0    // no more fits
#define FITFLAG_CHI2         1    // repeat fit with nominal chi2
#define FITFLAG_2LOGSIGMA    2    // repeat fit with chi2 + 2log(sigma)

#define MAXMUBIN 20

#define NCOSPAR 4  // size of cosPar array (OL,Ok,w0,wa)

#define MXNUM_SAMPLE  25  // max number of SURVEY/FIELD samples (max IDSAMPLE)
#define MXCHAR_SAMPLE 300 // max string length of sample name
#define USERFLAG_SURVEYGROUP_SAMPLE  1  // bookkeeping for biasCor IDSAMPLE
#define USERFLAG_FIELDGROUP_SAMPLE   2  // substring FIELD spec for groups
#define USERFLAG_FIELDLIST_SAMPLE    3  // exact FIELD name for all fields and overlaps (Jun 2026)
#define AUTOFLAG_SURVEYGROUP_SAMPLE  4  // survey automatically added
#define USERFLAG_IGNORE_SAMPLE       6  // ignore this sample


// ---------------------
double LOGTEN  ;

// define CUTBIT and CUTMASK variables to determine events to
// reject, and to track statistics.
int  NSTORE_CUTBIT[MXEVENT_TYPE][MXCUTBIT] ;
int  CUTMASK_LIST[MXCUTBIT];          // ERRMASK for each bit
char CUTSTRING_LIST[MXCUTBIT][40];    // text definition per cut
int  *CUTMASK_POINTER[MXEVENT_TYPE];
short int  *IDSAMPLE_POINTER[MXEVENT_TYPE];
int  *SIM_TEMPLATE_INDEX_POINTER[MXEVENT_TYPE];
int  *NALL_CUTMASK_POINTER[MXEVENT_TYPE];
int  *NPASS_CUTMASK_POINTER[MXEVENT_TYPE];
int  *NREJECT_CUTMASK_POINTER[MXEVENT_TYPE];

int  NPASS_CUTMASK_BYSAMPLE[MXEVENT_TYPE][MXNUM_SAMPLE]; // 9.18.2021
int  NREJECT_CUTWIN_BYSAMPLE[MXEVENT_TYPE][MXNUM_SAMPLE]; // May 2025
int  NREJECT_BIASCOR_BYSAMPLE[MXNUM_SAMPLE]; // track biascor reject for data

int MAXSN ;
int NJOB_SPLITRAN; // number of random split-jobs

int    NSIMDATA, NSIMIa, NSIMCC ;  // to implement prescale_sim[Data,Ia,CC]
double PIFAC; 

bool  DO_H0marg;
// ----------- TYPEDEF STRUCTURES -------------

typedef struct {
  int    NEVT_BIASCOR;
  double VAL[NLCPAR+1] ;     // bias value on mB,x1,c ... and mu
  double ERR[NLCPAR+1] ;     // error on above
  double RMS[NLCPAR+1] ;     // RMS spread of biasCor
} FITPARBIAS_DEF ;


typedef struct {
  int    *IZ,  *IMU, *IC, *IS, *I3D, *I3D_NN;
  double *DMU, *PROB, *MUBIAS;
  double *MUMODEL;    // store to avoid re-computing
  double COSPAR[10];  // store cos params used to compute MUMODEL
} PROB_CCPRIOR_DEF ;  // Jul 29 2025


// Jun 4 2019: define general data structure for DATA,BIASCOR,CCPRIOR
typedef struct {
  int  EVENT_TYPE ;      // DATA, BIASCOR, or CCPRIOR
  char INPUT_FILE[MXFILE_DATA][MXCHAR_FILENAME]; // input file name(s)
  int  NVAR[MXFILE_DATA];   // number of variables read per file
  char **VARNAMES_LIST[MXFILE_DATA];  // varnames per [file][ivar]

  // global counters
  int  LEN_MALLOC ;      // total number of lines in file = max for malloc
  int  NSN_ALL ;         // total number of SN rows read from file
  int  NSN_PASSCUTS ;    // total number passing cuts
  int  NCONTAM_PASSCUTS;  // contaminaton passing cuts:  CC, PecIA, AGN ...
  int  NSN_SPECIA;       // Number of spec-confirmed SNIa (force_probcc=0)
  int  NSN_REJECT;       // number rejected by cuts
  int  NSN_CUTBIT[MXCUTBIT]; // number cut per CUTBIT

  int  EVENT_RANGE[MXFILE_DATA][2]; // first/last event for each data file

  // variables read directly from table file.
  // use float to save memory, particularly for biasCor.
  char   **name, **field ;
  float  *fitpar[NLCPAR+1], *fitpar_err[NLCPAR+1], *x0, *x0err, *mu, *muerr ;
  float  *COV_x0x1, *COV_x0c, *COV_x1c ;
  float  *zhd,     *zcmb,    *zhel,    *zprior,    *vpec ;
  float  *zhderr,  *zcmberr, *zhelerr, *zpriorerr, *vpecerr, *zmuerr  ;
  float  *host_logmass, *host_logsfr, *host_logssfr, *host_color ;
  float  *pIa, *snrmax ;
  short int  *IDSURVEY, *SNTYPE, *OPT_PHOTOZ, *IDFIELD ; 
  bool   *IS_PHOTOZ, *IS_SPEC_CONFIRMED ;
  float  *fitpar_ideal[NLCPAR+1], *x0_ideal, *peakmjd ;

  // SIM_[PROPERTY] read from table file
  short int *SIM_TEMPLATE_INDEX, *SIM_ZFLAG ;
  float *SIM_ALPHA, *SIM_BETA, *SIM_GAMMADM;
  float *SIM_WGT_POPULATION ;
  float *SIM_X0, *SIM_FITPAR[NLCPAR+1], *SIM_AV; 
  float *SIM_ZCMB, *SIM_VPEC, *SIM_MU;
  float *SIM_MUz ; // calculated SIM_MU at observed redshift

  // scalar flags & counters computed from above
  bool   IS_DATA, IS_SIM ;
  int    DOFLAG_CUTWIN[MXSELECT_VAR];   // flag to apply each cutwin
  int    DOFLAG_PARSHIFT[MXSELECT_VAR]; // flag to apply each PARSHIFT
  int    ICUTWIN_GAMMA;           // CUTWIN index for gamma-variable
  int    ICUTWIN_VARNAME_PIA ;      // CUTWIN index for varname_pIa
  int    IVAR_VPEC, IVAR_SIM_VPEC, IVAR_OPT_PHOTOZ ; // logicals
  int    IVAR_ZPRIOR;
  int    IVAR_SNTYPE, IVAR_SIM_GAMMADM;
  int    IVAR_pIa[MXFILE_DATA]; // track this variable for each file 
  bool   REQUIRE_pIa;           // logical depends on event type

  int    NSN_PER_SURVEY[MXIDSURVEY] ;
  float  zMIN_PER_SURVEY[MXIDSURVEY] ;
  float  zMAX_PER_SURVEY[MXIDSURVEY] ;

  // quantities determined from table var
  float     *CUTVAL[MXSELECT_VAR];  // used only to make cuts.

  short int *IZBIN, *IDSAMPLE, *IDSAMPLE_TEMP ;
  short int *NUPD_SORT_IDSAMPLE ;
  int       *CUTMASK, *IMUCOV ;
  float     *mumodel;

  // covariance matrix(mB,x1,c)
  bool   *warnCov;
  float  ***covmat_fit ; // covmat from LCfit (no intrinsic scatter)
  float  ***covmat_tot ; // fit + intrinsic scatter matrix
  int     NCOVFIX;

} TABLEVAR_DEF ;


typedef struct { double VAL[NLCPAR][NLCPAR]; } COV_DEF ;

typedef struct {
  // parameters used for bias correction
  double z, host_logmass, alpha, beta, gammadm, FITPAR[NLCPAR+1];
  int idsample ;  //specifies SURVEY/FIELDGROUP
} BIASCORLIST_DEF ;


typedef struct {
  int    nbin;
  double lo[MXz] ;      // min in each bin
  double hi[MXz] ;      // max in each bin
  double avg[MXz];      // avg used for interpolation
  double binSize ;
  int    n_perbin[MXz] ;
  char   varName[20];
} BININFO_DEF ;

typedef struct  {      
  int ia_min, ia_max, ib_min, ib_max, ig_min, ig_max ;
  double WGT[MXa][MXb][MXg];
} INTERPWGT_AlphaBetaGammaDM ;
 

#define MX3DMAP_CCPRIOR MXz*6*4 // Max of Nz bins X Nc bins X Nstretch bins

typedef struct {
  // things fixed at start
  BININFO_DEF  ZBIN, CBIN, SBIN ; // Jul 30 2025: add CBIN and SBIN
  BININFO_DEF  DMUBIN ;
  int IDMAP3D, NBIN3D, NBIN_PER_VAR[10] ;   // Jul, 2025 
  int NCC3D[MXNUM_SAMPLE][MX3DMAP_CCPRIOR]; // Nevt in each 3D cell 
  short int IZ3D[MX3DMAP_CCPRIOR], IC3D[MX3DMAP_CCPRIOR], IS3D[MX3DMAP_CCPRIOR];

  // things that vary in fit
  double    alpha, beta, gammadm, M0 ;
  double    cosPar[NCOSPAR] ;

  // PDF along DMU, in each z bin and in each FITCLAS(Ib,II,CC)
  double DMUPDF[MXNUM_SAMPLE][MX3DMAP_CCPRIOR][MAXMUBIN]; 
  int    NDMUPDF[MXNUM_SAMPLE][MX3DMAP_CCPRIOR][MAXMUBIN]; 

  // MEAN and RMS of DMU in each z-bin, to approximate Gaussian
  double DMUAVG[MXNUM_SAMPLE][MX3DMAP_CCPRIOR] ;
  double DMURMS[MXNUM_SAMPLE][MX3DMAP_CCPRIOR] ;
  bool   ISPRIOR_FLAT[MXNUM_SAMPLE][MX3DMAP_CCPRIOR];

  // CC params used in Hlozek 2011
  double H11_fitpar[10] ;  
} MUZMAP_DEF ;


// define CELL-INFO for multi-dimensional storage of biasCor.
// Actual biasCor stored elsewhere, since different kinds of
// info are stored.
typedef struct {
  // define 1D info separately for each dimension
  BININFO_DEF BININFO_z ;             // redshift bining
  BININFO_DEF BININFO_m ;             // logmass bining 
  BININFO_DEF BININFO_LCFIT[NLCPAR] ; // binning for mB, x1, c

  // collapse 5D space (a,b,z,x1,c)  into 1D space
  int     NCELL ;  // number of cells to store info 
  int     MAPCELL[MXa][MXb][MXg][MXz][MXm][MXpar][MXpar]; // J1D=0 to NCELL-1

  // define arrays which depend on SURVEYGROUP/FIELDGROUP sub-sample
  bool    *USE;                 // T -> enough events in cell to use
  int     *NperCell ;           // Number of events in each cell, vs. J1D
  double  *WperCell;            // population-weighted sum per cell (Dec 2023)
  double  *AVG_z;               // wgt-avg z in each cell, vs J1D
  double  *AVG_m;
  double  *AVG_LCFIT[NLCPAR];   // idem for mB,x1,c, vs. J1D

  double   **WGT_POP; // population weight (Jun 2026)
  double   **ABSPULL; //used only for MUCOVSCALE MAD option
  double   **PULL ;   // May 2023 : allow std(PULL) instead of 1.48 * MAD(ABSPULL)
  double   **MURES; //used only for MUCOVSCALE MAD option
  double   **MUCOV; //used only for MUCOVSCALE MAD option

} CELLINFO_DEF ;




typedef struct {

  // WARNING: update copy_IDSAMPLE_biasCor for each new item

  // group of fields: e.g, '82N'
  char NAME_FIELDGROUP[MXCHAR_SAMPLE] ; 

  // group of surveys: e.g.,CSP+CFA
  char NAME_SURVEYGROUP[MXCHAR_SAMPLE]; 

  // string-option for each sample (user-defined binning)
  char STRINGOPT[MXCHAR_SAMPLE];

  bool IS_PHOTOZ ;

  // Full name of each sample. e.g, 'SDSS(82N)'
  char NAME[MXCHAR_SAMPLE];  // full name of sample
  int  IDSURVEY;             // int ID of survey for this sample

  int  NSN[MXEVENT_TYPE]; // per DATA, BIASCOR, CCPRIOR

  // Dec 2017: store sparse list of rows for each IDSAMPLE with cuts
  int  NBIASCOR_CUTS;
  int *IROW_CUTS ;  // points to rawdata biasCor row  
  double zMIN_DATA ; // zMIN among data in SAMPLE
  double zMAX_DATA ; // zMAX among data in SAMPLE

  
  // define CELLINFO [ranges and Nbin]
  double  BINSIZE_REDSHIFT, RANGE_REDSHIFT[2]; 
  double  BINSIZE_LOGMASS,  RANGE_LOGMASS[2]; 
  double  BINSIZE_FITPAR[NLCPAR] ;

  int DOFLAG_SELECT ;  // 1 --> select this sample for fit (default=all)
  int DOFLAG_BIASCOR ; // 1 --> apply biasCor to this sample

  int IFLAG_ORIGIN ; // see USERFLAG_XXX

  // WARNING: update copy_IDSAMPLE_biasCor for each new item
  
} SAMPLE_INFO_DEF ;


struct {
  TABLEVAR_DEF TABLEVAR;

  int IFORMAT;  // indicates TEXT[.gz] or NPZ input table -> determines output table format

  double *mumodel, *M0, *mu, *muerr, *muerr_renorm, *muerr_raw, *muerr_vpec;
  double *mures, *mupull;
  double *muerr_last, *muerrsq_last, *sigCC_last, *sqsigCC_last ;
  double *muCOVscale_calc, *muCOVscale, *muCOVadd, *muBias, *muBiasErr, *muBias_zinterp; 
  double *chi2, *probcc_beams;
  double **fitParBias;
  int *nevt_biascor; 

  bool *set_fitwgt0; // flag to set fit wgt=0 by setting MUERR to large value
  bool *set_fitwgt0_cutwin; // Aug 2026: subset of set_fitwgt0 produced by
                            // CUTWIN(FITWGT0); preserved by opt_chi2max

  // before fit, store bias[isn][ialpha][ibeta][igammadm]
  FITPARBIAS_DEF ****FITPARBIAS_ALPHABETA ; 
 
  // before fit, store muCOVscale and muCOVadd at each alpha,beta,gamma bin
  double ****MUCOVSCALE_ALPHABETA ; 
  double ****MUCOVADD_ALPHABETA ;
  short int ****I1D_MUCOVSCALE ;

  float MEMORY;  // Mbytes

  // Nov 2020: add data-override info
  int  NVAR_OVERRIDE;
  char **VARNAMES_OVERRIDE ;           // list of override varnames
  float *PTRVAL_OVERRIDE[MXVAR_OVERRIDE]; // pointers to override values
  int  *IVAR_OVERRIDE_OUTPUT_INVMAP;  // map ivar_out to ivar_over

  float *PTRVAL_PARSHIFT[MXSELECT_VAR]; // pointers to values with parshift 
  int  *IVAR_PARSHIFT_OUTPUT_INVMAP;  // map ivar_out to ivar_parshift

  bool USE_IZBIN_from_CIDFILE ;
  int *IZBIN_from_CIDFILE; // Apri 2022
  int  NCHANGE_IZBIN;  // Number of events with IZBIN change

  int  NFIELD_TOT; // total number of distinct fields
  char FIELD_LIST[MXFIELD_OVERLAP][40]; // sparse list of all fields
  
  // CCPRIOR info
  PROB_CCPRIOR_DEF PROB_CCPRIOR;  // Jul 29 2025

} INFO_DATA;


struct {

  TABLEVAR_DEF TABLEVAR ;
  int ILCPAR_MIN, ILCPAR_MAX ; // either mB,x1,c  OR just mu

  int  NDIM;     // number of dimensions for biasCor e.g., 1, 5, 7
  char STRING_PARLIST[20]; // e.g., z,x1,c,a,b
  bool DUST_FLAG ;  // True for dust-based model using nbin_beta=1

  // alpha,beta,z binning
  int8_t  *IA, *IB, *IG; // store alpha,beta,gamma index for each event
  int8_t  *IZ, *iz ;     // store redshift index for each event

  BININFO_DEF BININFO_SIM_ALPHA ; 
  BININFO_DEF BININFO_SIM_BETA ;
  BININFO_DEF BININFO_SIM_GAMMADM ;
  double      GAMMADM_OFFSET ;

  // bias in 5D cells, for each fitPar (mB,x1,c)
  // 5D cells are defined vs. J1D = 0 to CELLINFO_MUCOVSCALE.NCELL-1
  FITPARBIAS_DEF  **FITPARBIAS ;  // vs. SAMPLE and 5D cell

  // for biasCor sample; needed to determine bias on sigma_mu
  double SIGINT_ABGRID[MXNUM_SAMPLE][MXa][MXb][MXg] ; 
  double SIGINT_AVG;            // averaged over a,b bins
  
  // define intrinsic scatter matrix 
  int     NEVT_COVINT[MXNUM_SAMPLE][MXz][MXa][MXb][MXg] ;
  double  SUMWGT_COVINT[MXNUM_SAMPLE][MXz][MXa][MXb][MXg] ;  
  COV_DEF COVINT[MXNUM_SAMPLE][MXz][MXa][MXb][MXg] ;
  COV_DEF COVINT_AVG[MXNUM_SAMPLE];  // avg over a,b,z (for printing)
  BININFO_DEF zCOVINT;

  // define bias-scale on muCOV (use float to save memory)
  float **MUCOVSCALE ; 
  float **MUCOVADD ;

  // wgted-avg redshift  corresponding to each M0 offset (for M0 outfile)
  double zM0[MXz];
  
  float MEMORY;  // Mbytes

  // diagnostic arrays if "write biascor" option is set
  float  *muerr_raw, *muerr, *mu, *mures ;
  int    *J1D_COV;

  // Jan 2025: store spare list of rows passing SNRMIN_SIGINT cut
  int NCUT_SNRMIN_SIGINT;
  int *IROW_SNRMIN_SIGINT ;
  
} INFO_BIASCOR;


struct {
  TABLEVAR_DEF TABLEVAR;       // entire file
  TABLEVAR_DEF TABLEVAR_CUTS;  // subset passing cuts (to free above memory)

  // flags transferred from INPUTS
  int  USE ;      // use sim CC as prior
  int  USEH11 ;   // use Hlozek CC prior if simfile_ccprior='H11'
  bool USE_IDSURVEY[MXIDSURVEY]; // set True/False for each IDSURVEY

  FITPARBIAS_DEF  ****FITPARBIAS_ALPHABETA ;
  FITPARBIAS_DEF  ****FITPARBIAS_ALPHABETA_CUTS ;

  // computed quantities
  MUZMAP_DEF  MUZMAP ;
  double PCC_biasCorScale[MXNUM_SAMPLE] ; // scale Prob_CC due to biasCor cut

  float MEMORY;  // Mbytes
  
  int I3D_NEVTMAX; // 3D index with most events (for print diagnostics)
  int I3D_FLAT ;   // 3D index for bin with flat prior (for print diag)

  // PROB(DMU) info
  PROB_CCPRIOR_DEF PROB_CCPRIOR;  // Jul 29 2025


  int IZ_NEVTMAX;  // legacy var to remove later

} INFO_CCPRIOR;


// ------------ GLOBAL STRUCTURES ----------------

CELLINFO_DEF *CELLINFO_BIASCOR ;  
CELLINFO_DEF *CELLINFO_MUCOVSCALE ; 
CELLINFO_DEF *CELLINFO_MUCOVADD ;


// misc global info about data, broken down by survey
struct {
  int    NEVT_PER_SURVEY[MXIDSURVEY];
  double zMIN[MXIDSURVEY];
  double zMAX[MXIDSURVEY];

  double sigint_fix[MXIDSURVEY]; // see siginit_fix input (7.05.2018)
  double sqsigint_fix[MXIDSURVEY];
  
} SNDATA_INFO ;



int  ONE_SAMPLE_BIASCOR ;  // flag to lump all samples into one biasCor
int  NSAMPLE_BIASCOR;
int  NSAMPLE_BIASCOR_NOZBIN ;
SAMPLE_INFO_DEF SAMPLE_BIASCOR[MXNUM_SAMPLE];
SAMPLE_INFO_DEF SAMPLE_BIASCOR_TEMP[MXNUM_SAMPLE]; // for sorting (Feb 11 2026)

struct {
  // info translated directory from user input strings
  // surveygroup_biascor & fieldgroup_biascor

  // - - - - - - - - - - - - - - - - -
  // user-defined fieldGroups
  int  NFIELDGROUP_USR ;
  char FIELDGROUP_LIST[MXNUM_SAMPLE][MXCHAR_SAMPLE];
  char FIELDGROUP_OPTLIST[MXNUM_SAMPLE][MXCHAR_SAMPLE]; // e.., 'zbin=.04'
  bool FIELDGROUP_MATCH_EXACT[MXNUM_SAMPLE]; 

  // user-defined survey groups
  int  NSURVEYGROUP_USR ; // number of user-specified survey groups
  int  NSURVEYGROUP_TOT ; // total number, including auto-generated groups
  char SURVEYGROUP_LIST[MXNUM_SAMPLE][MXCHAR_SAMPLE]; // comma-separated list
  char SURVEYGROUP_OPTLIST[MXNUM_SAMPLE][MXCHAR_SAMPLE]; // e.g., 'zbin=.04'

  // IDSURVEY list per SURVEYGROUP
  int NSURVEY_PER_GROUP[MXNUM_SAMPLE];
  int IDSURVEYGROUP_LIST[MXNUM_SAMPLE][MXNUM_SAMPLE];

  // min & max for alpha & beta (Dec 2016)
  double ALPHA_MIN, ALPHA_MAX, BETA_MIN, BETA_MAX;
} INPUTS_SAMPLE_BIASCOR ;


#define MXPROBCC_ZERO 40
struct {
  bool USE ;
  char str_type_list[100];        // e.g., 119,120
  char str_idsurvey_list[200];   // e.g., CFA3,CFA4,CSP

  int  ntype, nidsurvey;
  int  type_list[MXPROBCC_ZERO];      // integer types
  int  idsurvey_list[MXPROBCC_ZERO];  // integer IDSURVEYs
} INPUTS_PROBCC_ZERO ;



// Dec 2022: define struct to hold list of integer values to select
#define MXID_SELECT 100 
typedef struct {
  char SELECT_STRING[60] ; // e.g., 2+3+4 or 2,3,4
  char KEYNAME[60];         // name of input key; e.g, 'idsample_select'
  char VARNAME_TABLE[60];   // column varname in FITRES table
  int  NID ;
  int  IDLIST[MXID_SELECT];	    
} SELECT_LIST_DEF ;

#define MXVARNAME_MISSING 10
struct {
  int    ndef ; 
  char   *varname_list[MXVARNAME_MISSING];
  bool   wildcard[MXVARNAME_MISSING];
} INPUTS_VARNAME_MISSING; // extracted from input append_varname_missing='xxx'



#define ORDER_ZPOLY_COVMAT 3   // 3rd order polynom for intrinsic scatter cov.
#define MXSURVEY_ZPOLY_COVMAT 10 

// Sep 26 2024: define type def struct to select multiple variables for
//   CUTWIN, PARSHIFT, ...
typedef struct {
  int    NVAR ;  // size of lists
  char   NAME_LIST[MXSELECT_VAR][MXCHAR_VARNAME];
  double RANGE_LIST[MXSELECT_VAR][2]; // read either RANGE (min & max) ...
  double VAL_LIST[MXSELECT_VAR];      // or single value
  
  bool  L_RDFLAG_LIST[MXSELECT_VAR] ;        // T=> read, 0=> use existing var
  bool  L_ABORTFLAG_LIST[MXSELECT_VAR] ;     // T=> abort if var does not exist
  bool  L_DATAONLY_LIST[MXSELECT_VAR] ;      // T=> cut on real or sim data 
  bool  L_BIASCORONLY_LIST[MXSELECT_VAR];    // T=> cut on biasCor only
  bool  L_CCPRIORONLY_LIST[MXSELECT_VAR];    // T=> cut on CCPRIOR only
  bool  L_DISABLE;                      // T=> command line override to disable all 

  // for CUTWIN only:
  bool  L_FITWGT0_LIST[MXSELECT_VAR];        // T=> MUERR->888 instead of CUTWIN
  
  int   NIDSAMPLE[MXSELECT_VAR];
  int   NIDSURVEY[MXSELECT_VAR];
  int   IDSAMPLE_LIST[MXSELECT_VAR][20];
  int   IDSURVEY_LIST[MXSELECT_VAR][20];
  
  bool  APPLY_pIa ; // // T => apply action to pIa variable

} SELECT_VAR_DEF ;


#define MXZBIN_ZRATE_SCALE 200
typedef struct {
  char file[200];
  int  nzbin;
  double redshift_list[MXZBIN_ZRATE_SCALE];
  double scale_list[MXZBIN_ZRATE_SCALE];
} ZRATE_SCALE_DEF ;

// --------------------------------
// store values from input file and from command line overrides.
struct INPUTS {

  bool   KEYNAME_DUMPFLAG; // flag to dump all key names, then quit

  int  nfile_data;
  char **dataFile;  
  char dataFile_string[MXCHAR_DATAFILE_STRING];

  char model_lcfit[40]; // e.g., 'SALT2'  'BAYESN'
  bool ISMODEL_LCFIT_SALT2 ;   // Default is True; see model_lcfit input key
  bool ISMODEL_LCFIT_BAYESN ;  // if model_lcfit=BAYESN

  int nfile_data_override ; 
  char **dataFile_override ; // e.g, change all VPEC, VPEC_ERR
  
  bool   cat_only;    // cat data fitres files and do nothing else
  int    cat_prescale; // scale to reduce file size for debugging
  char   cat_file_out[MXCHAR_FILENAME] ;
  
  bool   cutwin_only ;   // apply cuts and re-write FITRES file; no fit

  int    write_yaml;  // used by submit_batch_jobs.py
  int    write_csv ;  // M0DIF formatted for CosmoMC
  int    write_chi2grid; // number of chi2 grid bins for alpha & beta

  int    write_biascor;  // write list of biasCor passing cuts
  int    write_ccprior;  // write list of CCprior passing cuts
  int    write_ccprior_status; // for internal use to open in write or append mode

  int    minos;  // 1 -> use minos for full fit (very slow)
  int    minos2; // 1 -> use minos only for repeat after crazy errors

  int    nmax_tot ;   // Nmax to fit for all
  int    nmax_survey[MXIDSURVEY];       // idem by survey
  int    nmax_field[MXFIELD_OVERLAP];   // idem by field (Nov 2024)
  char   nmaxString[200];
 
  double maxerr_abort_c, maxerr_abort_x1, maxerr_abort_x0;

  int    blindFlag  ; // suppress cosmo param printout for data
  double blind_cosinem0  ;       // M0DF -> M0DIF + cos(z*blind_cosinem0)
  double blind_cosinePar[MAXPAR][2]; // blind offset = [0] * cos([1])
  char   blindString[MAXPAR][60];

  // optional sim-files with corrections/maps
  int  nfile_biasCor;        // number of biascor files
  char **simFile_biasCor ;   // comma-sep list of biasCor inputs
  char *simFile_biasCor_arg;  // store input string in case CCprior needs it
  int  opt_biasCor ;
  int  prescale_biasCor[3] ; // subset use [0] of [1]; [2]=write flag

  double sigint_biasCor ;     // force sigint instead of autocompute
  double snrmin_sigint_biasCor; // SNRMIN used to determine sigint
  double sigma_cell_biasCor; // to weight events in cell for biasCor value

  char fieldGroup_biasCor[200]; // sub-divide biasCor groups based on substring field names
  int  use_fieldGroup_biasCor;  // logical flag for above

  char fieldList_biasCor[200]; // sub-divide biasCor groups based on EXACT field names
  int  use_fieldList_biasCor;  // logical flag for above

  char surveyGroup_biasCor[400]; // combine surveys into group
  int  use_surveyGroup_biasCor;   // internall set flag
  int  surveyGroup_biasCor_abortFlag; // 1-> abort on missing survey

  char surveyList_noBiasCor[200]; // list of surveys fit, but skip biasCor
  int    select_trueIa;      // T -> select only true SNIa, disable CC prior
  int    force_realdata ;    // T -> treat SIM like real data
  double zspec_errmax_idsample; // used to create [SAMPLE]-zSPEC IDSAMPLE
  double zphot_shift;       // z-shift for photo-z subset (data only)

  int min_per_cell_biasCor; // require this many per 5D/7D biasCor cell

  int interp_biascor_logmass;
  // ----------
  int  nfile_CCprior;
  char **simFile_CCprior;    // to get CC prior, dMU vs. z
  char   varname_pIa[100];
  bool   sameFile_flag_CCprior; // True -> same file(s) as biasCor

  char   append_varname_missing[200]; // force missing varname(s) with -9

  double force_pIa;
  bool   perfect_pIa;       // internally set if force_pIa='perfect'
  int  typeIa_ccprior ;       // PCC=0 for this sntype

  int    fitflag_sigmb ;  // flag to fit for sigMb that gives chi2/dof=1
  double redchi2_tol ;    // tolerance in red chi2 (was sig1tol)

  double dchi2red_dsigint;    // option to input slope instead of computing it
  double sigint_step1 ;        // size of first sigint step, OR ...
  double scale_covint_step1;  // size of first scale_covint step
  double covint_param_step1;  // one of the above

  char   sigint_fix[200];

  double prescale_simData ;   // prescale for simData (never real data)
  double prescale_simCC ;     // e.g., 2 --> use only 1/2 of sim CC
  double prescale_simIa ;     // prescale Ia only 

  // 2-column file with "z scale" and scale <= 1; apply to true SNIa sim-data and sim-bcor
  // Valid for sim-data only; aborts on real data.
  ZRATE_SCALE_DEF ZRATE_SCALE ;

  // - - - - - -  cuts - - - - - 
  double cmin,  cmax, avmin, avmax  ;   // Nov 6 2025: add BAYESN Av range 
  double x1min, x1max, thetamin, thetamax ;
  double zmin,  zmax  ;
  double logmass_min, logmass_max ;
  int    nbin_logmass;

  double chi2max ;         // global HR chi2-outlier cut (uses PROB_BEAMS)
  double *chi2max_list;    // list vs. IDSURVEY
  int    iflag_chi2max;    // 1->cut, 2->fitwgt0; 4->global, 8-> vs. IDSURVEY
  int    opt_chi2max;  // Aug 2026: 0(default)-> off; 1-> legacy cut;
                           // 2-> re-score once vs. converged fit, then
                           // refit; 3-> iterate membership to a
                           // fixed point with the scoring denominator frozen
                           // at a full-sample (anchor) fit
  
  SELECT_VAR_DEF SELECT_CUTWIN ;
  SELECT_VAR_DEF SELECT_PARSHIFT;

  int    NPARSHIFT;   
  int    NCUTWIN ;
  char   CUTWIN_NAME_LIST[MXSELECT_VAR][MXCHAR_VARNAME];
  double CUTWIN_RANGE_LIST[MXSELECT_VAR][2];
 
  bool  LCUTWIN_RDFLAG[MXSELECT_VAR] ;     // T=> read, 0=> use existing var
  bool  LCUTWIN_ABORTFLAG[MXSELECT_VAR] ;  // T=> abort if var does not exist
  bool  LCUTWIN_DATAONLY[MXSELECT_VAR] ;   // T=> cut on real or sim data 
  bool  LCUTWIN_BIASCORONLY[MXSELECT_VAR]; // T=> cut on biasCor only
  bool  LCUTWIN_CCPRIORONLY[MXSELECT_VAR]; // T=> cut on CCprior only
  bool  LCUTWIN_FITWGT0[MXSELECT_VAR];     // T=> MUERR->888 instead of cut
  bool  LCUTWIN_DISABLE;          // only if "CUTWIN NONE" command
  bool  APPLY_CUTWIN_pIa ;
  int   CUTWIN_NIDSAMPLE[MXSELECT_VAR];
  int   CUTWIN_NIDSURVEY[MXSELECT_VAR];
  int   CUTWIN_IDSAMPLE_LIST[MXSELECT_VAR][20];
  int   CUTWIN_IDSURVEY_LIST[MXSELECT_VAR][20];

  
  int    NFIELDLIST ;  // number of fields to use for selection
  char   *FIELDLIST[MXFIELD_OVERLAP] ;

  // integer value lists to select:
  SELECT_LIST_DEF IDSAMPLE_SELECT;
  SELECT_LIST_DEF IDSURVEY_SELECT;
  SELECT_LIST_DEF SNTYPE_SELECT;

  // CID select or reject for data only (data can be real or sim)
  int   ncidFile_data;  // number of cid-select files in comma-sep list
  char  **cidFile_data ; // list of cidFiles
  int   izbin_from_cidFile;

  int   ncidList_data;  //number of cids provided in listfile(s)
  int   acceptFlag_cidFile_data ; // +1 to accept, -1 to reject
  bool  match_on_cid_idsurvey_field, match_on_cid_idsurvey, match_on_cid_only ; 
  // - - - - - - redshift bins - - - - - - 
  int     nzbin ;    // number of uniform-spaced redshift bins
  int     nlogzbin;  // number of log-spaced redshift bins
  double  powzbin ;  // fit & output zbin ~ (1+z)^powzbin
  double  znhalf ;   // z where half of nzbins are log and half are constant
  char    zbinuser[MXPATHLEN]; // e.g., 0.01,0.04,0.01,0.3,0.7

  // ccprior inputs
  int      opt_ccprior;   // Feb 2025: pick Gauss approx or interpolate prior
  bool     DO_CCPRIOR_GAUSS   ; // based on opt_ccprior
  bool     DO_CCPRIOR_INTERP  ; // based on opt_ccprior
  bool     DO_CCPRIOR_UPDATE  ; // based on opt_ccprior
  bool     DO_CCPRIOR_LEGACY  ; 

  int      nzbin_ccprior; // number of z bins for CC prior (default=4)
  int      nsbin_ccprior; // number of stretch bins for CC prior (default=2) AM Jul, 2025
  int      ncbin_ccprior; // number of colour bins for CC prior (default=3) AM Jul,2025

  BININFO_DEF BININFO_z ; // Aug 20 2016
  int     min_per_zbin ;
 
  double dmubin_ccprior; // Jul 28 2025

  char varname_z[100]; // name of redshift variable (default = 'z Z zSPEC')

  // - - - - - user parameter bounds - - - - - 
  double parval[MAXPAR];
  double parstep[MAXPAR];
  double parbndmin[MAXPAR]; // min par bound
  double parbndmax[MAXPAR]; // max par bound
  int    ipar[MAXPAR];      // boolean float flag for each param
  int    izpar[MAXPAR];   // iz index or -9 
  int    fixpar_all ;     // global flag to fix all parameters	      

  char varname_gamma[MXCHAR_VARNAME]; // name of variable to fit gamma HR step;
                           // e.g, "HOST_LOGMASS" or "SSFR", etc...
  int USE_GAMMA0 ;   // true if p5 is floated or fixed to non-zero value
  int USE_ALPHA1 ;   // true if p24 (alpha1) floated or fixed to non-zero value (broken alpha, Aug 2026)
  int cutmask_write; // mask of errors to write SN to output

  // define fixed intrinsic scatter matrix
  double sigmB, sigx1, sigc; // intrinsic sigma on mB, x1 ,c
  double xi01, xi0c, xi1c;   // Correlation coeffic

  double zpecerr ;     // replace obsolete pecv (Sep 9 2016)
  double lensing_zpar; // describes lensing constribution to sigma_int
  double zwin_vpec_check[2]; // check vpec sign in this z-range

  int    uave;       // flag to use avg mag from cosmology (not nommag0)
  int    uM0 ;       // flag to float the M0 (default=true)
  int    uzsim ;     // flag to cheat and use simulated zCMB (default=F)
  double H0 ;

  int    FLOAT_COSPAR ;    // internal: TRUE if any COSPAR is floated
  double COSPAR[NCOSPAR];  // OL, Ok, w0, wa: input to dlcosmo (might be blinded)
  double COSPAR_UNBLIND[NCOSPAR];  // OL, Ok, w0, wa: input to dlcosmo
  GENPOLY_DEF GENPOLY_MUREF;  // test BBC with muref = zpoly instead of LCDM

  int zpolyflag;   // z-dependent cov matrix JLM AUG 15 2012 (obsolete?)

  int  NDUMPLOG; // number of SN to dump to flog file

  int NSPLITRAN ;       // number of random subsets to split jobs
  int JOBID_SPLITRAN ;  // do only this JOBID among NSPLITRAN

  int iflag_duplicate;

  char   PREFIX[100] ; // out file names = [PREFIX].extension
  
  int ndump_nobiasCor; // dump info for data with no valid biasCor
  double frac_warn_nobiasCor; // give warning of nobiasCor frac exceeds this

  char SNID_MUCOVDUMP[MXCHAR_VARNAME]; // dump MUERR info for this SNID

  int nthread ; // number of threads (default = 0 -> no threads)


  int restore_sigz ; // 1-> restore original sigma_z(measure) x dmu/dz
  int restore_bug_sigint0; // bug calling recalc_datacov when sigint=0
  int restore_bug_muzerr ; // biasCor muerr calc excludes vpec err
  int restore_bug_zmax_biascor; // Apr 2023
  int restore_bug_mumodel_zhel; // Dec 1 2023: restore bug using zHD instead of zhel
  int restore_bug_ccprior ;     // Nov 18 2026: restore prior-norm bug with bin size

  int dustflag_keep_sim_alpha; // Aug 2026: keep per-event SIM_ALPHA under BS21 dust flag
  int restore_des5yr;   // restore bug setting mubias=0 for CCprior
  int restore_sn_unite; // restore sigint_scat(STD) instead of MAD

  int debug_flag;    // for internal testing/refactoring
  int debug_malloc;  // >0 -> print every malloc/free (to catch memory leaks)
  int debug_mucovscale; //write mucovscale info for every biascor event
  int nbinc_mucovscale; //number of colour bins to determine muCOVSCALE and muCOVADD
  
  int  check_duplicates_biasCor; // if enabled, check z & c duplicates then quit.

  char cidlist_debug_biascor[100];

} INPUTS ;


// Nov 2017: define COSMODL storage for fast dl lookup
struct {
  int USE;
  int NBZ;
  double ZMIN, ZMAX, ZBIN, *z, *dl ;
} COSMODL_LOOKUP ;


// define a separate input structure for redshift polynomial params 
// for intrinsic scatter matrix
struct INPUTS_ZPOLY_COVMAT {
  int IDSURVEY_LIST[MXSURVEY_ZPOLY_COVMAT]; // sparse list of SURVEY IDs
  int NSURVEY; 
  double sigmB[MXSURVEY_ZPOLY_COVMAT][ORDER_ZPOLY_COVMAT+1];
  double sigx1[MXSURVEY_ZPOLY_COVMAT][ORDER_ZPOLY_COVMAT+1];
  double sigc[MXSURVEY_ZPOLY_COVMAT][ORDER_ZPOLY_COVMAT+1];
  double xi01[MXSURVEY_ZPOLY_COVMAT][ORDER_ZPOLY_COVMAT+1];
  double xi0c[MXSURVEY_ZPOLY_COVMAT][ORDER_ZPOLY_COVMAT+1];
  double xi1c[MXSURVEY_ZPOLY_COVMAT][ORDER_ZPOLY_COVMAT+1];
} INPUTS_ZPOLY_COVMAT ;


// Aug 4 2026: gamma1->dgdz, alpha1-> da_dz, beta1->db_dz,  alphaHost->da_dlogm
// Aug 5 2026 TZ Tang: fix typo dalpah_dlogm -> dalpha_dlogm, and fill blank
//             slots 24,25,26 with broken-alpha params alpha1, dalpha1_dz, x1_cen
char FITPARNAMES_DEFAULT[MXCOSPAR][20] = {
  "blank" ,
  "alpha0      ", "beta0       ", "dalpha_dz   ", "dbeta_dz    ",
  "gamma0      ", "dgamma_dz   ", "logmass_cen ", "logmass_tau ",
  "Omega_L     ", "Omega_k     ", "w0          ", "wa          ",
  "scalePCC    ", "sigint      ", "dalpha_dlogm", "dbeta_dlogm ",
  "H11mucc0    ", "H11mucc1    ", "H11mucc2    ",
  "H11sigcc0   ", "H11sigcc1   ", "H11sigcc2   ",
  "blank24     ", "alpha1      ", "dalpha1_dz  ", "x1_cen      ",
  "x1_tau      ", "blank29     ", "blank30     "
} ;


int IPAR_ALPHA0, IPAR_DALPHA_DZ, IPAR_BETA0, IPAR_DBETA_DZ, IPAR_GAMMA0, IPAR_DGAMMA_DZ;
int IPAR_DALPHA_DLOGM, IPAR_DBETA_DLOGM;
int IPAR_LOGMASS_CEN, IPAR_LOGMASS_TAU ;
int IPAR_scalePCC, IPAR_H11, NPAR_H11_TOT, NPAR_H11_USER ;
int IPAR_COVINT_PARAM ;  // sigint or SCALE_COVINT(biasCor)
int IPAR_OL, IPAR_Ok, IPAR_w0, IPAR_wa;
int IPAR_ALPHA1, IPAR_DALPHA1_DZ, IPAR_X1_CEN, IPAR_X1_TAU ;  // broken-alpha params, Aug 2026


// define inputs to fit that are read or calculated
struct {
  int    NSNTOT ;               // total number of SN read
  int    NPASS, NREJECT ;       // temporary during refactor
  double COVINT_PARAM_FIX ;     //  sigint OR SCALE_COVINT
  double DCHI2RED_DSIGINT;      // Mar 25 2022
  double COVINT_PARAM_LAST; 
  char   COVINT_PARAM_NAME[20];
  
  double ZPOLY_COVMAT[3][3];   // z-dependent scatter matrix

  int NEVT_zTOT[MXz]; // total number events before cuts
  int NEVT_zFIT[MXz]; // number of events after cuts

  int NFITPAR_ALL ; // fixed + floated
  int NFITPAR_FLOAT ;
  int NFITPAR_FLOAT_z   ;  // number of floated M0(z) bins

  int ISFLOAT_z[MXz] ; // 1->floated, vs. z-index
  int ISFLOAT[MAXPAR];      // 1-> floated in fit; 0->fixed, vs. ipar index
  
  int IPARMAP_MN[MAXPAR];  // map minuit ipar to user ipar
  int IPARMAPINV_MN[MAXPAR];

} FITINP ; 


typedef struct {
  char        COMMENT[MXCHAR_VARNAME];
  BININFO_DEF BININFO;

  // start with SUMPROB summed over full sample
  double      SUMPROB_TOT_IA;    
  double      SUMPROB_TOT_CC;    
  double      SUMPROB_TOT_RATIO; 

  // now in bins. MXz is max for whatever variables ... 
  // doesn't have to be redshift bins.
  double      sumProb_Ia[MXz];   
  double      sumProb_cc[MXz];   
  double      sumProb_ratio[MXz];

  // true values for sim-data only, full sample
  int    NTRUE_TOT_IA;
  int    NTRUE_TOT_CC;
  double TRUE_TOT_RATIO;

  // and again in bins
  int    ntrue_Ia[MXz];
  int    ntrue_cc[MXz];
  double true_ratio[MXz];
} CONTAM_INFO_DEF ;



// Aug 31 2020: define typedef for threads
typedef struct {
  int id_thread, nthread;
  int isn_min, isn_max;

  double  xval_fcn[MAXPAR] ;
  int     npar_fcn, iflag_fcn ;

  double chi2sum_tot, chi2sum_Ia ;
  double nsnfitIa, nsnfitcc ;   // note double for sum of BBC Probs
  int    nsnfit, nsnfit_truecc ;
  int    nsnspecIa ; // Dec 1 2024
  
} thread_chi2sums_def ;


// define fit results
struct {
  int NSNFIT ;        // Number of SN used in fit; was nsnacc
  int NSNFIT_SPLITRAN[MXSPLITRAN]; // idem in SPLITRAN sub-samples
  int NDOF ;          // Ndof in fit
  int NCALL_FCN ;     // number of calls to FCN function

  int   MNSTAT ;       // store istat returned from mnstat call (7/2020)
  double CHI2SUM_MIN;  // global min chi2
  double CHI2RED_ALL;  // global reduced chi2
  double CHI2SUM_IA;   // chi2 sum for Ia subset
  double CHI2RED_IA;   // reduced chi2 for Ia subset
  double ALPHA, BETA, GAMMA;  

  // maybe replace these with CONTAMIN_INFO ??
  double NSNFIT_IA;    // Sum of PROB(Ia)
  double NSNFIT_CC;    // Sum of PROB(CC)
  int NSNFIT_TRUECC;   // for sim, number of true CC
  int NSNSPEC_IA ;     // NSN with force_probcc=0 (e.g. low-z samples)
  
  double AVEMAG0 ; // average M0 among z bins
  double SNMAG0 ;  // AVEMAG0, or user-input M0_DEFAULT

  double M0DIF[MXz]; // M0-M0avg per z-bin
  double M0ERR[MXz]; // error on above
  double zM0[MXz];       // wgted-average z (not from fit)
  double MUREF_M0[MXz];  // wgted-avg MUREF per iz bin

  char   PARNAME[MAXPAR][MXCHAR_VARNAME];


  double PARVAL[MXSPLITRAN+1][MAXPAR];
  double PARERR[MXSPLITRAN+1][MAXPAR];

  double COVMAT[MAXPAR][MAXPAR];

  // alpha0-alpha1 covariance for broken-alpha fits (Aug 2026, TZ Tang)
  double COV_ALPHA0_ALPHA1;
  double RHO_ALPHA0_ALPHA1;

  // keep track of chi2red and sigMB for each iteration
  int    NFIT_ITER ;    // Number of fit iterations (was sig1repeats)
  double CHI2RED_LIST[MAXFITITER]; // JLM AUG 15 2012
  double SIGINT_LIST[MAXFITITER];   // JLM AUG 15 2012

} FITRESULT ;


// May 2020: for multiple input data files, columns may not match.
// This OUTPUT_VARNAMES struct is a map from final ivar
// to original ivar in each file.
struct {
  int  NVAR_TOT ; 
  int  IVARMAP[MXFILE_DATA][MXVAR_TABLE];  // = original ivar from each file
  int  IVARMAP_INV[MXFILE_DATA][MXVAR_TABLE];  // inverse of above (Nov 2024)
  char *LIST[MXVAR_TABLE];   // output array of varnames

  int  NVAR_DROP;
  char DROPLIST[MXCHAR_VARLIST]; // list of dropped colums (for comment)

  bool PERFECT_COLUMN_MATCH ;  // true if all columns match
} OUTPUT_VARNAMES ;


int  DOFIT_FLAG;    // non-zero --> do another fit iteration

int ISDATA_REAL;           // T if no SIM keys are found -> real data
int FOUNDKEY_SIM    = 0 ;  // T -> is simulation (formerly 'simok')

int NVAR_APPEND ;  // NVAR appended from SALTmu
char VARNAMES_APPEND[MAXPAR*10][MXCHAR_VARNAME] ;

time_t t_start, t_end_init, t_start_fit, t_end_fit, t_read_biasCor[3] ;

// parameters for errmsg utility 
#define SEV_INFO   1  // severity flag => give info     
#define SEV_WARN   2  // severity flag => give warning  
#define SEV_ERROR  3  // severity flag => error         
#define SEV_FATAL  4  // severity flag => abort program 

#define BLINDMASK_MUz     1  // apply sinusoid function to MU-vs-z
#define BLINDMASK_FIXPAR  2  // blind fixed params (OL,w)
#define BLINDMASK_SIM    64  // blind applies to simulation


//Main function definitions

void print_SALT2mu_HELP(void);
void SALT2mu_DRIVER_INIT(int argc, char **argv);
void SALT2mu_DRIVER_EXEC(void);
int  SALT2mu_DRIVER_SUMMARY(void);

void apply_blindpar(void);
void check_duplicates_util(int EVENT_TYPE);
void check_initval(int ipar, double valmin, double valmax, char *callFun);
void check_redshifts(void) ;
void check_vpec_sign(void);
void check_zhel(void) ;
void check_valid_biasCor(TABLEVAR_DEF *TABLEVAR);
void store_hiSNRMAX_biasCor(TABLEVAR_DEF *TABLEVAR);
void applyCut_nmax(void);
void applyCut_chi2max(void);
bool use_opt_chi2max(void);   // Aug 2026
void rescore_chi2max(void);       // Aug 2026
bool anchor_pass_chi2max(void);            // Aug 2026 (opt_chi2max=3)
bool iterate_chi2max(int iter, bool LAST); // Aug 2026 (opt_chi2max=3)
void merge_duplicates(int N, int *isnList);
void setup_zbins_fit(void);
void setup_BININFO_redshift(void); // setup BBC redshift bins
void setup_BININFO_powz(void);
void setup_BININFO_logz(void);
void setup_BININFO_userz(void);

void fcn(int* npar, double grad[], double* fval,
	 double xval[], int* iflag, void *);

void parse_parFile(char *parFile );
void override_parFile(int argc, char **argv);

void parse_cat_only(char *string_cat_only); 

void parse_simfile_CCprior(char *item);
void parse_ZPOLY_COVMAT(char *item);
void load_ZPOLY_COVMAT(int IDSURVEY, double Z ) ;
double sum_ZPOLY_COVMAT(double Z, double *polyPar) ;

double hack_covint_scale(double z);

void reset_SELECT_VAR(SELECT_VAR_DEF *SELECT_VAR);
void copy_SELECT_VAR(int ivar0,int ivar1, SELECT_VAR_DEF *SELECT_VAR);
void parseLine_SELECT_VAR(char *line, char *KEYNAME_SELECT, int NARG,
			  SELECT_VAR_DEF *SELECT_VAR);
int  set_DOFLAG_SELECT_VAR(int ivar_table, int ivar_select, int isData,
			   SELECT_VAR_DEF *SELECT_VAR );

void parse_FIELDLIST_SELECT(char *item);
int  reject_CUTWIN(int EVENT_TYPE, int IDSAMPLE, int IDSURVEY,
		   int *DOFLAG_CUTWIN, double *CUTVAL_LIST, bool DUMPFLAG);
int  usesim_CUTWIN(char *varName) ;
int  icut_CUTWIN(char *varName) ;
bool APPLY_CUTWIN_IDSAMPLE(int ID, int icut);
bool APPLY_CUTWIN_IDSURVEY(int ID, int icut);

void parse_select_IDLIST(char *KEY, char *ITEM, SELECT_LIST_DEF *SELECT);
bool select_IDLIST(int ID, SELECT_LIST_DEF *SELECT);
bool select_FIELD(char *field); // return True if field passes cuts

void prep_IDSAMPLE_SELECT(SELECT_LIST_DEF *SELECT);
void prep_IDSURVEY_SELECT(SELECT_LIST_DEF *SELECT);

void parse_cidFile_data(int OPT, char *item); 
void parse_prescale_biascor(char *item, int wrflag);
void parse_powzbin(char *item) ;
void parse_sigint_fix(char *item);
void parse_blindpar(char *item) ;
void parse_chi2max(char *item);

void  prep_input_driver(void);
void  prep_input_trueIa(void);
void  prep_input_nmax(char *item);
void  prep_input_gamma(void) ;
void  prep_input_broken_alpha(void) ;
void  prep_input_probcc0(void);
void  prep_input_load_COSPAR(double *COSPAR);
void  prep_input_varname_missing(void);
void  prep_input_repeat(char *callFun); 
void  prep_debug_flag(void);
void  prep_fitpar(void);
void  prep_input_zrate_scale(void);
bool  accept_zrate_scale(int OPT, char *snid, double z, int EVENT_TYPE);

int   force_probcc0(int itype, int idsurvey);
int   ppar(char* string);
void  read_data(void);
void  read_data_override(void);
void  apply_data_parshift(TABLEVAR_DEF *TABLEVAR, SELECT_VAR_DEF *PARSHIFT) ;

//double zhd_data_override_legacy(int isn, double vpec_over ) 
void  write_word_override(int ivar_tot, int indx, char *word) ;
void  write_word_parshift(int ivar_tot, int indx, char *word) ;

void  store_input_varnames(int ifile, TABLEVAR_DEF *TABLEVAR) ;
void  store_output_varnames(void);
bool  exist_varname(int ifile,char *varName, TABLEVAR_DEF *TABLEVAR);
void  get_zString(char *str_z, char *str_zerr, char *cast) ;
void  SNTABLE_READPREP_TABLEVAR(int ifile, int ISTART, int LEN, 
				TABLEVAR_DEF *TABLEVAR);
int   SNTABLE_READPREP_HOST(char *VARNAME, int ISTART, int LEN, 
			    TABLEVAR_DEF *TABLEVAR );

void  SNTABLE_CLOSE_TEXT(void) ;
void  compute_more_TABLEVAR(int ISN, TABLEVAR_DEF *TABLEVAR) ;
bool  IS_SPECZ_TABLEVAR(int ISN, TABLEVAR_DEF *TABLEVAR) ;
bool  IS_APPEND_VARNAME(char *varName);
void  compute_CUTMASK(int ISN, TABLEVAR_DEF *TABLEVAR );
void  compute_more_INFO_DATA(void);
void  prepare_IDSAMPLE_biasCor(void); 
void  set_FIELDGROUP_biasCor(void);
void  set_SURVEYGROUP_biasCor(void);
void  set_BINSIZE_SAMPLE_biasCor(int IDSAMPLE);

int    get_IDSAMPLE(int IDSURVEY, bool IS_PHOTOZ, 
		    char *FIELDGROUP, char *SURVEYGROUP, int DUMPFLAG );
int    get_IDFIELD(char *FIELD);

void  sort_IDSAMPLE_biasCor_driver(void);
void  sort_IDSAMPLE_biasCor_init(void);
int   sort_IDSAMPLE_biasCor_exec(int NSORT_START, char *SAMPLE_SUBSTR) ;
void  sort_IDSAMPLE_biasCor_check(void);

void   copy_IDSAMPLE_biasCor(SAMPLE_INFO_DEF *S1, SAMPLE_INFO_DEF *S2) ;
void   dump_SAMPLE_INFO(int EVENT_TYPE) ;
void   match_fieldGroup(char *SNID, char *FIELD, 
			char *FIELDGROUP, char *STRINGOPT ); 
void   match_surveyGroup(char *SNID, int IDSURVEY, 
			 char *SURVEYGROUP, char *STRINGOPT ) ;
int    match_fitParName(char *parName);

void   prepare_biasCor(void);
void   prepare_biasCor_zinterp(void) ;
void   init_COVINT_biasCor(void);
void   print_biascor_options(void); 
void   prepare_CCprior(void);

void   set_INTERPWGT_abg(INTERPWGT_AlphaBetaGammaDM *INTERPWGT, double VAL);
void   get_INTERPWGT_abg(double alpha,double beta,double gammadm, int DUMPFLAG,
			INTERPWGT_AlphaBetaGammaDM *INTERPWGT, char *callFun );

void   fcnFetch_AlphaBetaGamma(double *xval, double z, double logmass, double x1,
			       double *alpha, double *beta, double *gammadm );

void   read_simFile_CCprior(void);
void   store_INFO_CCPRIOR_CUTS(void);
int    storeBias_CCprior(int n) ;

void  malloc_PROB_CCprior(TABLEVAR_DEF *TABLEVAR, MUZMAP_DEF *MUZMAP,  PROB_CCPRIOR_DEF *PROB_CCPRIOR);
void  load_DMU_CCprior(TABLEVAR_DEF *TABLEVAR, double *ABGM, PROB_CCPRIOR_DEF *PROB_CCPRIOR);
void  load_PROBDMU_CCprior(TABLEVAR_DEF *TABLEVAR, MUZMAP_DEF *MUZMAP, PROB_CCPRIOR_DEF *PROB_CCPRIOR);
void  get_FITPAR_INDICES_CCprior(int icc, TABLEVAR_DEF *TABLEVAR, MUZMAP_DEF *MUZMAP, 
				 int *i3list, int *i3d, int *i3d_nn);

void    setup_MUZMAP_INFO_CCPRIOR(TABLEVAR_DEF *TABLEVAR, MUZMAP_DEF *MUZMAP);

void    setup_MUZMAP_DMUPDF_CCPRIOR(int IDSAMPLE, TABLEVAR_DEF *TABLEVAR_CUTS, MUZMAP_DEF *MUZMAP,PROB_CCPRIOR_DEF *PROB, bool PRINT_TABLE );
void setup_BININFO_CCPRIOR(char *VARNAME, BININFO_DEF *BININFO);


// ---------------------------
void print_contam_CCprior(FILE *fp);
void print_table_CONTAM_INFO(FILE *fp,  CONTAM_INFO_DEF *CONTAM_INFO);
void setup_contam_CCprior(char *which, CONTAM_INFO_DEF *CONTAM_INFO) ;
void zero_contam_CCprior(CONTAM_INFO_DEF *CONTAM_INFO) ;
void sum_contam_CCprior(CONTAM_INFO_DEF *CONTAM_INFO, double Prob_Ia,
			double xhisto, int SIM_TEMPLATE_INDEX) ;

void  dump_DMUPDF_CCprior(int IDSAMPLE, int I3D, MUZMAP_DEF *MUZMAP) ;

double prob_CCprior_sim(int IDSAMPLE, MUZMAP_DEF *MUZMAP, 
			int i3d, double z, double dmu, int DUMPFLAG, char *callFun);

double prob_CCprior_H11(int n, double dmu, double *H11_fitpar, 
			double *sqsigCC, double *sigCC_chi2penalty);

void   load_FITPARBIAS(int EVENT_TYPE, int isn, FITPARBIAS_DEF
		       (*FITPARBIAS_ABGRID)[MXb][MXg]);

int IBINFUN(double VAL, BININFO_DEF *BIN, int OPT_ABORT, char *MSG_ABORT );
void copy_BININFO(BININFO_DEF *BIN1, BININFO_DEF *BIN2);

void  setup_CELLINFO_biasCor(int IDSAMPLE);
void  setup_BININFO_biasCor(int IDSAMPLE, int ipar_LCFIT, int MAXBIN, 
			    BININFO_DEF *BININFO);
void  get_BININFO_biasCor_abg(char *varName, double *VAL_MIN, 
			      double *VAL_MAX, double *VAL_BIN ) ;
void check_abg_minmax_biasCor(char *varName, double *valmin_list,
			      double *valmax_list) ;				    
void  makeMap_fitPar_biasCor(int ISAMPLE, int ipar_LCFIT);
void  makeMap_sigmu_biasCor(int ISAMPLE);   
void  vpec_biasCor(void);


void  init_sigInt_biasCor_SNRCUT(int IDSAMPLE) ;
void  LOAD_SIGINT_ABGRID(double sigInt, int IDSAMPLE);
void  get_abg_biasCor(int ievt, double *a, double *b, double *g, char *callFun);

void  makeMap_binavg_biasCor(int ISAMPLE);
void  makeSparseList_biasCor(void);

void  calc_zM0_biasCor(void);
void  calc_zM0_data(void);
double zmu_solve(double mu, double *cosPar) ;
void   test_zmu_solve(void);

int   storeBias_data(int n, int dumpFlag ) ;
int   biasMapSelect(int i) ;
void  read_simFile_biasCor(void);
void  set_DUST_FLAG_biasCor(void) ;
void  set_simFile_biasCor_to_dataFile(void);

void  set_MAPCELL_biasCor(int IDSAMPLE) ;
void  store_index_abg_biasCor(void) ; // was store_iaib_biasCor

void  zero_FITPARBIAS(FITPARBIAS_DEF *FITPARBIAS) ;
int   get_fitParBias(char *CID, BIASCORLIST_DEF *BIASCORLIST, int DUMPFLAG,
		     char *call, FITPARBIAS_DEF *FITPARBIAS);
int get_muCOVcorr(char *cid,  BIASCORLIST_DEF *BIASCORLIST, int DUMPFLAG,
		  double *muCOVscale, double *muCOVadd, int *i1d_cen ) ;
void dump_muCOVcorr_event(int n);
void dump_muCOVcorr_izbin(int iz, int nevt_dump, char *callFun ) ;

void   get_muBias(char *NAME, 
		  BIASCORLIST_DEF *BIASCORLIST,  
		  FITPARBIAS_DEF (*FITPARBIAS_ABGRID)[MXb][MXg],
		  double         (*MUCOVSCALE_ABGRID)[MXb][MXg],
		  double         (*MUCOVADD_ABGRID)[MXb][MXg],
		  INTERPWGT_AlphaBetaGammaDM *INTERPWGT,  
		  char *callFun,
		  double *FITPARBIAS_INTERP, 
		  double *muBias, double *muBiasErr, 
		  double *muCOVscale, double *muCOVadd, int *nevt_biascor ) ;

double get_gammadm_host(double z, double logmass, double *hostPar);

void  set_defaults(void);
void  set_fitPar(int ipar, double val, double step, 
		double bndmin, double bndmax, int use) ;

void  init_CUTMASK(void);
void  set_CUTMASK(int isn, TABLEVAR_DEF *TABLEVAR );
void  setbit_CUTMASK(int isn, int bitnum, TABLEVAR_DEF *TABLEVAR );
int   unsetbit_CUTMASK(int isn, int bitnum, TABLEVAR_DEF *TABLEVAR );

void  countData_per_zbin(void) ;
int   prescale_reject_simData(int isn, TABLEVAR_DEF *TABLEVAR);
int   prescale_reject_biasCor(int isn, TABLEVAR_DEF *TABLEVAR);
int   outside_biasCor_grid(int isn);

int selectCID_data(char *cid, int IDSURVEY, char *FIELD, int *IZBIN); 

void update_fitres_passcuts(int flag, int isn, char *which, FILE **fp) ;

void  write_fitres_driver(char *fileName);
void  write_fitres_driver_legacy(char *fileName);
void  write_fitres_cat(char *fileName) ;       // Nov 2026
void  write_fitres_appendcol(char *fileName) ;  // Nov 2026
void  write_header_appendcol(void) ;      // Nov 2026
void  write_header_appendcol_cutwin(void);
void  write_header_appendcol_bcor_loss(void);
void  write_header_appendcol_notes(void);
void  write_header_appendcol_fitpar(void);

void  write_fitres_misc(FILE *fout);
void  write_version_info(FILE *fp) ;
void  write_yaml_info(char *fileName);
void  write_yaml_line_by_idsample(FILE *fp, char *KEY, int *NEVT_BY_SAMPLE);
void  write_debug_mucovcorr(int IDSAMPLE, double *muDif_list, double *muBias_list, 
			    double *muErr_list, double *muErr_raw_list );

void  define_varnames_append(void) ;
int   write_fitres_line(int indx, int ifile, char *rowkey, 
			char *line, FILE *fout) ;
int   write_fitres_line_legacy(int indx, int ifile, char *rowkey, 
			char *line, FILE *fout) ;
void  write_fitres_line_append_legacy(FILE *fp, int indx) ;
void  write_cat_info(FILE *fout) ;
void  write_cutwin_info(FILE *fout) ;
void  prep_blindVal_strings(void);
void  write_blindFlag_message(FILE *fout) ;
void  get_CCIDindx(char *CCID, int *indx) ;
double  BLIND_OFFSET(int ipar);

int   ISBLIND_FIXPAR(int ipar);
void  printmsg_fitStart(FILE *fp); 
void  printmsg_repeatFit(char *msg) ;
void  print_eventStats(int event_type, char *callFun);

void  outFile_driver(void);
void  write_M0_fitres(char *fileName);
void  write_M0_csv(char *fileName);  
void  write_M0_cov(char *fileName) ;
void  write_chi2grid(char *chi2grid_file);
void  write_MUERR_INCLUDE(FILE *fp) ;
void  write_NWARN(FILE *fp, int FLAG) ;

int   SPLITRAN_ACCEPT(int isn, int snid);
void  SPLITRAN_cutmask(void);

void  CPU_SUMMARY(void);

int keep_cutmask(int errcode) ;

int     prepNextFit(void);
bool    crazy_M0_errors(void);
void    compute_AVG_muCOVscale(double *AVG_muCOVscale);

void    conflict_check(void);
double  next_covFitPar(double redchi2, double orig_parval, double parstep);
void    recalc_dataCov(void); 

//Utility function definitions
double cosmodl_forFit(double zhel, double zcmb, double *cosPar);
double cosmodl(double zhel, double zcmb, double *cosPar);
double inc    (double zcmb, double *cosPar);

void ludcmp(double* a, const int n, const int ndim, int* indx, 
	    double* d, int* icon);
void lubksb(const double* a, const int n, const int ndim, 
       const int* indx, double* b);
double rombint(double f(double z, double *cosPar),
	       double a, double b, double *cosPar, double tol ) ;

double avemag0_calc(int opt_dump);
void   M0dif_calc(void) ;
double fcn_M0(int n, double *M0LIST );

void   muerr_renorm(void);
void   printCOVMAT(FILE *fp, int NPAR, int NPARz_write, char *callFun);
double fcn_muerrsq(char *name,double alpha,double beta, double gamma,
		   double (*COV)[NLCPAR], double z, double zerr, int optmask);
double fcn_muerrz(int OPT, double z, double zerr ) ;
void   fcn_ccprior_muzmap(double *xval, int USE_CCPRIOR_H11, 
			  MUZMAP_DEF *MUZMAP);
double zerr_adjust(double z, double zerr, double vpecerr, char *name );
void   test_muerrz(void);


double muerrsq_biasCor(int ievt, int maskCov, int *istat_cov, char *msg) ;

void   get_COVINT_model(int idsample, double z, 
			double (*COVINT)[NLCPAR] ); // returns COVINT
void   get_COVINT_biasCor(int IDSAMPLE, double z, double alpha, double beta, 
			  double gammadm, 
			  double (*COVINT)[NLCPAR] ); // returns COVINT
void   dump_COVINT_biasCor(int idsample, int iz, int ia, int ib, int ig) ;
void   write_COVINT_biasCor(void);
void   zero_COV(double (*COV)[NLCPAR]);
void   scale_COV(double scale, double (*COV)[NLCPAR]);

// B.P - maybe generalise "J1D_invert_" arguments to avoid confusion, no longer call "x1"

double muresid_biasCor(int ievt);
int    J1D_biasCor(int ievt, char *msg);
void   J1D_invert_D(int IDSAMPLE, int J1D, double *a, double *b, double *g,
		    double *z, double *m, double *x1, double *c);
void   J1D_invert_I(int IDSAMPLE, int J1D, int *ia, int *ib, int *ig,
		    int *iz, int *im, int *ix1, int *ic);
void   get_J1DNBR_LIST(int IDSAMPLE, int J1D, int *NJ1DNBR, int *J1DNBR_LIST) ;
double WGT_biasCor(int opt, int ievt, char *msg);
double WGT_biasCor_population(int ievt, char *msg);

int validRowKey_TEXT(char *string) ; // see sntools_table_text.c

//Eigenvalue routine
void rs_(void *n, int *nm,double *err,double *w, bool *matz,
           double *z,double *fv1,double *fv2,int *ierr);  

//MINUIT function definitions
void mninit_(const int* ird,const int* iwr,const int* isav);
void mnparm_(const int* nun, const char chnam[], const double* stval,
	     const double* step, const double* bnd1, const double* bnd2,
	     int* ierflg, int nchnam);
void exec_mnparm(void); // local shell function to call mnparm_
void exec_mnpout_mnerrs(void); // loop over params and store VAL and ERR

void mnseti_(const char ctitle[], int nctitle);

void mnpout_(const int* num, char chnam[], double* val, double* error,
	     double* bnd1, double* bnd2, int* ivarbl, int nchnam);


void *MNCHI2FUN(void *thread);

typedef void (mfcn)( int* npar, double grad[], double* fval,
	 double xval[], int* iflag, void*);
void mncomd_(mfcn *fcn, char *text, int *icondn, const int *opt, int len);


void mnstat_(double *chi2min, double *fedm, double *errdef,
	     int *npari, int *nparx, int *istat);

void mnerrs_(int *num, double *eplus, double *eminus, 
	     double *eparab, double *globcc);

void mnemat_(double(*emat)[MAXPAR], int *num) ;


void  malloc_INFO_DATA(int opt, int LEN_MALLOC);
void  malloc_INFO_BIASCOR(int opt, int LEN_MALLOC);
void  malloc_INFO_CCPRIOR(int opt, int LEN_MALLOC, int LEN_MALLOC_CUTS);
float malloc_TABLEVAR(int opt, int LEN_MALLOC, TABLEVAR_DEF *TABLEVAR);
int   malloc_TABLEVAR_HOST(int LEN_MALLOC, TABLEVAR_DEF *TABLEVAR, 
			   char *VARNAME);
int   malloc_TABLEVAR_CUTVAL(int LEN_MALLOC, int icut, 
			     TABLEVAR_DEF *TABLEVAR ) ;
float malloc_FITPARBIAS_ALPHABETA(int opt, int LEN_MALLOC, 
				  FITPARBIAS_DEF *****FITPARBIAS );
float malloc_MUCOV(int opt, int IDSAMPLE, CELLINFO_DEF *cellinfo, char *WHAT);

void release_all_malloc(void);

// ======================================================================
// ==== GLOBALS AND FUNCTIONS TO USE SALT2mu as SUBPROCESS ==============
// ======================================================================

#define USE_SUBPROCESS

#ifdef USE_SUBPROCESS
void SUBPROCESS_HELP(void);
void SUBPROCESS_INIT(void); // one time init driver (binning, malloc ...)
void SUBPROCESS_MALLOC_INPUTS(int opt);
void SUBPROCESS_MALLOC_OUTPUT_TABLE(int opt, int itable, int NBINTOT);
void SUBPROCESS_PREP_NEXTITER(void); // prepare for next iteration
void SUBPROCESS_READPREP_TABLEVAR(int IFILE, int ISTART, int LEN, 
				  TABLEVAR_DEF *TABLEVAR); 
void SUBPROCESS_SIM_REWGT(int ITER_EXPECT);
double SUBPROCESS_PROB_SIMREF(int ITER, int imap, double XVAL);
void SUBPROCESS_SIM_PRESCALE(void);
int  SUBPROCESS_IVAR_TABLE(char *varName_GENPDF);
void SUBPROCESS_INIT_DUMP(void);
void SUBPROCESS_INIT_RANFLAT(int iter);
void SUBPROCESS_STORE_EBV(void);
void SUBPROCESS_READ_SIMREF_INPUTS(void);
void SUBPROCESS_OUT_TABLE_PREP(int itable);
void SUBPROCESS_OUT_LOAD(void);
void SUBPROCESS_OUT_TABLE_LOAD(int isn, int itable);
void SUBPROCESS_OUT_TABLE_RESET(int itable) ;
void SUBPROCESS_OUT_WRITE(void); 
void SUBPROCESS_OUT_TABLE_WRITE(int itable);
void SUBPROCESS_OUT_TABLE_WRITE_UNBIN(void);
void SUBPROCESS_COMPUTE_STD(int ITABLE) ;

void SUBPROCESS_EXIT(void);
void SUBPROCESS_REMIND_STDOUT(void) ;

void SUBPROCESS_STORE_BININFO(int itable, int ivar, char *string);
void SUBPROCESS_MAP1D_BININFO(int itable);
void SUBPROCESS_OUT_TABLE_HEADER(int itable);

#include "sntools_genPDF.h" 
#include "sntools_genPDF.c"

char KEYNAME_SUBPROCESS_STDOUT[40];
// xxx mark #define KEYNAME_SUBPROCESS_STDOUT          "SALT2mu_SUBPROCESS:"
#define KEYNAME_SUBPROCESS_ITERATION_BEGIN "ITERATION_BEGIN:"
#define KEYNAME_SUBPROCESS_ITERATION_END   "ITERATION_END:"
#define MXTABLE_SUBPROCESS        6  // max number of output tables
#define MXVAR_TABLE_SUBPROCESS    3  // max number of dimensions per table
#define SUBPROCESS_OPTMASK_WRFITRES 1 // write fitres file each iteration
#define SUBPROCESS_OPTMASK_WRM0DIF  2 // write M0DIF file for each iteration
#define SUBPROCESS_OPTMASK_RANSEED  4 // Use different set of randoms for each reweight event

#define VARNAME_SIM_AV   "SIM_AV"
#define VARNAME_SIM_RV   "SIM_RV"
#define VARNAME_SIM_EBV  "SIM_EBV"
#define VARNAME_SIM_WGT  "SIM_WGT_POP"

typedef struct {

  // info stored before fit
  int NVAR;
  int IVAR_FITRES[MXVAR_TABLE_SUBPROCESS];
  BININFO_DEF BININFO[MXVAR_TABLE_SUBPROCESS];
  float  *PTRVAL[MXVAR_TABLE_SUBPROCESS] ;

  char VARNAMES_HEADER[200]; // varnames list for table header

  int  NBINTOT; // total number of multi-dimensional bins
  int *INDEX_BININFO[MXVAR_TABLE_SUBPROCESS] ; // for 0 to NBINTOT-1

  // info computed for each iteration.
  // Each array is malloced with NBINTOT storage
  int    *NEVT;   
  double *MURES_SQSUM, *MURES_SUM; // to reconstruct MU-bias and MU-RMS
  double *MURES_SUM_WGT, *SUM_WGT; // Brodie June 14 2021
  double **MURES_LIST;        // mures list per table bin; needed for median
  double *MURES_STD, *MURES_STD_ROBUST ;


} SUBPROCESS_TABLE_DEF ;


struct {
  bool  USE;

  // INPUT_xxx are read directly from command line
  char  *INPUT_FILES ; // comma-sep list of INPFILE,OUTFILE,STDOUT_FILE
  char  *INPUT_VARNAMES_GENPDF_STRING;
  char  *INPUT_CID_REWGT_DUMP ;
  char **INPUT_OUTPUT_TABLE ; 
  char  *INPUT_SIMREF_FILE ; 
  int    INPUT_OPTMASK;    // e.g., write fitres file for debug
  int    N_OUTPUT_TABLE ;
  int    NEVT_SIM_PRESCALE ;   // tune sim prescale to fit this many
  int    INPUT_ISEED;         // random seed
  int    STDOUT_CLOBBER; // default=T ==> rewind FP_STDOUT each iter
  
  // variables below are computed/extracted from INPUT_xxx
  char  *INPFILE ; // read PDF map from here
  char  *OUTFILE ; // write info back to python driver
  char  *STDOUT_FILE ; // direct stdout here (used only for visual debug)
  FILE  *FP_INP, *FP_OUT ;
  char   VARNAMES_GENPDF[MXVAR_GENPDF][40];
  int   NVAR_GENPDF;
  int   IVAR_TABLE_GENPDF[MXMAP_GENPDF][MXVAR_GENPDF]; // map GENPDF <-> TABLE

  int  IVAR_EBV;  // flags EBV = AV/RV [since SIM_EBV is not in FITRES file]
  bool *DUMPFLAG_REWGT;

  // store fitres columns used in GENPDF maps
  float *TABLEVAR[MXVAR_GENPDF]; // use float to save memory
  
  // store random number for each event.
  float *RANFLAT_REWGT ;
  float *RANFLAT_PRESCALE ;

  // variables filled during each subprocess iteration
  int  ITER ;
  bool *KEEP_AFTER_REWGT;

  // define info for each SALT2mu-output table.
  SUBPROCESS_TABLE_DEF OUTPUT_TABLE[MXTABLE_SUBPROCESS] ;

  // For bounding function info
  bool ISFLAT_SIM ; //True -> all sim distributions are flat; else read bounding functions
  GENGAUSS_ASYM_DEF GENGAUSS_SALT2c ;
  GENGAUSS_ASYM_DEF GENGAUSS_SALT2x1 ;
  GENGAUSS_ASYM_DEF GENGAUSS_RV ;
  GEN_EXP_HALFGAUSS_DEF EXP_HALFGAUSS_EBV ;
  GENGAUSS_ASYM_DEF GENGAUSS_SALT2BETA ;
  GENGAUSS_ASYM_DEF GENGAUSS_SALT2ALPHA ;
  double MAXPROB_RATIO ; 
} SUBPROCESS ;


#endif

// *******************************************
//              BEGIN CODE
// *******************************************

int main(int argc,char* argv[ ]) {

  int FLAG;
  char fnam[] = "main";  (void)fnam;
  // ------------------ BEGIN MAIN -----------------

  print_full_command(stdout,argc,argv);

  // Give help if no arguments  
  if (argc < 2) { print_SALT2mu_HELP();  exit(0); }

  // xxx  test_arrayStat(); // xxx remove

  SALT2mu_DRIVER_INIT(argc,argv);
  
  NCALL_SALT2mu_DRIVER_EXEC = 0;

 DRIVER_EXEC:
  NCALL_SALT2mu_DRIVER_EXEC++ ;

#ifdef USE_SUBPROCESS
  if ( SUBPROCESS.USE ) { SUBPROCESS_PREP_NEXTITER(); }
#endif

  SALT2mu_DRIVER_EXEC();

  FLAG = SALT2mu_DRIVER_SUMMARY();

  if ( FLAG == FLAG_EXEC_REPEAT ) { goto DRIVER_EXEC; } // e.g., NSPLITRAN

  if ( INPUTS.debug_flag == 303 ) 
    { release_all_malloc(); } // release memory to avoid confusion with valgrind

  fprintf(FP_STDOUT, "\n Done. \n"); fflush(FP_STDOUT);
  
  
  return(0) ;

} // end of main


// ********************************************
void SALT2mu_DRIVER_INIT(int argc, char **argv) {

  // Created July 2 2020 by R.Kessler
  // Part of refactor to prepare for higher-level python scripts
  // calling SALT2mu.

  char fnam[] = "SALT2mu_DRIVER_INIT";

  // ------------ BEGIN -----------

  FP_STDOUT = stdout;

  PIFAC  = 1.0/sqrt(TWOPI);
  LOGTEN = log(10.0) ;
  DO_H0marg = false;
  GLOBAL_DEBUG_FLAG = 0;

  t_start = time(NULL);

  set_defaults();

  if (argc < 2) {
    sprintf(c1err,"Must give param-input file as argument");
    sprintf(c2err,"to SALT2mu program. See manual.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }

  sprintf(BBC_CODE, "%s", argv[0]) ; // for comment in output fitres file
  fprintf(FP_STDOUT, "\n\t Start program %s \n\n", argv[0]) ;
  fflush(FP_STDOUT);

  // read SURVEY.DEF file and store each survey name vs. IDSURVEY
  read_SURVEYDEF(); 

  //parse input parameter file
  parse_parFile( argv[1] );

  // parse command-line args to override input file
  override_parFile(argc, argv);

  // check for conflicts between input variables
  conflict_check();

  TABLEFILE_INIT();  // call before prep_input_driver , 9.28.2020

  // prepare input (ISMODEL_LCFIT_SALT2/BAYESN determined here)
  prep_input_driver();

  //  test_zmu_solve();
  //  test_muerrz(); // xxxx

  // --------------------------------------
  //Read input data from SALT2 fit
  read_data();

  compute_more_INFO_DATA();  

  if( INPUTS.cat_only ) 
    { write_fitres_driver(INPUTS.cat_file_out);  exit(0); }

  // check for duplicate SNIDs and take action based on iflag_duplicate
  if ( !INFO_DATA.TABLEVAR.IS_SIM )  { check_duplicates_util(EVENT_TYPE_DATA); }

  // misc redshift checks
  check_redshifts();

  // setup BBC redshift bins.
  setup_BININFO_redshift();


  // check option for SPLITRAN summary
  if ( INPUTS.JOBID_SPLITRAN > INPUTS.NSPLITRAN ) { return ; }

  // read optional sim biasCor maps 
  prepare_biasCor();

  // read optional CC sim for CC prior
  prepare_CCprior();

  // check for user-constraint on nmax (July 2017) AFTER prepare_biasCor
  applyCut_nmax();

  // check option to turn SALT2mu into a subprocess
#ifdef USE_SUBPROCESS
  SUBPROCESS_INIT();
#endif

  t_end_init = time(NULL);

  char str_cputime[60];
  sprintf(str_cputime,"%s(ALL)", STRING_CPUTIME_INIT);
  print_cputime(t_start, str_cputime, UNIT_TIME_MINUTE, 0);

  return ;

} // end SALT2mu_DRIVER_INIT

// ********************************************
void SALT2mu_DRIVER_EXEC(void) {

  // Created July 2 2020 by R.Kessler
  // Execute MINUIT-based fit.
  // Part of refactor to prepare for higher-level python scripts
  // calling SALT2mu.
  //
  // Remove MINUIT printing by moving "SET PRI -1" command to 
  // be right after MNINIT (instead of further down)
  //
  const int null=0 ;
  int inf = 5, outf = 6, savef = 7;
  int icondn, len, npari, nparx, istat, ndof ;
  double chi2min, fedm, errdef ;
  char text[100], mcom[50];
  char fnam[] = "SALT2mu_DRIVER_EXEC" ;

  // -------------- BEGIN ---------------

  t_start_fit = time(NULL);

  sprintf(BANNER,"%s NCALL=%d", fnam, NCALL_SALT2mu_DRIVER_EXEC);
  fprint_banner(FP_STDOUT,BANNER);

  if ( INPUTS.JOBID_SPLITRAN > 0 ) 
    { NJOB_SPLITRAN = INPUTS.JOBID_SPLITRAN; } // do only this one SPLIT job
  else
    { NJOB_SPLITRAN++ ; }  // keep going to do them all

#ifdef USE_SUBPROCESS
  if ( SUBPROCESS.USE ) { NJOB_SPLITRAN=1; }
#endif

  DOFIT_FLAG = FITFLAG_CHI2 ; 
  printmsg_fitStart(FP_STDOUT);
  
  if ( INPUTS.NSPLITRAN > 1 ) { 
    SPLITRAN_cutmask();     // check for random sub-samples
  }

  if ( INPUTS.NSPLITRAN > 1 || NCALL_SALT2mu_DRIVER_EXEC > 1 ) {  
    if ( !SUBPROCESS.USE ) { prep_input_repeat(fnam); }
  }

  // Aug 2026: optional extra fit pass(es) that re-score the chi2max cut
  // against the converged fit; NPASS_FIT=1 reproduces legacy behavior.
  //   opt_chi2max=2 -> 2 passes, rescore_chi2max() in between.
  //   opt_chi2max=3 -> anchor pass, then up to MXITER_CHI2MAX_RESCORE
  //                    membership iterations decided by iterate_chi2max().
  int NPASS_FIT = 1, ipass_fit ;
  bool USE_RESCORE_ITER = ( use_opt_chi2max() &&
			    INPUTS.opt_chi2max >= 3 ) ;
  if ( use_opt_chi2max() ) {
    if ( USE_RESCORE_ITER )
      { NPASS_FIT = MXITER_CHI2MAX_RESCORE ; }
    else
      { NPASS_FIT = 2; }
  }

  for ( ipass_fit=1; ipass_fit <= NPASS_FIT; ipass_fit++ ) {

    if ( ipass_fit > 1 ) {
      // resync the fit state for the refit; setup_zbins_fit and exec_mnparm
      // below then rebuild the z-bin float flags AND MINUIT's FIX state
      // together, which is what keeps them from drifting apart.
      prep_input_repeat(fnam);
      DOFIT_FLAG = FITFLAG_CHI2 ;
      printmsg_fitStart(FP_STDOUT);
    }

    FITRESULT.NCALL_FCN = 0 ;
    mninit_(&inf,&outf,&savef);

    strcpy(mcom,"SET PRI -1");     len = strlen(mcom);
    mncomd_(fcn, mcom, &icondn, &null, len);  fflush(FP_STDOUT);

    strcpy(text,"SALT2mu"); len = strlen(text);
    mnseti_(text,len);    fflush(FP_STDOUT);

    setup_zbins_fit();    // set z-bins

    // execuate minuit mnparm_ commands
    exec_mnparm();

    // use FCN call and make chi2-outlier cut (Jul 19 2019)
    if ( ipass_fit == 1 ) { applyCut_chi2max(); }

    if ( ipass_fit > 1 ) {
      // Aug 2026: prime muerrsq_last at this pass's error model so the
      // fitflag_sigmb=2 log term starts at zero, as for a legacy fit.
      // This is a consistency fix, not a way to reproduce a legacy fit: a
      // legacy run has two possible start states (with or without the
      // applyCut_chi2max prologue and its M0 re-centering), and those two
      // already differ from each other by a few percent in the errors.
      // DO_H0marg only forces iflag=3 inside MNCHI2FUN; no M0/H0
      // marginalization is done here and M0_DEFAULT is not touched.
      DO_H0marg = true ;   // DOFIT_FLAG is already FITFLAG_CHI2
      strcpy(mcom,"CALL FCN 1");  len = strlen(mcom);
      mncomd_(fcn, mcom, &icondn, &null, len);  fflush(FP_STDOUT);
      DO_H0marg = false ;
    }

    FITRESULT.NFIT_ITER = 0 ;

#ifdef USE_SUBPROCESS
    if ( SUBPROCESS.USE ) { SUBPROCESS_SIM_PRESCALE(); } // Jun 2021
#endif

    // print stats for data after ALL cuts are applied
    print_eventStats(EVENT_TYPE_DATA, fnam);

    // Beginning of DOFIT loop
    while ( DOFIT_FLAG != FITFLAG_DONE  ) {

      //Miniut MINIMIZE using SIMplex to get approx solution (max iterations is 1000)
      strcpy(mcom,"SIM 1000");   len = strlen(mcom);
      mncomd_(fcn, mcom, &icondn, &null, len);  fflush(FP_STDOUT);

      // minimize with MIGRAD
      strcpy(mcom,"MINI");   len = strlen(mcom);
      mncomd_(fcn,mcom,&icondn,&null,len);  fflush(FP_STDOUT);

      //Minuit MINOS (compute errors)
      strcpy(mcom,STRING_MINUIT_ERROR[INPUTS.minos]);    len = strlen(mcom);
      mncomd_(fcn, mcom, &icondn, &null, len);  fflush(FP_STDOUT);

      //Final call to FCN at minimum of chi-squared
      strcpy(mcom,"CALL FCN 3");  len = strlen(mcom);
      mncomd_(fcn, mcom, &icondn, &null, len);   fflush(FP_STDOUT);

      // get errors
      mnstat_(&chi2min, &fedm, &errdef, &npari, &nparx, &istat);
      ndof = FITRESULT.NSNFIT - npari;
      FITRESULT.MNSTAT      = istat;
      FITRESULT.CHI2SUM_MIN = chi2min ;
      FITRESULT.NDOF        = ndof ;
      if ( ndof > 0 )
	{ FITRESULT.CHI2RED_ALL = chi2min/(double)ndof; }
      else
	{ FITRESULT.CHI2RED_ALL = 0.0 ; }

      DOFIT_FLAG = prepNextFit();
      FITRESULT.NFIT_ITER++ ;

      fflush(FP_STDOUT);
    }   // End of fitflag_sigmb  loop

    // re-score the outlier cut against this converged fit, then loop back
    // for exactly one refit (no fixed-point iteration on membership)
    if ( USE_RESCORE_ITER ) {
      // opt_chi2max=3: score membership against THIS converged mean model
      // with the anchored (frozen) denominator; iterate_chi2max returns false
      // when the iteration has terminated, and has then already restored the
      // fit state to the membership this pass was run on.
      bool DO_REFIT = iterate_chi2max(ipass_fit, ipass_fit == NPASS_FIT);
      if ( !DO_REFIT ) { break; }
    }
    else if ( ipass_fit < NPASS_FIT ) { 
      rescore_chi2max(); 
    }

  }  // end ipass_fit loop over fit passes


  // Mar 11 2026: add explicit EXIT; might help Dust2dust stay alive
  strcpy(mcom,"EXIT");  len = strlen(mcom);
  mncomd_(fcn, mcom, &icondn, &null, len);

  // - - - - -
  // May 26 2021: free genPDF maps
#ifdef USE_SUBPROCESS
  if ( SUBPROCESS.USE && NMAP_GENPDF>0 ) { free_memory_genPDF(); }
#endif

  t_end_fit = time(NULL);

} // end SALT2mu_DRIVER_EXEC


// ***********************************************
int SALT2mu_DRIVER_SUMMARY(void) {

  // ===================================================
  //           SUMMARY and WRAP-UP
  // ===================================================

  int MNSTAT = FITRESULT.MNSTAT ;

  char COMMENT_MNSTAT[4][60] = {
    "COV not calculated at all", 
    "COV-Diagonal approx, not accurate", 
    "Full COV matrix, but forced positive-definite",
    "Full accurate COV matrix (normal convergence)"
  };

  char fnam[] = "SALT2mu_DRIVER_SUMMARY" ;

  // ------------ BEGIN ----------

  fprintf(FP_STDOUT, "\n**********Fit summary**************\n");

  fprintf(FP_STDOUT, "MNCOV status=%i (%s)\n", 
	  MNSTAT, COMMENT_MNSTAT[MNSTAT] );

  double redChi2 = FITRESULT.CHI2SUM_MIN/(double)FITRESULT.NDOF ;
  fprintf(FP_STDOUT, "-2lnL/dof = %.2f/%i = %6.3f (%i SN) \n",
	 FITRESULT.CHI2SUM_MIN, FITRESULT.NDOF, redChi2, 
	 FITRESULT.NSNFIT );

  fflush(FP_STDOUT);

  exec_mnpout_mnerrs(); // Dec 12 2016

  // Sep 13 2022: 
  //  if M0 errors are crazy small, repeat fit, but only one repeat.
  // May 27 2024: repeat if MNSTAT=2 (Suspect fit; errors forced positive)
  bool IS_CRAZYERR = crazy_M0_errors();
  if ( IS_CRAZYERR &&  NCALL_SALT2mu_DRIVER_EXEC <=2 ) {
    double delta_alpha = 0.001;  //
    double delta_beta  = 0.01;
    INPUTS.parval[IPAR_ALPHA0] += delta_alpha ;
    INPUTS.parval[IPAR_BETA0]  += delta_beta  ;
    INPUTS.minos     = INPUTS.minos2;  // May 27 2024
    FITINP.NFITPAR_FLOAT = 0 ;
    printf("\t Repeat BBC fit with initial alpha += %.5f,  beta += %.5f, " \
	   "MINOS=%d\n",
	   delta_alpha, delta_beta, INPUTS.minos);
    fflush(stdout);
    return(FLAG_EXEC_REPEAT); 
  }

  //The exact value of M0 shouldn't matter,
  //But take the average over bins (weighted by number of SN)
  FITRESULT.AVEMAG0 = avemag0_calc(1);  // call after PARVAL is loaded.

  // compute M0 - AVEMAG0, and apply optional blind offset
  M0dif_calc();

  // print reduced COV matrix
  printCOVMAT(FP_STDOUT, FITINP.NFITPAR_FLOAT, 999, fnam);

  // renormalize individual MUERR values so that weighted
  // variance in each z-bin matches fitted M0DIFERR
  muerr_renorm();

  // ------------------------------------------------
  // check files to write
  outFile_driver();

  //---------
  if ( NJOB_SPLITRAN < INPUTS.NSPLITRAN  &&  INPUTS.JOBID_SPLITRAN<0 ) 
    { return(FLAG_EXEC_REPEAT); }

#ifdef USE_SUBPROCESS
  // Designed for use with population fitter
  if ( SUBPROCESS.USE ) {
    printf("%s CHI2_MIN = %.2f   <M0> = %.4f  NFIT_ITER=%d\n",
	   KEYNAME_SUBPROCESS_STDOUT, FITRESULT.CHI2SUM_MIN,
	   FITRESULT.AVEMAG0, FITRESULT.NFIT_ITER );
    fflush(stdout);
    if ( ISDATA_REAL ) 
      { SUBPROCESS_EXIT(); return(FLAG_EXEC_STOP); }
    else
      { return(FLAG_EXEC_REPEAT); }
 
  }
#endif

  CPU_SUMMARY();

  return(FLAG_EXEC_STOP);

} // end SALT2mu_DRIVER_SUMMARY

// ********************************************
void exec_mnparm(void) {

  // Created Dec 5 2016
  // Run loops over parameters and executed MINUIT's  mnparm_ function.
  // Also flag which parameters are/aren't fitted.
  // Note that INPUTS.ipar[i] is a global float-flag,
  // while FITINP.ISFLOAT[i] can turn off for z-bins with
  // too few events.
  //
  // Jun 27 2017: REFACTOR z bins
  //
  // May 08 2018: 
  //   + fix to work with uM0=0 by setting M0 bound to -30+_0.001 mag.
  //
  // Oct 22 2019: beware that mnparm_ prints blinded params.

  int i, iz, iMN, iMN_tmp, len, ierflag=0, icondn, ISFLOAT ;
  int  nzbin                = INPUTS.nzbin ;

  bool REPEAT = ( FITINP.NFITPAR_FLOAT > 0 );
  REPEAT = false; // Oct 17 2025: don't set REPEAT for SUBPROCESS

  const int null=0;
  char text[100];
  char fnam[] = "exec_mnparm" ;  (void)fnam;

  // -------------- BEGIN --------------

  double M0min, M0max;

  // - - - - -
  //Setup cosmology parameters for Minuit
  if ( !REPEAT ) {
    for (i=0; i<MXCOSPAR; i++ )    {
      iMN = i + 1;  // MINUIT fortral-line index
      len = strlen(FITPARNAMES_DEFAULT[i]);

      mnparm_(&iMN, FITPARNAMES_DEFAULT[i], 
	      &INPUTS.parval[i], &INPUTS.parstep[i],
	      &INPUTS.parbndmin[i], &INPUTS.parbndmax[i], &ierflag, len);
      sprintf(FITRESULT.PARNAME[i],"%s", FITPARNAMES_DEFAULT[i] );
    }
  }


  //Setup M0(z) paramters for Minuit

  M0min= M0_DEFAULT-5.0;  M0max = M0_DEFAULT+5.0;

  if ( INPUTS.GENPOLY_MUREF.ORDER >= 0 )  
    { M0min = M0_DEFAULT-10.0; ;  M0max = M0_DEFAULT+10.0;; }

  if ( INPUTS.uM0 == M0FITFLAG_CONSTANT ) 
    { M0min= M0_DEFAULT-0.001; M0max=M0_DEFAULT+.001; }

  for (iz=0; iz<nzbin; iz++ )    {

    i   = iz + MXCOSPAR ;
    iMN = i + 1 ;

    ISFLOAT = FITINP.ISFLOAT_z[iz] ;
      
    //               val            step   min  max     boolean
    set_fitPar( i, M0_DEFAULT, 0.1,   M0min,M0max,  ISFLOAT ); 
    INPUTS.izpar[i] = iz ; 
      
    sprintf(text,"m0_%2.2d",iz);
    len = strlen(text);
    
    mnparm_(&iMN,text,&INPUTS.parval[i],&INPUTS.parstep[i],
	    &INPUTS.parbndmin[i], &INPUTS.parbndmax[i], &ierflag,len);
    sprintf(FITRESULT.PARNAME[i],"%s", text );
  }


  if ( REPEAT ) { return ; } // Oct 28 2022

  FITINP.NFITPAR_ALL   = MXCOSPAR + nzbin ;
  FITINP.NFITPAR_FLOAT = 0 ;
  
  //Fix parameters as indicated by ipar array
  for (i=0;i<MAXPAR;++i)  {
    ISFLOAT           = INPUTS.ipar[i] ;
    FITINP.ISFLOAT[i] = ISFLOAT ;

    if ( ISFLOAT ) {
      FITINP.NFITPAR_FLOAT++ ;
      iMN_tmp = FITINP.NFITPAR_FLOAT-1;
      FITINP.IPARMAP_MN[iMN_tmp]  = i ; // map minuit ipar to user ipar
      FITINP.IPARMAPINV_MN[i]     = iMN_tmp ; // inverse map
    } 
    else {
      iMN = i + 1;
      sprintf(text,"FIX %i",iMN);  len = strlen(text);
      mncomd_(fcn, text, &icondn, &null, len);
      FITINP.IPARMAPINV_MN[i]     = -9 ;
    }
  }

  fflush(FP_STDOUT);

  // Jan 2018: after passing param names to MINIUT, remove blank
  //    spaces from COVINT_PARAM for better screen-print
  trim_blank_spaces(FITRESULT.PARNAME[IPAR_COVINT_PARAM]);

  return ;
  
} // end exec_mnparm


// ***********************************************
void exec_mnpout_mnerrs(void) {

  // Created Dec 12, 2016
  // Mostly moving code out of main.
  // Load FITRESULT.PARVAL and FITRESULT.PARERR 
  // for each fitPar and sigint.
  //
  // Jun 27 2017: REFACTOR z bins
  // Jul 29 2020: incluce MINOS/MIGRAD string in a few places
  // Dec 02 2020: call mnemat_ and fill COVMAT 

  int    minos = INPUTS.minos ;
  double PARVAL, PARERR, bnd1, bnd2, eplus,eminus,eparab, globcc;
  int    ipar, iMN, iv ;
  int    LEN_VARNAME = 10 ;
  char text[100], format[80], cPARVAL[MXCHAR_VARNAME] ;
  char fnam[] = "exec_mnpout_mnerrs" ;

  // -------------- BEGIN ----------------

  fprintf(FP_STDOUT, "\n%s: Final parameter values and %s errors.\n",
	  fnam, STRING_MINUIT_ERROR[minos] );  
  fflush(FP_STDOUT);

  for (ipar=0; ipar<FITINP.NFITPAR_ALL; ipar++ )  {
    iMN     = ipar + 1 ;
    text[0] = 0 ;
    mnpout_(&iMN, text, &PARVAL, &PARERR, &bnd1,&bnd2, &iv, LEN_VARNAME);
    sprintf(cPARVAL,"%7.4f", PARVAL);
    text[LEN_VARNAME] = 0;
          
    if (iv==0) {
      if (ISBLIND_FIXPAR(ipar) ) { sprintf(cPARVAL,"BLINDED"); }
      fprintf(FP_STDOUT, "par %2i      %10s %s         fixed\n", 
	      ipar, text, cPARVAL);
    }
    else  {
      mnerrs_(&iMN, &eplus, &eminus, &eparab, &globcc);

      if ( fabs(eplus) > 1.0E-6 && fabs(eminus) > 1.0E-6 ) 
	{ PARERR = 0.5*( fabs(eplus) + fabs(eminus) ) ; }
      else
	{ PARERR = eparab; } // Apr 15 2020 : better than nothing
	  	
      if ( BLIND_OFFSET(ipar) == 0.0   ) {
	char string_asymerr[40] = "";
	if ( minos ) { 
	  sprintf(string_asymerr,"%s (+)%7.4e (-)%7.4e ",
		  "MINOS",  eplus, eminus );
	}
	
	strcpy(format,"par %2i (%2i) %10s %11.4e +/- %.4e "
	       "%s Global CC=%6.3f \n");
	fprintf(FP_STDOUT,  format,
		ipar, iv, text, PARVAL,eparab, string_asymerr, globcc);
      }
      else {
	fprintf(FP_STDOUT, "par %2d (%2d) %10s   ***** BLINDED ***** \n",
	       ipar, iv, text);
      }
      fflush(FP_STDOUT);

      // Aug 05 2026 TZ Tang: warn on floated physics param at/near a
      // MINUIT bound (railed params report ERR=0 with normal MNCOV status).
      // ipar < MXCOSPAR skips M0 z-bins, whose tiny bounds are intentional.
      if ( ipar < MXCOSPAR && bnd1 < bnd2 && BLIND_OFFSET(ipar) == 0.0 ) {
	double dbnd = PARVAL - bnd1 ;
	if ( bnd2 - PARVAL < dbnd ) { dbnd = bnd2 - PARVAL ; }
	bool railed = ( dbnd < 1.0E-12 ) ;
	if ( railed || ( PARERR > 1.0E-12 && dbnd < 2.0*PARERR ) ) {
	  fprintf(FP_STDOUT, "  WARNING(%s): %s = %f is %s "
		  "MINUIT bound [%.3f,%.3f]; check error validity.\n",
		  fnam, text, PARVAL,
		  railed ? "railed at" : "within 2*ERR of", bnd1, bnd2 );
	  fflush(FP_STDOUT);
	}
      }

    }

    // fill global arrays for later
    FITRESULT.PARVAL[NJOB_SPLITRAN][ipar] = PARVAL ;
    FITRESULT.PARERR[NJOB_SPLITRAN][ipar] = PARERR ;

    fflush(FP_STDOUT);
  } // end num loop

  
  // load sigInt separately in IPAR_SIGINT space 
  FITRESULT.PARVAL[NJOB_SPLITRAN][IPAR_COVINT_PARAM] = FITINP.COVINT_PARAM_FIX;
  FITRESULT.PARERR[NJOB_SPLITRAN][IPAR_COVINT_PARAM] = 1.0E-8 ;
  
  // load full cov matrix
  fprintf(FP_STDOUT,"%s: call mnemat\n", fnam); fflush(FP_STDOUT);
  int num = MAXPAR;
  mnemat_(FITRESULT.COVMAT,&num);

  // Aug 05 2026 TZ Tang: store alpha0-alpha1 covariance for broken alpha;
  // COVMAT is indexed by 0-based internal index (IPARMAPINV_MN, -9=fixed).
  // RHO = -9 flags not-computed (both params must float).
  FITRESULT.COV_ALPHA0_ALPHA1 =  0.0 ;
  FITRESULT.RHO_ALPHA0_ALPHA1 = -9.0 ;
  if ( INPUTS.USE_ALPHA1 ) {
    int iv0 = FITINP.IPARMAPINV_MN[IPAR_ALPHA0] ;
    int iv1 = FITINP.IPARMAPINV_MN[IPAR_ALPHA1] ;
    if ( iv0 >= 0 && iv1 >= 0 ) {
      double COV = FITRESULT.COVMAT[iv0][iv1] ;
      double C00 = FITRESULT.COVMAT[iv0][iv0] ;
      double C11 = FITRESULT.COVMAT[iv1][iv1] ;
      FITRESULT.COV_ALPHA0_ALPHA1 = COV ;
      if ( C00 > 0.0 && C11 > 0.0 )
	{ FITRESULT.RHO_ALPHA0_ALPHA1 = COV / sqrt(C00*C11) ; }
      fprintf(FP_STDOUT, "%s: cov(alpha0,alpha1) = %.4e  (rho = %.3f)\n",
	      fnam, COV, FITRESULT.RHO_ALPHA0_ALPHA1 );
      fflush(FP_STDOUT);
    }
  }

  return ;

} // end exec_mnpout_mnerrs


// ***********************************************
void setup_BININFO_redshift(void) {

  int LEN;
  char fnam[] = "setup_BININFO_redshift";

  // ------------ BEGIN ------------

  //Set up BBC z bins for data

  LEN = strlen(INPUTS.zbinuser);
  if ( LEN > 0 )  { 
    if ( LEN > MXPATHLEN - 10 ) {
      sprintf(c1err,"len(zbinuser) = %d is too long", LEN );
      sprintf(c2err,"Reduce size or increase array bound.");
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }
    setup_BININFO_userz();  // explicit z-bin map
  }

  else if ( INPUTS.nlogzbin > 0 ) 
    { setup_BININFO_logz(); } 

  else if ( INPUTS.nzbin > 0 )
    { setup_BININFO_powz(); }

  else {
    sprintf(c1err,"Found no BBC z-bin option.");
    sprintf(c2err,"Check nzbin, nlogzbin, and zbinuser keys");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }
  
  return ;

} // end   setup_BININFO_redshift


// ***********************************************
void setup_BININFO_userz(void) {

  // Created Jul 26 2019
  // Parse zbinuser string and load z-bin structure

  int nzbin=0, Nsplit, iz ;
  int MEMC = 20*sizeof(char);
  int debug_malloc = INPUTS.debug_malloc ;
  double zlo, zhi, zmin=-9.0, zmax=-9.0 ;
  char *ptr_z[MXz];
  char fnam[] = "setup_BININFO_userz" ;

  // --------------- BEGIN -------------

  print_debug_malloc(+1*debug_malloc,fnam);
  for(iz=0; iz < MXz; iz++ ) { ptr_z[iz] = (char*)malloc(MEMC); }

  splitString(INPUTS.zbinuser, COMMA, fnam, MXz,    // inputs
	      &Nsplit, ptr_z );                    // outputs
  nzbin  = Nsplit-1 ;

  if ( Nsplit <= 1 || Nsplit >= MXz ) {
    sprintf(c1err,"Invalid Nsplit=%d for", Nsplit);
    sprintf(c2err,"zbinuser=%.*s\n", MXCHAR_MSGERR, INPUTS.zbinuser);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  INPUTS.BININFO_z.nbin  = nzbin ;
  sprintf(INPUTS.BININFO_z.varName,"redshift");

  for(iz=0; iz < nzbin; iz++ ) {
    sscanf(ptr_z[iz+0], "%le", &zlo);
    sscanf(ptr_z[iz+1], "%le", &zhi);
    INPUTS.BININFO_z.lo[iz]  = zlo ;
    INPUTS.BININFO_z.hi[iz]  = zhi ;
    INPUTS.BININFO_z.avg[iz] = 0.5 * ( zlo + zhi ) ;

    if ( iz == 0       ) { zmin = zlo; }
    if ( iz == nzbin-1 ) { zmax = zhi; }

  }

  INPUTS.nzbin = nzbin;
  INPUTS.zmin  = zmin; 
  INPUTS.zmax  = zmax;
  return ;
  
} // setup_BININFO_userz

// ***********************************************
void setup_BININFO_logz(void) {

  int nzbin   = INPUTS.nlogzbin ;
  double logzmin = log10(INPUTS.zmin);
  double logzmax = log10(INPUTS.zmax);
  double logzbin = (logzmax-logzmin) / (double)nzbin ;

  int nz;
  double logz_lo, logz_hi, zlo, zhi;
  char fnam[] = "setup_BININFO_logz";

  // ----------- BEGIN ----------

  INPUTS.BININFO_z.nbin    = nzbin ;
  sprintf(INPUTS.BININFO_z.varName,"redshift");

  sprintf(BANNER,"Begin %s ", fnam);
  fprint_banner(FP_STDOUT,BANNER);
  fprintf(FP_STDOUT, "\t nlogzbin = %d -> logz binsize = %.4f \n",
	 nzbin, logzbin );

  for (nz=0; nz < nzbin; nz++)  {    
    logz_lo = logzmin + logzbin * (double)(nz+0) ;
    logz_hi = logzmin + logzbin * (double)(nz+1);
    zlo = pow(10.0,logz_lo);
    zhi = pow(10.0,logz_hi);   
    INPUTS.BININFO_z.lo[nz]  = zlo ;
    INPUTS.BININFO_z.hi[nz]  = zhi ;
    INPUTS.BININFO_z.avg[nz] = 0.5 * ( zlo + zhi ) ;
  }


  return ;

} // end  setup_BININFO_logz

// ***********************************************
void setup_BININFO_powz(void) {

  // Created Dec 5 2016, R.Kessler
  //
  // Sep 7 2017: for powzbin=1, set p1 = verySmallNumber to avoid
  //             divide-by-zero

  double zlo, zhi, zlast, Z1PMIN, Z1PMAX, Z1PBIN, Z1, ZNORM, p1 ;
  double zmin, zmax, zbin2=0.0, arg;
  double powzbin = INPUTS.powzbin ;
  int nzbin = INPUTS.nzbin ;
  int nz, nztmp, nztmp2 ;
  int LHALF   = (INPUTS.znhalf > 0.0) ;
  char fnam[] = "setup_BININFO_powz" ;

  // ----------- BEGIN ------------

  INPUTS.BININFO_z.nbin    = nzbin ;
  sprintf(INPUTS.BININFO_z.varName,"redshift");

  // - - - - - - - - - - - - - - - - - - - - - -
  //
  //           _ zmax
  //          |           dz  
  // ZNORM *  |      -------------  = 1
  //         _|zmin  (1+z)^powzbin 
  //
  //

  zmin = INPUTS.zmin ;
  zmax = INPUTS.zmax ;
  nztmp = nzbin ;
  if ( LHALF > 0.0 ) { 
    zmax   = INPUTS.znhalf ; 
    nztmp  = nzbin/2; 
    nztmp2 = nzbin - nztmp ;
    zbin2  = (INPUTS.zmax-INPUTS.znhalf) / (double)nztmp2 ;
  }

  // - - - - - -
  sprintf(BANNER,"Begin %s ", fnam);
  fprint_banner(FP_STDOUT,BANNER);
  fprintf(FP_STDOUT, "\t zbinsize ~ (1+z)^%.2f for z < %.3f \n",
	 powzbin, zmax );
  if ( LHALF ) { 
    fprintf(FP_STDOUT, "\t zbinsize = %.3f for z > %.3f \n", zbin2, zmax );
  }
  // - - - - - -

  p1 = 1.0 - powzbin ;
  if ( p1 == 0.0 ) { p1 = 1.0E-12; } // avoid NaN below

  Z1 = 1.0 + zmin ; Z1PMIN = pow(Z1,p1);
  Z1 = 1.0 + zmax ; Z1PMAX = pow(Z1,p1);
  ZNORM  = p1/(Z1PMAX-Z1PMIN);
  Z1PBIN = 1.0/( ZNORM * (double)nztmp );
  INPUTS.BININFO_z.binSize = Z1PBIN ; // not clear if this is useful
  zlast = INPUTS.zmin ;

  for (nz=0; nz < nztmp; nz++)  {    

    zlo = zlast ;
    arg = p1*Z1PBIN + pow((1.0+zlast),p1) ;
    zhi = pow(arg,1.0/p1) - 1.0 ;
    zlast = zhi;
    
    INPUTS.BININFO_z.lo[nz]  = zlo ;
    INPUTS.BININFO_z.hi[nz]  = zhi ;
    INPUTS.BININFO_z.avg[nz] = 0.5 * ( zlo + zhi ) ;
  }

  // check for constant z-bins after log z-bins
  if ( LHALF > 0.0 ) {
    zmin   = zlast ;
    zmax   = INPUTS.zmax ;

    for (nz=nztmp; nz < nzbin; nz++)  {    
      zlo = zlast ;
      zhi = zlo + zbin2 ;
      zlast = zhi;
      INPUTS.BININFO_z.lo[nz]  = zlo ;
      INPUTS.BININFO_z.hi[nz]  = zhi ;
      INPUTS.BININFO_z.avg[nz] = 0.5 * ( zlo + zhi ) ;
    }
  }


  /* xxxx
  for (nz=0; nz < nzbin; nz++)  {    
    printf(" %s  iz=%2d : %.4f - %.4f \n",
	   fnam, nz, INPUTS.BININFO_z.lo[nz], INPUTS.BININFO_z.hi[nz] );
  }
  fflush(stdout); debugexit(fnam);
  xxxxxx */

  return ;

} // end setup_BININFO_powz


// ********************************************
void setup_zbins_fit(void) {

  // Created Dec 2016
  // Called after reading data and setting up biasCor.
  // Setup z-bins for fitting.
  //

  int nzbin = INPUTS.nzbin ;
  int NSN_DATA = INFO_DATA.TABLEVAR.NSN_ALL ;
  int NSN_CUTS = 0 ;
  int n, nz, izbin, iztmp, NZFLOAT, CUTMASK ;
  double z;
  char fnam[] = "setup_zbins_fit";

  // ----------- BEGIN --------
  
  // init counters

  for (nz=0; nz < nzbin; nz++)  {
    FITINP.NEVT_zTOT[nz] = 0;
    FITINP.NEVT_zFIT[nz] = 0;
  }
  
  //Put data into bins and count bin population
  for (n=0; n < NSN_DATA; ++n) {

    CUTMASK = INFO_DATA.TABLEVAR.CUTMASK[n];

    if ( CUTMASK ) { continue; }

    NSN_CUTS++ ;

    z     = INFO_DATA.TABLEVAR.zhd[n] ;
    izbin = IBINFUN(z, &INPUTS.BININFO_z, 0, fnam);

    if ( INFO_DATA.USE_IZBIN_from_CIDFILE ) { 
      iztmp = INFO_DATA.TABLEVAR.IZBIN[n]; 
      if ( iztmp >= 0 ) { 
	if ( iztmp != izbin ) { INFO_DATA.NCHANGE_IZBIN++ ; }
	izbin = iztmp; 
      }
    } 

    INFO_DATA.TABLEVAR.IZBIN[n] = izbin;

    if (izbin<0 || izbin >= nzbin)  
      {  setbit_CUTMASK(n, CUTBIT_z, &INFO_DATA.TABLEVAR);  }

    FITINP.NEVT_zTOT[izbin]++ ;
    CUTMASK = INFO_DATA.TABLEVAR.CUTMASK[n];
    if ( CUTMASK == 0 ) { FITINP.NEVT_zFIT[izbin]++ ; }

  } // end loop over NSNCUTS
  

  /*  Count the number of bins with enough SN data to fit */
  NZFLOAT=0;

  for (nz=0; nz < nzbin; ++nz) {

    if ( FITINP.NEVT_zFIT[nz] >= INPUTS.min_per_zbin ) { 
      FITINP.ISFLOAT_z[nz] = 1 ;  // logical flag
      NZFLOAT++ ; 
    }
    else {
      FITINP.ISFLOAT_z[nz] = 0 ;    
    }

    fprintf(FP_STDOUT, " z=%8.5f - %8.5f  NZBIN(TOT,CUTS)=%6d,%6d   "
	    "ISFLOAT=%i\n",
	   INPUTS.BININFO_z.lo[nz], INPUTS.BININFO_z.hi[nz],
	   FITINP.NEVT_zTOT[nz], FITINP.NEVT_zFIT[nz], 
	   FITINP.ISFLOAT_z[nz]);
  }

  FITINP.NFITPAR_FLOAT_z = NZFLOAT ;
  fprintf(FP_STDOUT," --> Use %d of %d z-bins in fit.\n", NZFLOAT, nzbin );

  if ( INFO_DATA.NCHANGE_IZBIN > 0 ) {
    fprintf(FP_STDOUT,"   ALERT: %d of %d events change IZBIN to "
	    "match cid_select_file\n",
	    INFO_DATA.NCHANGE_IZBIN, NSN_CUTS );   
  }

  // Flag SN in z-bins with fewer thann MINBIN;
  // i.e, Flag SN which are not in a valid zbin
  for (n=0; n< NSN_DATA; ++n)  {
    CUTMASK = INFO_DATA.TABLEVAR.CUTMASK[n];
    if ( CUTMASK ) { continue; }
    izbin = INFO_DATA.TABLEVAR.IZBIN[n];

      if ( FITINP.ISFLOAT_z[izbin] == 0 )    
	{ setbit_CUTMASK(n, CUTBIT_MINBIN, &INFO_DATA.TABLEVAR );  }
  }


  /*  Check that there is at least one bin to fit */
  if ( NZFLOAT <= 0 )     {
    sprintf(c1err,"no z bin with at least %d SN", INPUTS.min_per_zbin);
    sprintf(c2err,"Check input fitres file.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  fprintf(FP_STDOUT,"\n");
  fflush(FP_STDOUT);
  return ;

} // end of setup_zbins_fit



// ****************************************
void  apply_blindpar(void) {

  // Created Aug  2017
  // Apply optional FIXPAR blinding to fixed parametes OL,w, etc.
  
  int  ipar ;
  int  LDMP = 0 ;
  double *blindpar ;
  char fnam[] = "apply_blindpar" ;

  // -------------- BEGIN ---------------

  if ( INPUTS.cat_only ) { return; }
  if ( (INPUTS.blindFlag & BLINDMASK_FIXPAR) == 0 ) { return ; }
  
  if ( LDMP ) {
    fprintf(FP_STDOUT," xxx %s: blindFlag=%d ISDATAREAL=%d blindpar(LAM)=%f\n", 
	   fnam, INPUTS.blindFlag, ISDATA_REAL, 
	   INPUTS.blind_cosinePar[IPAR_OL][0] ); fflush(FP_STDOUT);
  }

  for(ipar=0; ipar < MAXPAR; ipar++ ) {

    if ( ISBLIND_FIXPAR(ipar) ) {
      blindpar             = INPUTS.blind_cosinePar[ipar];
      INPUTS.parval[ipar] += (blindpar[0] * cos(blindpar[1]) ) ;
      fprintf(FP_STDOUT, "  BLIND FIXPAR: %s += %8.4f * cos(%f) \n",
	     FITPARNAMES_DEFAULT[ipar], blindpar[0], blindpar[1] );
      fflush(FP_STDOUT);
    }
  }

  // re-load INPUTS.COSPAR (bugfix, Oct 22 2019)
  if ( LDMP ) {
    fprintf(FP_STDOUT, " xxx %s: 1. COSPAR(OL,w0) = %f, %f \n",
	   fnam, INPUTS.COSPAR[0], INPUTS.COSPAR[2]); fflush(stdout);
  }

  // set INPUTS.COSPAR with blinded cosmo params
  prep_input_load_COSPAR(INPUTS.COSPAR);

  if ( LDMP ) {
    fprintf(FP_STDOUT, " xxx %s: 2. COSPAR(OL,w0) = %f, %f \n",
	   fnam, INPUTS.COSPAR[0], INPUTS.COSPAR[2]); fflush(stdout);
  }

  return ;

} // end apply_blindpar


// ******************************************
void applyCut_nmax(void) {

  // Created July 17 2017
  // Check user nmax constraints on data only.
  // See nmax input and prep_input_nmax().
  //
  // Nov 17 2024; update to work for survey and/or field.
  
  int  NSN_DATA = INFO_DATA.TABLEVAR.NSN_ALL ;
  int  NFIELD   = INFO_DATA.NFIELD_TOT ;
  int  NTOT, NPERSURVEY[MXIDSURVEY], NPERFIELD[MXFIELD_OVERLAP]; // before nmax cuts
  int  ntot, npersurvey[MXIDSURVEY], nperfield[MXFIELD_OVERLAP]; // after
  int  cutmask, idsurvey, i, idfield, isn, ntot_iter1, nrej_iter1 ;
  int  nexclude, NREMAIN, NPER, nper ;
  char str_nmax_cut[]     = "# nmax_cut" ;
  char str_nmax_ignored[] = "# nmax_ignored"  ;
  char *str_nmax ;
  char fnam[] = "applyCut_nmax" ;  (void)fnam;

  // --------------- BEGIN --------------

  if ( IGNOREFILE(INPUTS.nmaxString) ) { return ; }

  prep_input_nmax(INPUTS.nmaxString);
    
  NTOT = ntot = ntot_iter1 = nrej_iter1 = nexclude = 0 ;
  for(i=0; i < MXIDSURVEY; i++ ) 
    {  NPERSURVEY[i] = npersurvey[i] = 0; }

  for(i=0; i < NFIELD; i++ ) 
    {  NPERFIELD[i] = nperfield[i] = 0; }
  
  // ----- check survey-dependent nmax cuts ------------
  for(isn=0; isn < NSN_DATA ; isn++ ) {

    cutmask  = (int)INFO_DATA.TABLEVAR.CUTMASK[isn];
    idsurvey = (int)INFO_DATA.TABLEVAR.IDSURVEY[isn];
    idfield  = (int)INFO_DATA.TABLEVAR.IDFIELD[isn]; 
    if ( cutmask ) { continue ; }

    if ( NPERSURVEY[idsurvey] >= INPUTS.nmax_survey[idsurvey] ) 
      { setbit_CUTMASK(isn, CUTBIT_NMAXCUT, &INFO_DATA.TABLEVAR); }
    NPERSURVEY[idsurvey]++ ;
    
    if ( idfield >= 0 ) {
      if ( NPERFIELD[idfield] >= INPUTS.nmax_field[idfield] ) 
	{ setbit_CUTMASK(isn, CUTBIT_NMAXCUT, &INFO_DATA.TABLEVAR); }
      NPERFIELD[idfield]++ ;      
    }
    

    NTOT++ ;
    cutmask = (int)INFO_DATA.TABLEVAR.CUTMASK[isn];
    if ( cutmask == 0 )
      { ntot_iter1++ ; }
    else
      { nrej_iter1++ ; }

    if ( INPUTS.nmax_survey[idsurvey] < 999888000 ) { nexclude++ ; }
    if ( INPUTS.nmax_field[idfield]   < 999888000 ) { nexclude++ ; }
  }

  nexclude -= nrej_iter1; // number to exclude for next iteration

  if( INPUTS.nmax_tot > ntot_iter1 ) { goto SUMMARY ; }

  
  // compute how many events REMAIN after excluding IDSURVEYs
  // that have already been trimmed to requested size.
  NREMAIN = INPUTS.nmax_tot - nexclude ;

  /*
  printf(" xxx ntot_iter1=%d   nrej_iter[1,2]=%d,%d  nex=%d NREMAIN=%d \n",
	 ntot_iter1, nrej_iter1,nrej_iter2, nexclude, NREMAIN ); fflush(stdout);
  */
    
  // Now apply NTOT requirement
  ntot=0;
  for(isn=0; isn < NSN_DATA; isn++ ) {

    cutmask   = (int)INFO_DATA.TABLEVAR.CUTMASK[isn];
    idsurvey  = (int)INFO_DATA.TABLEVAR.IDSURVEY[isn];
    idfield   = (int)INFO_DATA.TABLEVAR.IDFIELD[isn];    
    if ( cutmask ) { continue ; }

    // if this SURVEY is already cut, don't cut more
    if ( INPUTS.nmax_survey[idsurvey] < 999888000 ) { continue ; }

    if ( idfield >= 0 ) {
      if ( INPUTS.nmax_field[idfield]   < 999888000 ) { continue ; }    
    }
    
    ntot++ ;    
    if ( ntot > NREMAIN ) 
      {  setbit_CUTMASK(isn, CUTBIT_NMAXCUT, &INFO_DATA.TABLEVAR); }
  }

  // ------------------------------------------------
  // now check stats again and write out before->after for each survey
  
  SUMMARY:

  ntot=0;
  for(isn=0; isn < NSN_DATA; isn++ ) {
    cutmask   = (int)INFO_DATA.TABLEVAR.CUTMASK[isn];
    idsurvey  = (int)INFO_DATA.TABLEVAR.IDSURVEY[isn];
    idfield   = (int)INFO_DATA.TABLEVAR.IDFIELD[isn];    
    if ( cutmask ) { continue ; }
    ntot++ ;
    npersurvey[idsurvey]++ ;
    if ( idfield >= 0 ) { nperfield[idfield]++ ;  }
  }
    
  fprint_banner(FP_STDOUT, "Data Cut Summary for nmax:");

  fprintf(FP_STDOUT, "\t %-20s : %5d -> %5d \n", "ALL", NTOT, ntot );
  for(idsurvey = 0; idsurvey < MXIDSURVEY; idsurvey++ ) {

    NPER = NPERSURVEY[idsurvey] ;
    nper = npersurvey[idsurvey] ;
    if(nper==NPER) {str_nmax = str_nmax_ignored; } else { str_nmax = str_nmax_cut;}
    if ( NPER == 0 ) { continue ; }
    fprintf(FP_STDOUT, "\t %-20s : %5d -> %5d   %s\n", 
	    SURVEY_INFO.SURVEYDEF_LIST[idsurvey], NPER, nper, str_nmax );
  }
  
  for(idfield = 0; idfield < NFIELD; idfield++ ) {
    NPER = NPERFIELD[idfield] ;
    nper = nperfield[idfield] ;
    if(nper==NPER) {str_nmax = str_nmax_ignored; } else { str_nmax = str_nmax_cut;}
    if ( NPER == 0 ) { continue ; }
    fprintf(FP_STDOUT, "\t %-20s : %5d -> %5d   %s\n",
	    INFO_DATA.FIELD_LIST[idfield], NPER, nper, str_nmax);
  }
  
  return ;

} // end applyCut_nmax


// ******************************************
void applyCut_chi2max(void) {

  // Created Jul 19 2019
  // Call FCN (fit function) to evaluate chi2 with
  // initial params from input file (i.e., p1,p2,sigint ...) 
  // then apply chi2-outlier cut to data.
  // Note that this is BEAMS chi2 when there is CC contam,
  // and thus this is NOT the same as cutting on HR resids.
  //
  // Jan 22 2021: refactor to check for FITWGT0 option
  //
  // Jul 08 2021: if setbit_CUTMASK is called, call setup_zbins_fit()
  //              to check for z-bin dropouts and update NFIT(z)
  //
  // Oct 28 2022: fix to work for any INPUTS.H0 by adjusting INPUTS.M0 accordingly
  //
  // Jun 08 2025; if CUTWIN NONE is specified, skip this cut;
  //              avoids need to set chi2max=1e9 for systematics
  //              For cutwin_only, restore events cut by valid bcor requirement.
  //
  // Dec 5 2025: print SURVEY and FIELD for each rejected event; and increment stats per IDSAMPLE
  // Feb 12 2206: suppress printing each failure for SUBPROCESS.USE =True
  //
  int  NSN_DATA       = INFO_DATA.TABLEVAR.NSN_ALL ;
  int  iflag_chi2max  = INPUTS.iflag_chi2max ;
  int  IFLAG_APPLY    = DOFLAG_SELECT_APPLY ;
  int  IFLAG_GLOBAL   = 4 ;

  bool DOCUT_APPLY   = (iflag_chi2max & IFLAG_APPLY)   > 0 ;
  bool DOCUT_GLOBAL  = (iflag_chi2max & IFLAG_GLOBAL ) > 0 ;

  // Aug 2026: opt_chi2max=3 runs this routine as the ANCHOR pass: score
  // and report, but reject nothing, so the anchor fit sees the full
  // sample.  Always false for opt_chi2max=1/2.
  bool SCORE_ONLY = anchor_pass_chi2max();

  double chi2max ;
  int len, icondn, n, cutmask, idsample, idsurvey, NREJ=0, n_fail[MXNUM_SAMPLE] ;
  int NSCORE_FAIL = 0 ;
  const int null=0 ;
  double chi2;
  bool FAILCUT ;
  char mcom[60], *name, *survey, *field, msg_fail[100] ;
  char fnam[] = "applyCut_chi2max" ;

  // ----------- BEGIN ------------

  if ( iflag_chi2max == 0 )             { return; }  // skip if chi2max ~ 1e9
  if ( NCALL_SALT2mu_DRIVER_EXEC > 1 )  { return; }  // skip on 2nd fit (e.g., do over for crazy M0)
  if ( INPUTS.SELECT_CUTWIN.L_DISABLE)  { return; }  // Jun 2025: CUTWIN NONE

  fprintf(FP_STDOUT, "\n%s: Begin %s\n", KEY_GREP_CHI2MAX_UPDATE, fnam); fflush(FP_STDOUT);

  DO_H0marg   = true ;

  // call same chi2-function used for minimization
  strcpy(mcom,"CALL FCN 1");  len = strlen(mcom);
  mncomd_(fcn, mcom, &icondn, &null, len); 
  fflush(FP_STDOUT);

  if ( DO_H0marg ) {
    // first loop over data to determine data-theory offset ...
    // this is sort'of like analytic marginalization over H0
    double sum_mures = 0.0, sum_wgt=0.0, wgt, mures, muerr, muoff ;
    double pia, pcc;
    for (n=0; n< NSN_DATA; ++n)  {
      cutmask  = INFO_DATA.TABLEVAR.CUTMASK[n] ; 
      if ( cutmask ) { continue; }
      mures = INFO_DATA.mures[n];
      muerr = INFO_DATA.muerr[n];

      pcc        = INFO_DATA.probcc_beams[n];
      pia        = 1.0 - pcc;
      if ( pia < 1.0E-6 ) { pia = 1.0E-6; } 
      muerr /= sqrt(pia);

      wgt   = 1.0/(muerr*muerr);
      sum_wgt   += wgt;
      sum_mures += (mures*wgt);
    }
    
    
    muoff        = sum_mures / sum_wgt;
    M0_DEFAULT  += muoff;  // adjust M0 to account for unknown H0
    fprintf(FP_STDOUT, "%s:\t M0-shift = %.4f for approx H0 marg. \n", 
	    KEY_GREP_CHI2MAX_UPDATE, muoff); 
    fflush(FP_STDOUT);

    // call chi2 fun 2nd time, here with updated M0_DEFAULT
    exec_mnparm(); 
    mncomd_(fcn, mcom, &icondn, &null, len); 
    fflush(FP_STDOUT);

  } // end DO_H0marg


  for(idsample=0; idsample < MXNUM_SAMPLE; idsample++ ) { n_fail[idsample] = 0; }

  // - - - - - -
  // check chi2 for each event and apply cut
  for (n=0; n< NSN_DATA; ++n)  {
    cutmask  = INFO_DATA.TABLEVAR.CUTMASK[n] ; 
    if ( cutmask ) { continue; }

    chi2     = INFO_DATA.chi2[n];
    name     = INFO_DATA.TABLEVAR.name[n];
    idsurvey = INFO_DATA.TABLEVAR.IDSURVEY[n];
    idsample = INFO_DATA.TABLEVAR.IDSAMPLE[n];

    field    = INFO_DATA.TABLEVAR.field[n];   
    survey   = SURVEY_INFO.SURVEYDEF_LIST[idsurvey] ;

    if ( DOCUT_GLOBAL ) 
      { chi2max = INPUTS.chi2max ; }
    else 
      { chi2max = INPUTS.chi2max_list[idsurvey]; }

    /*
    if ( chi2 > 8.0 ) {
      printf(" xxx %s: chi2(%8s) = %.2f \n", fnam, name, chi2);
      fflush(stdout);
    }
    */

    FAILCUT = ( chi2 > chi2max );
    if ( FAILCUT ) {
      char str_chi2[40];
      sprintf(str_chi2, "Chi2(%s) = %.2f  ", name, chi2 );
      if ( idsample >= 0 ) { n_fail[idsample]++ ; }

      if ( SCORE_ONLY ) {
	// opt_chi2max=3 anchor pass: score, report, apply nothing
	sprintf(msg_fail, "%s -> would reject, NOT applied (anchor pass)   (%s/%s)",
		str_chi2, survey, field);
	NSCORE_FAIL++ ;
      }
      else if ( DOCUT_APPLY )  {
	sprintf(msg_fail, "%s -> reject   (%s/%s)", str_chi2, survey, field);
	setbit_CUTMASK(n, CUTBIT_CHI2, &INFO_DATA.TABLEVAR);
	NREJ++ ;
      }
      else {
	// do NOT cut; instead, set fit wgt = 0 via MUERR -> huge number
	sprintf(msg_fail, "%s -> fit wgt = 0", str_chi2);
	INFO_DATA.set_fitwgt0[n] = true;
      }

      // print one-line fail summary, EXCEPT for subprocess/Dust2dust
      if ( !SUBPROCESS.USE ) {
	fprintf(FP_STDOUT, "\t %s \n", msg_fail);  // no KEY_GREP here to avoid overdose
      }
    } // end FAILCUT
    
  } // end n loop over SN


  if ( SCORE_ONLY ) {
    fprintf(FP_STDOUT, "%s: ANCHOR pass (opt_chi2max=3): "
	    "%d events above threshold, NONE rejected;\n", KEY_GREP_CHI2MAX_UPDATE, NSCORE_FAIL);

    fprintf(FP_STDOUT,"%s: the anchor fit uses the FULL sample and defines the frozen "
	    "scoring denominator.\n", KEY_GREP_CHI2MAX_UPDATE );
    fflush(FP_STDOUT);
    fprintf(FP_STDOUT, "%s: Finished %s\n", KEY_GREP_CHI2MAX_UPDATE, fnam); 
    fflush(FP_STDOUT);
    DO_H0marg = false ;
    return ;
  }

 
  fprintf(FP_STDOUT, "%s: rejects TOTAL: %d events \n", KEY_GREP_CHI2MAX_UPDATE, NREJ);

  // Dec 2025: write chi2max reject by IDSAMPLE
  int n_f;
  for(idsample=0; idsample < NSAMPLE_BIASCOR; idsample++ ) {
    n_f = n_fail[idsample];
    name = SAMPLE_BIASCOR[idsample].NAME;
    if ( n_f > 0 ) {
      fprintf(FP_STDOUT, "%s: rejects for IDSAMPLE=%d(%s): %d events \n",
	      KEY_GREP_CHI2MAX_UPDATE, idsample, name, n_f);
    }
  }
  fflush(FP_STDOUT);

  if ( INPUTS.cutwin_only ) {
    int n_unset = 0;
    for ( n=0; n < NSN_DATA; n++ ) 
      { n_unset += unsetbit_CUTMASK(n, CUTBIT_BIASCOR, &INFO_DATA.TABLEVAR ) ; }
    fprintf(FP_STDOUT,"%s:\t For cutwin_only: restore %d events that failed valid BiasCor", 
	    KEY_GREP_CHI2MAX_UPDATE, n_unset);
  }


  if ( NREJ > 0 && !INPUTS.cutwin_only) { 
    fprintf(FP_STDOUT, "\n%s: Setup z-bins again after chi2max cut: \n", KEY_GREP_CHI2MAX_UPDATE);
    setup_zbins_fit(); 
  }  
 
  fprintf(FP_STDOUT, "%s: Finished %s\n", KEY_GREP_CHI2MAX_UPDATE, fnam); fflush(FP_STDOUT);
  fflush(FP_STDOUT);

  DO_H0marg   = false ;

  return ;

} // end applyCut_chi2max


// ******************************************
bool use_opt_chi2max(void) {

  // Created Aug 2026 (TZ Tang)
  // Return true if opt_chi2max adds extra fit pass(es) to this call of
  // SALT2mu_DRIVER_EXEC.  Limited to the FIRST driver call so that driver
  // re-entry (crazy-M0, NSPLITRAN, SUBPROCESS) cannot iterate unbounded.

  if ( INPUTS.opt_chi2max   <= 1 )     { return false; }
  if ( NCALL_SALT2mu_DRIVER_EXEC > 1 ) { return false; }

  // same conditions under which applyCut_chi2max does nothing
  if ( INPUTS.iflag_chi2max == 0 )       { return false; } // no chi2max input
  if ( INPUTS.SELECT_CUTWIN.L_DISABLE )  { return false; } // CUTWIN NONE
  if ( INPUTS.cutwin_only )              { return false; } // no fit to re-score

  return true;

} // end use_opt_chi2max


// ******************************************
void rescore_chi2max(void) {

  // Created Aug 2026 (TZ Tang) for opt_chi2max=2.
  // Re-score the chi2max cut ONCE against the CONVERGED fit (converged
  // params and sigint), starting from the FULL sample so that pre-fit
  // rejects can return; caller then refits once.  Called from
  // SALT2mu_DRIVER_EXEC after the sigint iteration has finished.
  // Cut bits are cleared BEFORE recalc_dataCov and FCN (both skip flagged
  // events), the one-way tallies are rebuilt, and two FCN calls cancel the
  // fitflag_sigmb=2 log term exactly as applyCut_chi2max does pre-fit.
  // biasCor maps are NOT rebuilt here; that matches the legacy cut.

  int  NSN_DATA       = INFO_DATA.TABLEVAR.NSN_ALL ;
  int  iflag_chi2max  = INPUTS.iflag_chi2max ;
  int  IFLAG_APPLY    = DOFLAG_SELECT_APPLY ;
  int  IFLAG_GLOBAL   = 4 ;

  bool DOCUT_APPLY   = (iflag_chi2max & IFLAG_APPLY)   > 0 ;
  bool DOCUT_GLOBAL  = (iflag_chi2max & IFLAG_GLOBAL ) > 0 ;

  int  DOFIT_FLAG_ORIG = DOFIT_FLAG ;
  int  MASK_CHI2       = CUTMASK_LIST[CUTBIT_CHI2] ;

  // set_fitwgt0 (and its CUTWIN companion) are malloc'ed only with a biasCor file
  bool HAS_FITWGT0     = ( INFO_DATA.set_fitwgt0 != NULL &&
			   INFO_DATA.set_fitwgt0_cutwin != NULL ) ;

  double chi2max, chi2 ;
  int  len, icondn, n, cutmask, idsurvey ;
  int  NREJ1=0, NREJ2=0, NBACK=0, NNEW=0, NCHANGE ;
  int  NMINBIN_BEFORE=0, NMINBIN_AFTER=0 ;
  const int null=0 ;
  bool FAILCUT, rej2 ;
  bool *REJ1 ;
  char mcom[60], *name, *survey, *field ;
  char fnam[] = "rescore_chi2max" ;

  // ----------- BEGIN ------------

  fprintf(FP_STDOUT, "\n%s: Begin %s "
	  "(re-score chi2max vs. converged fit, then refit once)\n", 
	  KEY_GREP_CHI2MAX_UPDATE, fnam);
  fflush(FP_STDOUT);

  REJ1 = (bool*) malloc( (NSN_DATA+1) * sizeof(bool) );

  // - - - 1+2. remember the pass-1 chi2max decision, then undo it - - -
  for (n=0; n < NSN_DATA; ++n)  {
    REJ1[n] = ( (INFO_DATA.TABLEVAR.CUTMASK[n] & MASK_CHI2) > 0 ) ;
    if ( HAS_FITWGT0 && INFO_DATA.set_fitwgt0[n] &&
	 !INFO_DATA.set_fitwgt0_cutwin[n] )  { REJ1[n] = true; }
    if ( REJ1[n] ) { NREJ1++ ; }

    if ( INFO_DATA.TABLEVAR.CUTMASK[n] == CUTMASK_LIST[CUTBIT_MINBIN] ) 
      { NMINBIN_BEFORE++ ; }

    unsetbit_CUTMASK(n, CUTBIT_CHI2,   &INFO_DATA.TABLEVAR );
    unsetbit_CUTMASK(n, CUTBIT_MINBIN, &INFO_DATA.TABLEVAR );

    // restore the de-weight requested by CUTWIN(FITWGT0); drop only ours
    if ( HAS_FITWGT0 ) 
      { INFO_DATA.set_fitwgt0[n] = INFO_DATA.set_fitwgt0_cutwin[n] ; }
  }

  // - - - 3. reset the one-way tallies for the two bits we just cleared - - -
  INFO_DATA.TABLEVAR.NSN_CUTBIT[CUTBIT_CHI2]     = 0 ;
  NSTORE_CUTBIT[EVENT_TYPE_DATA][CUTBIT_CHI2]    = 0 ;
  INFO_DATA.TABLEVAR.NSN_CUTBIT[CUTBIT_MINBIN]   = 0 ;
  NSTORE_CUTBIT[EVENT_TYPE_DATA][CUTBIT_MINBIN]  = 0 ;

  // re-derive the z-bin float flags on the full (pre-chi2-cut) sample;
  // this reproduces the state MINUIT's FIX commands were issued for
  fprintf(FP_STDOUT, "\n%s: Setup z-bins again before chi2max re-score: \n", KEY_GREP_CHI2MAX_UPDATE);
  setup_zbins_fit();

  for (n=0; n < NSN_DATA; ++n)  {
    if ( INFO_DATA.TABLEVAR.CUTMASK[n] == CUTMASK_LIST[CUTBIT_MINBIN] ) 
      { NMINBIN_AFTER++ ; }
  }

  // - - - 4. converged error model for the full sample - - -
  fprintf(FP_STDOUT, "%s:\t re-score error model: %s = %.5f (converged)\n",
	  KEY_GREP_CHI2MAX_UPDATE, FITRESULT.PARNAME[IPAR_COVINT_PARAM], FITINP.COVINT_PARAM_FIX );
  recalc_dataCov();

  // - - - 5. repopulate chi2 for every event at the converged params - - -
  DO_H0marg  = true ;            // forces iflag=3 inside MNCHI2FUN
  DOFIT_FLAG = FITFLAG_CHI2 ;    // required there to refresh muerrsq_last

  strcpy(mcom,"CALL FCN 1");  len = strlen(mcom);
  mncomd_(fcn, mcom, &icondn, &null, len);   fflush(FP_STDOUT);
  mncomd_(fcn, mcom, &icondn, &null, len);   fflush(FP_STDOUT);

  DO_H0marg  = false ;
  DOFIT_FLAG = DOFIT_FLAG_ORIG ;

  // - - - 6. apply the threshold again, exactly as applyCut_chi2max does - -
  for (n=0; n < NSN_DATA; ++n)  {
    cutmask  = INFO_DATA.TABLEVAR.CUTMASK[n] ;
    if ( cutmask ) { continue; }

    chi2     = INFO_DATA.chi2[n];
    idsurvey = INFO_DATA.TABLEVAR.IDSURVEY[n];

    if ( DOCUT_GLOBAL )
      { chi2max = INPUTS.chi2max ; }
    else
      { chi2max = INPUTS.chi2max_list[idsurvey]; }

    FAILCUT = ( chi2 > chi2max );
    if ( FAILCUT ) {
      NREJ2++ ;
      if ( DOCUT_APPLY )
	{ setbit_CUTMASK(n, CUTBIT_CHI2, &INFO_DATA.TABLEVAR); }
      else if ( HAS_FITWGT0 )
	{ INFO_DATA.set_fitwgt0[n] = true; }
    }
  } // end n loop

  // - - - 7. report - - -
  for (n=0; n < NSN_DATA; ++n)  {
    rej2 = ( (INFO_DATA.TABLEVAR.CUTMASK[n] & MASK_CHI2) > 0 ) ;
    if ( HAS_FITWGT0 && INFO_DATA.set_fitwgt0[n] &&
	 !INFO_DATA.set_fitwgt0_cutwin[n] )  { rej2 = true; }
    if (  REJ1[n] && !rej2 ) { NBACK++ ; }
    if ( !REJ1[n] &&  rej2 ) { NNEW++  ; }
  }
  NCHANGE = NBACK + NNEW ;

  fprintf(FP_STDOUT, "%s re-score: "
	  "%d rejected in pass 1 -> %d rejected in pass 2 "
	  "(%d returned, %d newly rejected)\n",
	  KEY_GREP_CHI2MAX_UPDATE, NREJ1, NREJ2, NBACK, NNEW );

  if ( NCHANGE > 0 && NCHANGE <= 20 ) {
    for (n=0; n < NSN_DATA; ++n)  {
      rej2 = ( (INFO_DATA.TABLEVAR.CUTMASK[n] & MASK_CHI2) > 0 ) ;
      if ( HAS_FITWGT0 && INFO_DATA.set_fitwgt0[n] &&
	   !INFO_DATA.set_fitwgt0_cutwin[n] )  { rej2 = true; }
      if ( REJ1[n] == rej2 ) { continue; }
      name     = INFO_DATA.TABLEVAR.name[n];
      idsurvey = INFO_DATA.TABLEVAR.IDSURVEY[n];
      survey   = SURVEY_INFO.SURVEYDEF_LIST[idsurvey] ;
      field    = INFO_DATA.TABLEVAR.field[n];
      fprintf(FP_STDOUT, "%s:\t %-8s chi2=%8.2f -> %s   (%s/%s)\n",
	      KEY_GREP_CHI2MAX_UPDATE, name, INFO_DATA.chi2[n],
	      rej2 ? "reject" : "restore", survey, field );
    }
  }

  // z-bin accounting: how many events pass 1 had pushed below min_per_zbin
  if ( NMINBIN_BEFORE != NMINBIN_AFTER ) {
    fprintf(FP_STDOUT, "%s:   min_per_zbin: %d event(s) restored that pass-1 "
	    "chi2max removals had pushed below the threshold.\n",
	    KEY_GREP_CHI2MAX_UPDATE, NMINBIN_BEFORE - NMINBIN_AFTER );
  }
  if ( NMINBIN_AFTER > 0 ) {
    fprintf(FP_STDOUT, "%s:   min_per_zbin: %d event(s) are below the threshold "
	    "on the full sample and are not re-scored\n"
	    "%s:         (a fresh fit excludes the same events).\n",
	    KEY_GREP_CHI2MAX_UPDATE, NMINBIN_AFTER, KEY_GREP_CHI2MAX_UPDATE );
  }

  // clear CUTBIT_MINBIN once more so that the pass-2 setup_zbins_fit derives
  // the z-bin float flags from the RE-CUT sample, with exec_mnparm right
  // behind it to keep MINUIT's FIX state in step
  for (n=0; n < NSN_DATA; ++n) 
    { unsetbit_CUTMASK(n, CUTBIT_MINBIN, &INFO_DATA.TABLEVAR ); }
  INFO_DATA.TABLEVAR.NSN_CUTBIT[CUTBIT_MINBIN]   = 0 ;
  NSTORE_CUTBIT[EVENT_TYPE_DATA][CUTBIT_MINBIN]  = 0 ;

  // record provenance for the YAML output
  DID_CHI2MAX_RESCORE  = true ;
  NREJ_CHI2MAX_PASS1   = NREJ1 ;
  NREJ_CHI2MAX_PASS2   = NREJ2 ;

  fprintf(FP_STDOUT, "%s: Finished %s\n", KEY_GREP_CHI2MAX_UPDATE, fnam);
  fflush(FP_STDOUT);

  free(REJ1);

  return ;

} // end rescore_chi2max


// ******************************************
bool anchor_pass_chi2max(void) {

  // Created Aug 2026 (TZ Tang) for opt_chi2max=3.
  // True while applyCut_chi2max() runs as the ANCHOR pass (score and
  // report, reject nothing).  False for opt_chi2max=1/2, whose code
  // paths are untouched.

  if ( INPUTS.opt_chi2max < 3 ) { return false; }
  return use_opt_chi2max();

} // end anchor_pass_chi2max


// ******************************************
bool iterate_chi2max(int iter, bool LAST) {

  // Created Aug 2026 (TZ Tang) for opt_chi2max=3.
  // One membership iteration of the anchored fixed point, called from
  // SALT2mu_DRIVER_EXEC after fit pass 'iter' converges; LAST=true forces
  // termination.
  //   Returns true  -> membership changed; caller refits.
  //   Returns false -> iteration terminated, with the membership of the
  //                    just-finished fit restored; do not refit.
  // The scoring denominator DENOM[n] is frozen at the anchor (full-sample)
  // fit, and chi2_score = mures^2/DENOM[n] is re-scored against the
  // current mean model each pass.  Re-deriving sigint on the trimmed
  // sample each pass is a ratchet (each removal shrinks sigint and raises
  // every other chi2), hence the anchor.  Each pass still fits its own
  // sigint; only the CUT denominator is frozen.  INFO_DATA.chi2 is not
  // reused because FCN fills it with the current muerrsq (+ log-sigma
  // term for fitflag_sigmb=2).  Same clear-bits-first discipline as
  // rescore_chi2max().

  int  NSN_DATA       = INFO_DATA.TABLEVAR.NSN_ALL ;
  int  iflag_chi2max  = INPUTS.iflag_chi2max ;
  int  IFLAG_GLOBAL   = 4 ;
  bool DOCUT_GLOBAL   = (iflag_chi2max & IFLAG_GLOBAL ) > 0 ;

  int  DOFIT_FLAG_ORIG = DOFIT_FLAG ;
  bool HAS_FITWGT0     = ( INFO_DATA.set_fitwgt0 != NULL &&
			   INFO_DATA.set_fitwgt0_cutwin != NULL ) ;
  bool ANCHOR          = ( iter == 1 );  // pass just finished = anchor pass

  double chi2max, chi2_score, mures, denom ;
  double *MUERRSQ_LAST_SAVE ;
  int  len, icondn, n, cutmask, idsurvey ;
  int  NREJ_CURR=0, NSCORE=0, NBACK=0, NNEW=0, NCHANGE, NDENOM=0, NBADDENOM=0 ;
  int  MEMD = (NSN_DATA+1) * sizeof(double);
  int  MEMB = (NSN_DATA+1) * sizeof(bool);
  const int null=0 ;
  bool CONVERGED=false, TWOCYCLE=false, SAME1, SAME2, DO_REFIT ;
  char mcom[60], *name, *survey, *field ;
  char fnam[] = "iterate_chi2max" ;

  // ----------- BEGIN ------------

  fprintf(FP_STDOUT, "\n%s: Begin %s: chi2max re-score iteration %d "
	  "(anchored fixed point)\n", KEY_GREP_CHI2MAX_UPDATE, fnam, iter );
  fflush(FP_STDOUT);

  if ( ANCHOR ) {
    DENOM_CHI2MAX_RESCORE = (double*) malloc(MEMD);
    SCORE_CHI2MAX_RESCORE = (double*) malloc(MEMD);
    REJ_CHI2MAX_PREV1     = (bool  *) malloc(MEMB);
    REJ_CHI2MAX_PREV2     = (bool  *) malloc(MEMB);
    REJ_CHI2MAX_CURR      = (bool  *) malloc(MEMB);
    for(n=0; n < NSN_DATA; n++ ) {
      DENOM_CHI2MAX_RESCORE[n] = -9.0 ;
      SCORE_CHI2MAX_RESCORE[n] = -9.0 ;
      // membership_0 and membership_-1 = the full sample (nothing rejected)
      REJ_CHI2MAX_PREV1[n] = false ;
      REJ_CHI2MAX_PREV2[n] = false ;
      REJ_CHI2MAX_CURR[n]  = false ;
    }
    NITER_CHI2MAX_RESCORE     = 0 ;
    CONVERGED_CHI2MAX_RESCORE = false ;
    TWOCYCLE_CHI2MAX_RESCORE  = false ;
  }

  // Snapshot muerrsq_last from the just-finished fit; if this is the LAST
  // iteration it is restored before the closing FCN, so the FITRES CHI2
  // column carries the same log term as a single-pass fit would write.
  MUERRSQ_LAST_SAVE = (double*) malloc(MEMD);
  for (n=0; n < NSN_DATA; ++n)
    { MUERRSQ_LAST_SAVE[n] = INFO_DATA.muerrsq_last[n] ; }

  // - - - 1. undo the current chi2max/MINBIN decision on every event - - -
  for (n=0; n < NSN_DATA; ++n)  {
    unsetbit_CUTMASK(n, CUTBIT_CHI2,   &INFO_DATA.TABLEVAR );
    unsetbit_CUTMASK(n, CUTBIT_MINBIN, &INFO_DATA.TABLEVAR );
    if ( HAS_FITWGT0 )
      { INFO_DATA.set_fitwgt0[n] = INFO_DATA.set_fitwgt0_cutwin[n] ; }
  }
  INFO_DATA.TABLEVAR.NSN_CUTBIT[CUTBIT_CHI2]     = 0 ;
  NSTORE_CUTBIT[EVENT_TYPE_DATA][CUTBIT_CHI2]    = 0 ;
  INFO_DATA.TABLEVAR.NSN_CUTBIT[CUTBIT_MINBIN]   = 0 ;
  NSTORE_CUTBIT[EVENT_TYPE_DATA][CUTBIT_MINBIN]  = 0 ;

  fprintf(FP_STDOUT, "\n Setup z-bins on the full sample before scoring: \n");
  setup_zbins_fit();

  // - - - 2. current converged error model, then refresh every event - - -
  fprintf(FP_STDOUT, "\t fitted %s of this pass = %.5f "
	  "(NOT used as the scoring denominator)\n",
	  FITRESULT.PARNAME[IPAR_COVINT_PARAM], FITINP.COVINT_PARAM_FIX );
  recalc_dataCov();

  DO_H0marg  = true ;            // forces iflag=3 inside MNCHI2FUN
  DOFIT_FLAG = FITFLAG_CHI2 ;    // required there to refresh muerrsq_last

  strcpy(mcom,"CALL FCN 1");  len = strlen(mcom);
  mncomd_(fcn, mcom, &icondn, &null, len);   fflush(FP_STDOUT);
  mncomd_(fcn, mcom, &icondn, &null, len);   fflush(FP_STDOUT);

  DO_H0marg  = false ;

  // - - - 3. anchor pass: FREEZE the scoring denominator - - -
  // Freeze muerr^2 (not the FCN's muerrsq; one ulp apart): MUERR is what
  // the FITRES writes, i.e. what a user reproducing the cut would use.
  if ( ANCHOR ) {
    for (n=0; n < NSN_DATA; ++n)  {
      if ( INFO_DATA.TABLEVAR.CUTMASK[n] ) { continue; }
      DENOM_CHI2MAX_RESCORE[n] = INFO_DATA.muerr[n] * INFO_DATA.muerr[n] ;
      NDENOM++ ;
    }
    fprintf(FP_STDOUT, "   FREEZE scoring denominator at the ANCHOR "
	    "(full-sample) fit:\n"
	    "      %s = %.5f,  %d events with frozen MUERR^2.\n",
	    FITRESULT.PARNAME[IPAR_COVINT_PARAM], FITINP.COVINT_PARAM_FIX,
	    NDENOM );
  }

  // - - - 4. score every event against the CURRENT mean model - - -
  for (n=0; n < NSN_DATA; ++n)  {
    REJ_CHI2MAX_CURR[n]      = false ;
    SCORE_CHI2MAX_RESCORE[n] = -9.0 ;

    cutmask  = INFO_DATA.TABLEVAR.CUTMASK[n] ;
    if ( cutmask ) { continue; }   // rejected by some OTHER cut; stays out

    denom = DENOM_CHI2MAX_RESCORE[n] ;
    if ( denom <= 0.0 ) { NBADDENOM++ ; continue; }  // never scored at anchor

    idsurvey = INFO_DATA.TABLEVAR.IDSURVEY[n];
    if ( DOCUT_GLOBAL )
      { chi2max = INPUTS.chi2max ; }
    else
      { chi2max = INPUTS.chi2max_list[idsurvey]; }

    mures      = INFO_DATA.mures[n] ;
    chi2_score = mures*mures/denom ;
    SCORE_CHI2MAX_RESCORE[n] = chi2_score ;
    NSCORE++ ;

    if ( chi2_score > chi2max ) { REJ_CHI2MAX_CURR[n] = true; NREJ_CURR++ ; }
  }

  if ( NBADDENOM > 0 ) {
    fprintf(FP_STDOUT, "   WARNING: %d event(s) have no frozen denominator "
	    "(not in the anchor fit) and are left in the sample.\n", NBADDENOM);
  }

  NITER_CHI2MAX_RESCORE       = iter ;
  NREJ_CHI2MAX_ITER[iter]     = NREJ_CURR ;

  // - - - 5. compare with the two previous memberships - - -
  SAME1 = SAME2 = true ;
  for (n=0; n < NSN_DATA; ++n)  {
    if ( REJ_CHI2MAX_CURR[n] != REJ_CHI2MAX_PREV1[n] ) { SAME1 = false; }
    if ( REJ_CHI2MAX_CURR[n] != REJ_CHI2MAX_PREV2[n] ) { SAME2 = false; }
    if (  REJ_CHI2MAX_PREV1[n] && !REJ_CHI2MAX_CURR[n] ) { NBACK++ ; }
    if ( !REJ_CHI2MAX_PREV1[n] &&  REJ_CHI2MAX_CURR[n] ) { NNEW++  ; }
  }
  NCHANGE = NBACK + NNEW ;

  CONVERGED = SAME1 ;
  TWOCYCLE  = ( !SAME1 && SAME2 && iter >= 2 );

  fprintf(FP_STDOUT, "   iteration %d: %d of %d scored events rejected "
	  "(%d returned, %d newly rejected vs. the fitted membership)\n",
	  iter, NREJ_CURR, NSCORE, NBACK, NNEW );

  if ( NCHANGE > 0 && NCHANGE <= 20 ) {
    for (n=0; n < NSN_DATA; ++n)  {
      if ( REJ_CHI2MAX_CURR[n] == REJ_CHI2MAX_PREV1[n] ) { continue; }
      name     = INFO_DATA.TABLEVAR.name[n];
      idsurvey = INFO_DATA.TABLEVAR.IDSURVEY[n];
      survey   = SURVEY_INFO.SURVEYDEF_LIST[idsurvey] ;
      field    = INFO_DATA.TABLEVAR.field[n];
      fprintf(FP_STDOUT, "\t %-8s chi2_score=%8.2f -> %s   (%s/%s)\n",
	      name, SCORE_CHI2MAX_RESCORE[n],
	      REJ_CHI2MAX_CURR[n] ? "reject" : "restore", survey, field );
    }
  }

  // - - - 6. decide: another pass, or stop here - - -
  DO_REFIT = ( !CONVERGED && !TWOCYCLE && !LAST );

  if ( CONVERGED ) {
    CONVERGED_CHI2MAX_RESCORE = true ;
    fprintf(FP_STDOUT, "%s: re-score CONVERGED after %d iteration(s); "
	    "final rejected = %d\n", KEY_GREP_CHI2MAX_UPDATE, iter, NREJ_CURR );
  }
  else if ( TWOCYCLE ) {
    TWOCYCLE_CHI2MAX_RESCORE = true ;
    fprintf(FP_STDOUT,
	    "\n *** %s WARNING: re-score TWO-CYCLE at iteration %d ***\n"
	    "%s:   The membership oscillates between two sets; there is no fixed "
	    "point.\n", KEY_GREP_CHI2MAX_UPDATE, iter,
	    KEY_GREP_CHI2MAX_UPDATE);
    fprintf(FP_STDOUT, "   set A (KEPT; the membership of the reported fit):");
    for (n=0; n < NSN_DATA; ++n)  {
      if ( REJ_CHI2MAX_PREV1[n] )
	{ fprintf(FP_STDOUT, " %s", INFO_DATA.TABLEVAR.name[n] ); }
    }
    fprintf(FP_STDOUT, "\n%s:   set B (discarded; scored at iteration %d):", 
	    KEY_GREP_CHI2MAX_UPDATE, iter);
    for (n=0; n < NSN_DATA; ++n)  {
      if ( REJ_CHI2MAX_CURR[n] )
	{ fprintf(FP_STDOUT, " %s", INFO_DATA.TABLEVAR.name[n] ); }
    }
    fprintf(FP_STDOUT, "\n%s: Keeping set A so that the reported fit and the "
	    "written sample agree.\n\n", KEY_GREP_CHI2MAX_UPDATE);
  }
  else if ( LAST ) {
    fprintf(FP_STDOUT,
	    "\n *** %s WARNING: chi2max re-score did NOT converge in %d "
	    "iterations ***\n"
	    "%s:   Keeping the membership of the reported fit "
	    "(%d rejected); the last scoring pass wanted %d.\n\n",
	    KEY_GREP_CHI2MAX_UPDATE, MXITER_CHI2MAX_RESCORE, 
	    KEY_GREP_CHI2MAX_UPDATE, NREJ_CHI2MAX_ITER[iter-1], NREJ_CURR );
  }

  // trajectory line, printed every iteration so a truncated log still has it
  fprintf(FP_STDOUT, "%s:   NREJ trajectory (iter 1..%d): 0", KEY_GREP_CHI2MAX_UPDATE, iter);
  { int k; for(k=1; k <= iter; k++ )
      { fprintf(FP_STDOUT, " -> %d", NREJ_CHI2MAX_ITER[k]); } }
  fprintf(FP_STDOUT, "\n");

  fflush(FP_STDOUT);

  // - - - 7. commit a membership - - -
  if ( DO_REFIT ) {
    // adopt membership_k and let the driver refit on it
    for (n=0; n < NSN_DATA; ++n)  {
      if ( REJ_CHI2MAX_CURR[n] )
	{ setbit_CUTMASK(n, CUTBIT_CHI2, &INFO_DATA.TABLEVAR); }
    }
    // shift the history: membership_{k-1} -> {k-2},  membership_k -> {k-1}
    for (n=0; n < NSN_DATA; ++n)  {
      REJ_CHI2MAX_PREV2[n] = REJ_CHI2MAX_PREV1[n] ;
      REJ_CHI2MAX_PREV1[n] = REJ_CHI2MAX_CURR[n] ;
    }
    // clear CUTBIT_MINBIN so the next pass's setup_zbins_fit derives the
    // z-bin float flags from the RE-CUT sample, with exec_mnparm right behind
    // it to keep MINUIT's FIX state in step
    for (n=0; n < NSN_DATA; ++n)
      { unsetbit_CUTMASK(n, CUTBIT_MINBIN, &INFO_DATA.TABLEVAR ); }
    INFO_DATA.TABLEVAR.NSN_CUTBIT[CUTBIT_MINBIN]   = 0 ;
    NSTORE_CUTBIT[EVENT_TYPE_DATA][CUTBIT_MINBIN]  = 0 ;

    DOFIT_FLAG = DOFIT_FLAG_ORIG ;
    free(MUERRSQ_LAST_SAVE);
    fprintf(FP_STDOUT, "%s: Finished %s -> refit on the new membership\n", 
	    KEY_GREP_CHI2MAX_UPDATE, fnam);
    fflush(FP_STDOUT);
    return true ;
  }

  // Terminating.  Restore membership_{k-1}, which is the set the fit that
  // was just reported actually used, so that the fit results, the event
  // statistics and the written sample all describe the same events.  When
  // the iteration CONVERGED this is identical to membership_k.
  for (n=0; n < NSN_DATA; ++n)  {
    if ( REJ_CHI2MAX_PREV1[n] )
      { setbit_CUTMASK(n, CUTBIT_CHI2, &INFO_DATA.TABLEVAR); }
  }
  // Audit trail.  The per-iteration block above prints only events whose
  // verdict CHANGED, which goes silent on exactly the events under dispute
  // (an event that is scored just under the threshold every iteration never
  // changes and never prints).  So on the way out, print the whole final
  // reject list with its score, and the highest-scoring events that were
  // KEPT, which is where a reader looks to see how close the call was.
  fprintf(FP_STDOUT, "   final membership audit: the set below is the one the "
	  "reported fit used\n"
	  "      (%s); each score is mures^2/DENOM_anchor "
	  "as of iteration %d.\n",
	  CONVERGED ? "re-derived unchanged by the last iteration"
	            : "NOT re-derived -- see the warning above", iter );
  for (n=0; n < NSN_DATA; ++n)  {
    if ( !REJ_CHI2MAX_PREV1[n] ) { continue; }
    idsurvey = INFO_DATA.TABLEVAR.IDSURVEY[n];
    survey   = SURVEY_INFO.SURVEYDEF_LIST[idsurvey] ;
    fprintf(FP_STDOUT, "\t REJECT %-8s score=%8.2f   (%s/%s)\n",
	    INFO_DATA.TABLEVAR.name[n], SCORE_CHI2MAX_RESCORE[n],
	    survey, INFO_DATA.TABLEVAR.field[n] );
  }
  { int k, ibest ; double best ; bool *shown = (bool*) malloc(MEMB) ;
    for (n=0; n < NSN_DATA; ++n) { shown[n] = false; }
    for (k=0; k < 5; k++ ) {
      ibest = -9 ;  best = -1.0 ;
      for (n=0; n < NSN_DATA; ++n)  {
	if ( REJ_CHI2MAX_PREV1[n] || shown[n] )   { continue; }
	if ( SCORE_CHI2MAX_RESCORE[n] <= best )   { continue; }
	best = SCORE_CHI2MAX_RESCORE[n] ;  ibest = n ;
      }
      if ( ibest < 0 ) { break; }
      shown[ibest] = true ;
      idsurvey = INFO_DATA.TABLEVAR.IDSURVEY[ibest];
      survey   = SURVEY_INFO.SURVEYDEF_LIST[idsurvey] ;
      fprintf(FP_STDOUT, "\t keep   %-8s score=%8.2f   (%s/%s)\n",
	      INFO_DATA.TABLEVAR.name[ibest], best,
	      survey, INFO_DATA.TABLEVAR.field[ibest] );
    }
    free(shown);
  }

  fprintf(FP_STDOUT, "\n%s: Setup z-bins on the final membership: \n", KEY_GREP_CHI2MAX_UPDATE);
  setup_zbins_fit();

  // Refresh FITRESULT and the per-event output arrays at the converged
  // parameters on that final membership.  The parameters, the covariances
  // (recalc_dataCov above ran at this pass's converged scatter) and the
  // membership are all the ones the last fit iteration used, so this
  // reproduces the state left by the fit's own "CALL FCN 3", including the
  // log-sigma reference that the CHI2 output column is measured against.
  for (n=0; n < NSN_DATA; ++n)
    { INFO_DATA.muerrsq_last[n] = MUERRSQ_LAST_SAVE[n] ; }

  strcpy(mcom,"CALL FCN 3");  len = strlen(mcom);
  mncomd_(fcn, mcom, &icondn, &null, len);   fflush(FP_STDOUT);

  DOFIT_FLAG = DOFIT_FLAG_ORIG ;

  // provenance for the YAML output.  PASS1 = what iteration 1 rejected (the
  // one-shot answer at the anchored denominator); PASS2 = what the KEPT
  // membership rejects, which differs from NREJ_CURR only when the iteration
  // stopped without a fixed point.
  { int NREJ_KEPT = 0 ;
    for (n=0; n < NSN_DATA; ++n) { if (REJ_CHI2MAX_PREV1[n]) { NREJ_KEPT++; } }
    DID_CHI2MAX_RESCORE = true ;
    NREJ_CHI2MAX_PASS1  = NREJ_CHI2MAX_ITER[1] ;
    NREJ_CHI2MAX_PASS2  = NREJ_KEPT ;
  }

  free(MUERRSQ_LAST_SAVE);
  free(DENOM_CHI2MAX_RESCORE);  DENOM_CHI2MAX_RESCORE = NULL ;
  free(SCORE_CHI2MAX_RESCORE);  SCORE_CHI2MAX_RESCORE = NULL ;
  free(REJ_CHI2MAX_PREV2);      REJ_CHI2MAX_PREV2     = NULL ;
  free(REJ_CHI2MAX_CURR);       REJ_CHI2MAX_CURR      = NULL ;
  free(REJ_CHI2MAX_PREV1);      REJ_CHI2MAX_PREV1     = NULL ;

  fprintf(FP_STDOUT, "%s: Finished %s -> no more passes\n", KEY_GREP_CHI2MAX_UPDATE, fnam);
  fflush(FP_STDOUT);

  return false ;

} // end iterate_chi2max


// *******************************
void check_redshifts(void) {
  check_vpec_sign();
}  // check_redshifts

// ******************************************
void check_vpec_sign(void) {

  // Created Oct 28 2020
  // For z in zwin_vpec_check, measure Hubble rms twice:
  // with current zHD, and with zHD recomputed with vpec sign flip.
  // if the sign flip has smaller RMS, abort with error message.
  //
  // Misc task: if zhel < 0 (does not exist), set zhel = zcmb
  // to allow processing very old FITRES files.
  //
  // Feb 10 2021: fix nasty delcaration bug: rms[0] -> rms[2]
  // Apr 24 2024: Adapted to BayeSN
  // Jun 18 2024: reject events with OPT_PHOTOZ > 0 to ensure zSPEC.
  
  
  double *zwin           = INPUTS.zwin_vpec_check ;
  double alpha           = INPUTS.parval[IPAR_ALPHA0] ;
  double beta            = INPUTS.parval[IPAR_BETA0] ;
  int    NSN_ALL         = INFO_DATA.TABLEVAR.NSN_ALL ;

  int isn, i, cutmask, NSN_SUM=0, OPT_PHOTOZ;
  double SUM_MURES[2], SUM_SQMURES[2], mean[2], rms[2], sgn_flip ;
  double zHD, zCMB, zHD_tmp, vpec, zpec;
  double mB, x1, c, mumodel, mures, dl, mu ;
  int LDMP = 0 ;
  char fnam[] = "check_vpec_sign" ;

  // ------- BEGIN -------

  if ( zwin[1] < 0.0001 ) { return; }

  for(i=0; i < 2; i++ ) 
    { SUM_MURES[i] = SUM_SQMURES[i] = 0.0 ;  }

  for(isn=0; isn < NSN_ALL; isn++ ) {
    cutmask    = INFO_DATA.TABLEVAR.CUTMASK[isn] ; 
    zHD        = (double)INFO_DATA.TABLEVAR.zhd[isn] ;
    OPT_PHOTOZ =  INFO_DATA.TABLEVAR.OPT_PHOTOZ[isn] ;
    
    
    if ( cutmask ) { continue; }
    if ( OPT_PHOTOZ > 0) { continue; }  // avoid photo-z, Jun 2024
    if ( zHD > zwin[1] ) { continue; }
    if ( zHD < zwin[0] ) { continue; }
    
    mB = x1 = c = mu = -999.0 ;

    // B.P.Done - strip off mu for BayeSN
    zCMB = (double)INFO_DATA.TABLEVAR.zcmb[isn] ;
    if ( INPUTS.ISMODEL_LCFIT_SALT2 ) {
      mB   = (double)INFO_DATA.TABLEVAR.fitpar[INDEX_d][isn] ;
      x1   = (double)INFO_DATA.TABLEVAR.fitpar[INDEX_s][isn] ;
      c    = (double)INFO_DATA.TABLEVAR.fitpar[INDEX_c][isn] ;
    }
    else if ( INPUTS.ISMODEL_LCFIT_BAYESN ) {
      mu   = (double)INFO_DATA.TABLEVAR.fitpar[INDEX_d][isn] ; 
    }
    else  {
      mB = x1 = c = mu = -9.0 ;
    }
    
    vpec = (double)INFO_DATA.TABLEVAR.vpec[isn] ; 
    zpec = fabs(vpec / LIGHT_km) ;
    if ( vpec == 0.0 ) { continue; }

    if (zHD < zCMB)
      { sgn_flip = +1.0 ; }
    else
      { sgn_flip = -1.0 ; }

    NSN_SUM++ ;  
    for(i=0; i < 2; i++ ) {

      if ( i ==0 ) 
	{ zHD_tmp = zHD;  } // nominal
      else 
	{ zHD_tmp += (sgn_flip*2.0*zpec); } // flip vpec sign

      dl = cosmodl_forFit(zHD_tmp, zHD_tmp, INPUTS.COSPAR); // zhel not needed here
      mumodel        = 5.0*log10(dl) + 25.0 ;
      if (INPUTS.ISMODEL_LCFIT_SALT2){
	mures   = mB  + alpha*x1 - beta*c - M0_DEFAULT - mumodel;
      }
      else if (INPUTS.ISMODEL_LCFIT_BAYESN) {
	mures   = mu - M0_DEFAULT - mumodel ;
      }
      else {
	mures = 0.0 ;
      }

      SUM_MURES[i]   += mures ;
      SUM_SQMURES[i] += (mures*mures) ;

      if ( LDMP && i == 0 && fabs(mures)>0.5 ) {
	char *name = INFO_DATA.TABLEVAR.name[isn] ;
	printf(" xxx %s: i=%3d  CID=%10s  mures=%8.3f \n", fnam, i, name, mures);
	fflush(stdout);
      }
    } // end loop over vpec(nominal) and vpec(flip)

  } // end isn loop

  // - - - -

  if ( NSN_SUM < 70 )   { return; }

  for(i=0; i < 2; i++ ) {
    mean[i] = SUM_MURES[i] / (double)NSN_SUM ;  (void)mean;
    rms[i]  = STD_from_SUMS(NSN_SUM, SUM_MURES[i], SUM_SQMURES[i]);
  }

  printf("\n %s with RMS(MURES) using N(%.3f<z<%.3f) = %d events:\n", 
	 fnam, zwin[0], zwin[1], NSN_SUM);
  printf("\t RMS(MURES,nominal)   = %.4f \n", rms[0] );
  printf("\t RMS(MURES,flip-vpec) = %.4f \n", rms[1] );
  fflush(stdout);

  if ( rms[1] < rms[0] ) {
    sprintf(c1err,"RMS(MURES) is smaller with sign-flip of vpec");
    sprintf(c2err,"See RMS(MURES) values above.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  if ( LDMP ) {  debugexit(fnam); }

  return ;

} // end check_vpec_sign


// ******************************************
void check_zhel(void) {
  
  // Created Dec 11 2020
  // If zhel does not exist, compute it from zHD and set zhelerr = zhderr.
  // This allows process old FITRES files that do not have zhel.

  float z0      = INFO_DATA.TABLEVAR.zhel[0]  ;
  bool SKIP     = (z0 > 0.0);
  if (SKIP) { return; }

  int  NSN_ALL  = INFO_DATA.TABLEVAR.NSN_ALL ;
  int  isn;
  double zhd, zhel ;
  char fnam[] = "check_zhel" ;

  // ------------- BEGIN ------------

  fprint_banner(FP_STDOUT,fnam);
  fprintf(FP_STDOUT,"\t zhel data column does not exist -> "
	  "set zhel = zhd" );

  for(isn=0; isn < NSN_ALL; isn++ ) {
    zhd     = (double)INFO_DATA.TABLEVAR.zhd[isn] ;
    zhel    = zhd; // WARNING: compute this later
    INFO_DATA.TABLEVAR.zhel[isn] = (float)zhel;    
  }


} // end check_zhel




// ******************************************
void check_duplicates_util(int EVENT_TYPE) {

  // Created Dec 2023
  // Use sorted redshift and its error to flag duplicates.
  // For data, check iflag_duplicates for what to do:
  //   0 -> nothing
  //   1 -> abort
  //   2 -> merge fitparams and cov into one LC
  //
  // For BIASCOR, exit program after reporting status
  //  (i.e., check for biasCor is interactive only)
  //
  // Apr 24 2024: Adapted for BayeSN
  
  char *STRTYPE     = STRING_EVENT_TYPE[EVENT_TYPE];
  bool IS_DATA      = EVENT_TYPE == EVENT_TYPE_DATA ;
  bool IS_BIASCOR   = EVENT_TYPE == EVENT_TYPE_BIASCOR ;
  int  MXSTORE      = MXSTORE_DUPLICATE ;
  int  debug_malloc = INPUTS.debug_malloc ;

  int  isn, isn2, nsn, MEMI, MEMB, IDSURVEY ;
  int  unsort, unsort2, *unsortList, ORDER_SORT   ;
  float  *zList, *cList, *sList, z, s, c  ;
  bool   *IS_DUPL;
  TABLEVAR_DEF *TABLEVAR = NULL ;
  char string_match_varlist[60], str_SIM_prefix[12], str_SIM_ab[40];
  char fnam[] = "check_duplicates_util" ;
  
  // ----------- BEGIN -----------

  sprintf(BANNER,"Begin %s for %s", fnam, STRTYPE);
  fprint_banner(FP_STDOUT,BANNER);

  // assign TABLEVAR based on event tyope
  if ( IS_DATA )  { 
    TABLEVAR = &INFO_DATA.TABLEVAR; 
    sprintf(string_match_varlist,"SNID"); // for print-dump only
    str_SIM_prefix[0] = str_SIM_ab[0] = 0;
  } 
  else if ( IS_BIASCOR ) { 
    TABLEVAR = &INFO_BIASCOR.TABLEVAR; 
    sprintf(string_match_varlist,"SIM_[z,c,x]"); // for print-dump only
    sprintf(str_SIM_prefix,"SIM_");
    str_SIM_prefix[0] = str_SIM_ab[0] = 0;
  }

  print_debug_malloc(+1*debug_malloc,fnam);
  nsn     = TABLEVAR->NSN_ALL ;

  MEMI = (nsn+1) * sizeof(int)   ;
  MEMB = (nsn+1) * sizeof(bool)  ;
  unsortList = (int    *)malloc(MEMI); // allocate sorted list
  IS_DUPL    = (bool   *)malloc(MEMB);

  check_malloc_pointer(unsortList, "unsortList", fnam);
  check_malloc_pointer(IS_DUPL,    "IS_DUPL",    fnam);

  for(isn=0; isn<nsn; isn++)  { IS_DUPL[isn] = false; }

  // beware that arrays are float (not double) to conserve memory

  // Apr 29 2026: use same arrays for both data and sim
  zList = TABLEVAR->zhd ;
  cList = TABLEVAR->fitpar[INDEX_c];  
  sList = TABLEVAR->fitpar[INDEX_s]; 


  ORDER_SORT = + 1 ; // increasing order
  sortFloat( nsn, zList, ORDER_SORT, unsortList ) ;

  bool  SAME, FOUND_DUPL ;
  int   NTMP, idup, evt ;
  float s2, c2, z2 ;
  char *snid, *snid2, *survey, snid_plus_survey[60] ;
  int  **UNSORT_DUPL;
  int  *NDUPL_LIST; // how many duplicates per set
  int  NDUPL_SET ; // number of duplicate sets
  int  NDUPL_TOT ; // includes those beyone storage capacity
  int  NDUPL_SN  ; // total number of SN controbuting to duplicates
  int  MXDUPL_PER_SET = 0, NDUPL_PER_SET = 0 ;
  int  N_UNIQUE = 0 ;

  MEMI = MXSTORE_DUPLICATE * sizeof(int);
  NDUPL_LIST  = (int*)  malloc(MEMI);
  UNSORT_DUPL = (int**) malloc( MXSTORE * sizeof(int*) );

  for(idup=0; idup < MXSTORE; idup++ )  {  
    NDUPL_LIST[idup] = 0 ; 
    UNSORT_DUPL[idup] = (int*) malloc(MXSET_DUPLICATE*sizeof(int)) ;
  }
  NDUPL_SET = NDUPL_TOT = NDUPL_SN = 0 ;

  // - - - - - - - - - - - - - - - -

  for ( isn=0; isn < nsn-1; isn++ ) {
    unsort  = unsortList[isn];
    z = zList[unsort];
    c = cList[unsort]; 
    s = sList[unsort]; 
    snid   = TABLEVAR->name[unsort];    

    NDUPL_PER_SET = 0 ;

    if ( IS_DUPL[isn] ) { continue; }  else { N_UNIQUE++ ; }

    isn2 = isn  ;      z2 = z; c2=c; s2=s;   FOUND_DUPL=false;

    while ( z == z2 && isn2 < nsn-1 ) {
      isn2++ ;
      unsort2    = unsortList[isn2];
      z2         = zList[unsort2];
      c2         = cList[unsort2];
      s2         = sList[unsort2];
      snid2      = TABLEVAR->name[unsort2];

      if ( IS_DATA ) 
	{ SAME  = ( strcmp(snid,snid2) == 0 ); }
      else if ( IS_BIASCOR ) 
	{ SAME  = ( z==z2 && c == c2 && s2==s ); }
      else 
	{ SAME = false; }

      if ( IS_DUPL[isn2] ) { continue; }
      if ( !SAME         ) { continue; }

      // we have a duplicate
      NDUPL_TOT++ ; 
      IS_DUPL[isn] = IS_DUPL[isn2] = true; 

      // store this duplicate
      if ( !FOUND_DUPL ) {
	// first duplicate for isn; store isn info
	FOUND_DUPL = true;
	NDUPL_SET++ ;  // increment number of duplicate sets
	NDUPL_SN++ ;
	NDUPL_PER_SET++ ;
	if ( NDUPL_SET <= MXSTORE ) {
	  NTMP = NDUPL_LIST[NDUPL_SET-1] ;
	  UNSORT_DUPL[NDUPL_SET-1][NTMP] = unsort ;
	  NDUPL_LIST[NDUPL_SET-1]++ ;
	}
      }

      // always store isn2 info
      NDUPL_PER_SET++ ;
      if ( NDUPL_SET <= MXSTORE ) {
	NTMP = NDUPL_LIST[NDUPL_SET-1] ;
	if( NTMP < MXSET_DUPLICATE ) 
	  { UNSORT_DUPL[NDUPL_SET-1][NTMP] = unsort2 ; }
	NDUPL_LIST[NDUPL_SET-1]++ ;
      }
      NDUPL_SN++ ;
     
    }  // end z==z2 (isn2 loop)
    if ( NDUPL_PER_SET > MXDUPL_PER_SET ) { MXDUPL_PER_SET = NDUPL_PER_SET; }

  } // end loop over isn

  // - - - - -
  if ( NDUPL_SET == 0 ) 
    { fprintf(FP_STDOUT, "\t No %s duplicates found. \n", STRTYPE ); goto DONE; }
  
  fprintf(FP_STDOUT, "   Found %d sets of %s duplicates from %d input events: \n", 
	  NDUPL_SET, STRTYPE, NDUPL_SN );  fflush(FP_STDOUT);

  int NDUPL_PRINT = 0;
  for(idup=0; idup < NDUPL_SET ; idup++ ) {

    if ( idup >= MXSTORE ) { continue; }

    NTMP   = NDUPL_LIST[idup] ;

    NDUPL_PRINT++ ;
    fprintf(FP_STDOUT, "  -> DUPL-%3.3d: %2d events with %s match: \n", 
	    idup, NTMP, string_match_varlist); 

    // print info for each event
    for(evt=0; evt < NTMP; evt++ ) {
      if ( evt >= MXSET_DUPLICATE ) { continue; }
      unsort   = UNSORT_DUPL[idup][evt] ; 
      snid     = TABLEVAR->name[unsort]; 
      IDSURVEY = TABLEVAR->IDSURVEY[unsort]; 
      survey   = SURVEY_INFO.SURVEYDEF_LIST[IDSURVEY] ;
      sprintf(snid_plus_survey,"%s(%s)", snid, survey);
      z      = zList[unsort]; 
      c      = cList[unsort]; 
      s      = sList[unsort];   

      if ( IS_BIASCOR && INPUTS.ISMODEL_LCFIT_SALT2) {
	sprintf(str_SIM_ab,"SIM_[a,b] = %.3f %.3f", 
		TABLEVAR->SIM_ALPHA[unsort], TABLEVAR->SIM_BETA[unsort] );
      }

      fprintf(FP_STDOUT,"\t SNID=%-20.20s %sz,c,s = %.5f %7.4f %7.4f  %s\n",
	      snid_plus_survey, str_SIM_prefix, z, c, s, str_SIM_ab); 
    }   

    fflush(FP_STDOUT);
  }

  fprintf(FP_STDOUT,"  Finished printing %d of %d sets of %s duplicates "
	  "(increase MXSTORE_DUPLICATE to see more)\n", 
	  NDUPL_PRINT, NDUPL_SET, STRTYPE ); 
  fprintf(FP_STDOUT,"  Max number of %s duplicates in one set: %d\n", 
	  STRTYPE, MXDUPL_PER_SET);
  fprintf(FP_STDOUT,"  Number of unique %s events: %d (of %d) \n",
	  STRTYPE, N_UNIQUE, nsn);
  
  // - - - - - - -
  fflush(FP_STDOUT);

  if ( IS_DATA ) {
    // check user iflag_duplicate to decide what to do with duplciates

    int  iflag   = INPUTS.iflag_duplicate; 
    if ( NDUPL_SET >= MXSTORE  && iflag>0 ) {
      sprintf(c1err,"NDUPL=%d exceeds bound, MXSTORE_DUPLICATE=%d",
	      NDUPL_TOT, MXSTORE );
      sprintf(c2err,"Check duplicates");
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }

 
    fprintf(FP_STDOUT, "\n  iflag_duplicate = %d --> ", iflag);
    if ( iflag == IFLAG_DUPLICATE_IGNORE ) {
      fprintf(FP_STDOUT, " do nothing.\n");
    }
    else if ( iflag == IFLAG_DUPLICATE_ABORT ) {
      sprintf(c1err,"Duplicates not allowed.");
      sprintf(c2err,"Check input FITRES file.");
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }
    else if ( iflag == IFLAG_DUPLICATE_AVG ) {
      fprintf(FP_STDOUT, " merge duplicates.\n");
      for(idup=0; idup < NDUPL_SET ; idup++ ) 
	{ merge_duplicates(NDUPL_LIST[idup], UNSORT_DUPL[idup] ); }
    }
    else {
      sprintf(c1err,"Invalid iflag_duplicate=%d", INPUTS.iflag_duplicate );
      sprintf(c2err,"grep IFLAG_DUPLICATE  SALT2mu.c");
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }
  } // end EVENT_TYPE_DATA


 DONE:
  print_debug_malloc(-1*debug_malloc,fnam);
  free(unsortList); free(IS_DUPL);
  
  free(NDUPL_LIST);
  for(idup=0; idup < MXSTORE; idup++ )  { free(UNSORT_DUPL[idup]); }
  free(UNSORT_DUPL);

  if ( IS_BIASCOR ) {  debugexit(fnam);  }

  return;

} // end of check_duplicates_util




// =============================================
void merge_duplicates(int NDUPL, int *isnList) {

  // First entry in duplicate list has its SALT2 parameters
  // replaced with weighted average among duplicates.
  // COV -> [ sum 1/cov_orig ]^-1
  // 
  // 2nd, 3rd ... duplicates are flagged to SKIP in the fit.
  //
  // SNRMAX, PKMJD,PKMJDERR are NOT Modifed.
  //
  // Beware that output FITRES file does not have the
  // SALT2 parameters changed.
  //
  // Oct 12 2020:
  //   found numerical problem where two COV terms have opposite
  //   signs with nearly equal abs value ... summing gives ~zero,
  //   and then taking inverse results in insanely HUGE cov.
  //   If SIGN_CHANGE = True, take average COV to avoid artifact.
  //
  // Apr 24 2024: Put abort if BayeSN

  int i, isn, ipar, ipar2, ISN_SAVE ;
  double fitpar[NLCPAR], fiterr[NLCPAR];
  double COVFIT_INV[NLCPAR][NLCPAR], COVINT[NLCPAR][NLCPAR];
  double COVFIT_SUM[NLCPAR][NLCPAR] ;
  double wgt, sqerr, wgtsum[NLCPAR], covfit, covfit0, covtot, fitpar_tmp  ;
  bool   SIGN_CHANGE[NLCPAR][NLCPAR], sign_change ;
  char stringList_fitparOrig[NLCPAR][100], *name ;
  char string_tmp[MXPATHLEN];
  char fnam[] = "merge_duplicates" ;

  // ----------- BEGIN ----------------

  if (INPUTS.ISMODEL_LCFIT_BAYESN){
    sprintf(c1err,"MERGE_DUPLICATES not allowed for BayeSN");
    sprintf(c2err,"Check iflag_duplicate=%d in input file", INPUTS.iflag_duplicate );
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }

  ISN_SAVE = isnList[0] ;
  name = INFO_DATA.TABLEVAR.name[ISN_SAVE] ;

  fprintf(FP_STDOUT, 
	  "# ------ merge %d duplicates for %s ---------- \n", NDUPL, name);
  fflush(FP_STDOUT);

  for(ipar=0; ipar < NLCPAR; ipar++ ) {
    fitpar[ipar] = fiterr[ipar] = wgtsum[ipar] = 0.0 ;
    for(ipar2=0; ipar2 < NLCPAR; ipar2++ ) {
      COVFIT_INV[ipar][ipar2] = COVFIT_SUM[ipar][ipar2] = 0.0 ;  
      SIGN_CHANGE[ipar][ipar2] = false ;
    }

    stringList_fitparOrig[ipar][0] = 0 ;
  }

  int  isn0 = isnList[0] ;

  for(i=0; i < NDUPL; i++ ) {
    isn  = isnList[i] ;
    // keep first duplicate; remove the rest
    if ( i > 0 ) { setbit_CUTMASK(isn, CUTBIT_DUPL, &INFO_DATA.TABLEVAR); }

    for(ipar=0; ipar < NLCPAR; ipar++ ) {     // mB,x1,c
      sqerr  = INFO_DATA.TABLEVAR.covmat_tot[isn][ipar][ipar] ;
      wgt    = 1.0/sqerr ;
      fitpar_tmp = INFO_DATA.TABLEVAR.fitpar[ipar][isn];
      wgtsum[ipar] += wgt ;
      fitpar[ipar] += wgt * fitpar_tmp ;

      sprintf(string_tmp, "%s", stringList_fitparOrig[ipar]);
      sprintf(stringList_fitparOrig[ipar],"%s %6.3f",
	      string_tmp, fitpar_tmp );

      for(ipar2=0; ipar2 < NLCPAR; ipar2++ ) {
	covfit  = INFO_DATA.TABLEVAR.covmat_fit[isn][ipar][ipar2];
	covfit0 = INFO_DATA.TABLEVAR.covmat_fit[isn0][ipar][ipar2];
	sign_change = ( covfit*covfit0 < 0.0 ) ;
	if ( sign_change ) { SIGN_CHANGE[ipar][ipar2] = true; }
	COVFIT_INV[ipar][ipar2] += 1.0/covfit ;
	COVFIT_SUM[ipar][ipar2] += covfit ; // backup in case of sign change
      }
    } // loop over mB,x1,c
  }

  get_COVINT_model(-1, 0.0, COVINT);

  for(ipar=0; ipar < NLCPAR; ipar++ ) { 
    fitpar[ipar] /= wgtsum[ipar] ;
    fiterr[ipar]  = sqrt(1.0/wgtsum[ipar]);
    INFO_DATA.TABLEVAR.fitpar[ipar][ISN_SAVE] = fitpar[ipar] ;
    for(ipar2=0; ipar2 < NLCPAR; ipar2++ ) { 
      if ( SIGN_CHANGE[ipar][ipar2] ) 
	{ covfit = COVFIT_SUM[ipar][ipar2] / (double)NDUPL ; }
      else
	{ covfit = 1.0 / COVFIT_INV[ipar][ipar2] ; }
      covtot = covfit + COVINT[ipar][ipar2] ; 
      INFO_DATA.TABLEVAR.covmat_fit[ISN_SAVE][ipar][ipar2] = covfit ;
      INFO_DATA.TABLEVAR.covmat_tot[ISN_SAVE][ipar][ipar2] = covtot ;
    }
  }


  // print old & new SALT2 params
  for(ipar=0; ipar<NLCPAR; ipar++ ) {
    fprintf(FP_STDOUT, "  %s-%2.2s(%s) -> %6.3f \n",  
	   name, BIASCOR_NAME_LCFIT[ipar], 
	   stringList_fitparOrig[ipar], fitpar[ipar] );
  }

  // print new COV
  fprintf(FP_STDOUT, "  %s-COV(no sigInt | +sigInt): \n", name );
  for(ipar=0; ipar<NLCPAR; ipar++ ) {
    printf("\t");
    for(ipar2=0; ipar2<NLCPAR; ipar2++ )  { 
      covfit = INFO_DATA.TABLEVAR.covmat_fit[ISN_SAVE][ipar][ipar2] ;
      fprintf(FP_STDOUT, "%10.3le ", covfit);
    }
    fprintf(FP_STDOUT, "  |  ");
    for(ipar2=0; ipar2<NLCPAR; ipar2++ ) {
      covtot = INFO_DATA.TABLEVAR.covmat_tot[ISN_SAVE][ipar][ipar2] ;
      fprintf(FP_STDOUT, "%10.3le ", covtot );
    }

    fprintf(FP_STDOUT, "\n");
  }

  fflush(FP_STDOUT);

  return ;

} // end merge_duplicates



// ******************************************
int prepNextFit(void) {

  // Called after fit,  decide if there is another fit iteration, 
  // and if so determine sigint to use. 
  // Function returns 
  //   0 --> no more fits
  //   1 --> do another chi2 fit 
  //   2 --> another fit with chi2 + 2log(sigma) 
  //
  // July 5 2018: stop if input sigint_fix is set; see STOP_COVFIX
  // Sep 7 2019: STOP if INPUTS.fixpar_all is set.
  // Sep 3 2021: REPEAT fit msg incldues alpha,beta,redchi2.
  // Feb 22 2022: fix bug to recalc_dataCov if sigint=0
  // Dec 07 2022: require NCALL_SALT2mu_DRIVER_EXEC=1 to force STOP_TOL=0
  // Aug 28 2024: implement restore_bug to undo Feb 22 2022 fix.
  //
  double redchi2, covParam ;
  double step1 = INPUTS.covint_param_step1 ;
  double COVINT_PARAM_MIN = 0.0 ;
  int STOP_TOL, STOP_MXFIT, STOP_COV0, STOP_COVFIX, retCode, USE_CCPRIOR ;
  int NFIT_ITER = FITRESULT.NFIT_ITER ;
  char msg[100];
  char fnam[] = "prepNextFit" ;

  // ----------------- BEGIN -------------

  retCode = FITFLAG_DONE ;
  FITINP.COVINT_PARAM_LAST = FITINP.COVINT_PARAM_FIX ;
  USE_CCPRIOR = INFO_CCPRIOR.USE; 

  // check reasons to stop all fitting

  if ( INPUTS.fitflag_sigmb == 0 && !USE_CCPRIOR  )  { 
    fprintf(FP_STDOUT,"\n WARNING: fitflag_sigmb =0 --> no fit iterations varying sigint\n\n");
    return(FITFLAG_DONE); 
  }   // fix sigint --> no more fits

  // ----------------------------------

  redchi2 = FITRESULT.CHI2RED_IA ; 

  // check reasons to stop fitting
  STOP_TOL    = ( fabs(redchi2-1.0) < INPUTS.redchi2_tol ) ;
  STOP_MXFIT  = ( NFIT_ITER == MAXFITITER-1 || INPUTS.fixpar_all ) ;
  STOP_COV0   = ( NFIT_ITER > 0 && 
		  FITINP.COVINT_PARAM_FIX <= COVINT_PARAM_MIN ) ;
  
  STOP_COVFIX = ( strlen(INPUTS.sigint_fix) > 0);

  // for CC prior, require at least 2 iterations
  if ( USE_CCPRIOR > 0 && NFIT_ITER == 0 && NCALL_SALT2mu_DRIVER_EXEC==1 ) 
    { STOP_TOL = 0 ; }

  /*
  printf(" xxxx ------------------------------------- \n");
  printf(" xxxx NFIT_ITER=%d: DOFIT_FLAG = %d   chi2red=%.3f   tol=%.3f "
	 "SIGINT=%.3f \n", 
	 NFIT_ITER, DOFIT_FLAG, 
	 redchi2, INPUTS.redchi2_tol, FITINP.COVINT_PARAM_FIX );
	 fflush(stdout); 
  printf(" xxxx STOP(TOL,MXFIT,SIGMB0) = %d %d %d \n",
	 STOP_TOL, STOP_MXFIT, STOP_COV0 );
  fflush(stdout);
  */

  
  if ( STOP_TOL || STOP_MXFIT || STOP_COV0 || STOP_COVFIX ) {

    retCode = FITFLAG_DONE ; 
    fprintf(FP_STDOUT, "\t Final %s value = %0.3f  for chi2(Ia)/dof=%.4f\n",
	   FITRESULT.PARNAME[IPAR_COVINT_PARAM],
	   FITINP.COVINT_PARAM_FIX, redchi2 );
  } 

  else if ( INPUTS.fitflag_sigmb == 0 && USE_CCPRIOR > 0 ) {
    retCode = FITFLAG_DONE ; 
  } 
  else {
    // Try another covParam 
    // On 2nd iteration, use linear approx and dchi2red/dsigint 
    // to estimate next covParam

    bool do_recalc_dataCov = true;    
    covParam = FITINP.COVINT_PARAM_FIX ;
    FITINP.COVINT_PARAM_FIX = next_covFitPar(redchi2,covParam,step1); 
    if ( FITINP.COVINT_PARAM_FIX < COVINT_PARAM_MIN )  {
      FITINP.COVINT_PARAM_FIX = COVINT_PARAM_MIN ;
      if ( INPUTS.restore_bug_sigint0 > 0 ) {
	fprintf(FP_STDOUT,"\t %s WARNING: restore bug -> skip recalc_dataCov()\n", fnam);
	do_recalc_dataCov = false;
      }      
    }
    
    if ( do_recalc_dataCov ) { recalc_dataCov(); }

    retCode = FITFLAG_CHI2 ;

    /* 
    sprintf(msg,"last redchi2=%.3f --> next %s=%.3f (NCALL_FCN=%d)", 
	    redchi2, FITRESULT.PARNAME[IPAR_COVINT_PARAM],
	    FITINP.COVINT_PARAM_FIX,  FITRESULT.NCALL_FCN );
     */
    sprintf(msg,"last a/b/sigint/redchi2=%.3f/%.2f/%.3f/%.3f --> "
	    "next %s=%.3f", 
	    FITRESULT.ALPHA, FITRESULT.BETA, 
	    FITINP.COVINT_PARAM_LAST, redchi2, 
	    FITRESULT.PARNAME[IPAR_COVINT_PARAM],
	    FITINP.COVINT_PARAM_FIX );
    printmsg_repeatFit(msg);
  }
  
  return(retCode) ;

} // end of prepNextFit

// ******************************************
bool crazy_M0_errors(void) {
  // Created July 2022
  // Return TRUE if fitted distance errors are absurdly small or large,
  // so that main program repeats the BBC fit process.  
  // The super-tiny errors is a rare pathology that is likely due 
  // to a kink in the chi2 function, and MINUIT's derivative 
  // calculation goes wild.
  //
  // Dec 12 2023: ERRMIN_FRAC_CRAZY -> 0.67 (was 0.5)
  // Feb 06 2025: account for muCOVscale

  bool ISM0, crazy_error_flag= false;
  double sigint_ref = 0.100; // M0 error should be at least sigint/sqrt(N)
  if ( INFO_BIASCOR.DUST_FLAG ) { sigint_ref /= 2.0; }  // Jun 17 2025  avoid false alarms for dust model

  double ERR, ERRMIN_COMPUTE, XN, z, AVG_muCOVscale[MXz], AVG_muERRscale ;
  int    n, iz, NEVT, n_crazy_M0_error = 0;

  double ERRMIN_CRAZY;
  double ERRMAX_CRAZY      = 1.5;   // changed to 1.5 by M.Vincenzi on 2/10/2023
  double ERRMIN_FRAC_CRAZY = 0.67;  // crazy err of ERR/ERRMIN < this value
  int    N_CRAZYERR_SETFLAG = 3;
  char   string_flag[60];
  char  STRING_NO_CRAZY_ERRORS[]  = "NO_CRAZY_ERRORS";
  char  STRING_HAS_CRAZY_ERRORS[] = "HAS_CRAZY_ERRORS";
  char  STRING_COV_PROBLEM[]      = "HAS_COV_PROBLEM";
  
  int  LDMP = 0 ;
  char fnam[] = "crazy_M0_errors";

  // ----------- BEGIN -------------

  if ( SUBPROCESS.USE ) { return crazy_error_flag; }

  if ( INPUTS.fixpar_all > 0 ) { return crazy_error_flag; }

  sprintf(BANNER,"%s: Check for Crazy Fitted M0 Errors", fnam );
  fprint_banner(FP_STDOUT,BANNER);   


  // debug dump
  int iz_dump=-4, nevt_dump=10;
  if ( iz_dump >= 0 ) { dump_muCOVcorr_izbin(iz_dump, nevt_dump, fnam ) ; }


  // Compute mean muCOVscale per izbin; used to scale <sigint>
  compute_AVG_muCOVscale(AVG_muCOVscale);

  sprintf(string_flag,"%s ", STRING_NO_CRAZY_ERRORS);

  for ( n=0; n < FITINP.NFITPAR_ALL ; n++ ) {

    ISM0    = n >= MXCOSPAR ; // it's z-binned M0
    if ( !ISM0 ) { continue ; }

    // now we have Mudif in a redshift bin
    iz    = INPUTS.izpar[n] ;
    z     = INPUTS.BININFO_z.avg[iz];
    NEVT  = FITINP.NEVT_zFIT[iz] ;  // NEVT in this z-bin
    ERR   = FITRESULT.PARERR[NJOB_SPLITRAN][n] ;

    if ( NEVT < 3 ) { continue; }  

    XN             = (double)NEVT;
    AVG_muERRscale = sqrt(AVG_muCOVscale[iz]);
    ERRMIN_COMPUTE = AVG_muERRscale * sigint_ref / sqrt(XN); 
    ERRMIN_CRAZY   = ERRMIN_COMPUTE * ERRMIN_FRAC_CRAZY ;
    
    if( LDMP ) {
      printf(" xxx iz=%2d z=%.3f N=%4d:  <muCOVscale>=%.3f  ERRMIN_[COMPUTE,CRAZY] = %.3f, %.3f  M0ERR=%.3f\n",
	     iz, z, NEVT,  AVG_muCOVscale[iz], ERRMIN_COMPUTE, ERRMIN_CRAZY, ERR);
      fflush(stdout);
    }

    if ( ERR < ERRMIN_CRAZY ) { 

      printf(" CrazyERR WARN: iz=%d z=%.3f "
	     "M0ERR=%.5f ERRMIN_COMPUTE = %.3f * %.2f/sqrt(%d) = %.5f \n", 
	     iz, z, ERR, AVG_muERRscale, sigint_ref, NEVT, ERRMIN_COMPUTE ); 
      fflush(stdout);
      n_crazy_M0_error++ ; 

      sprintf(string_flag,"%s ", STRING_HAS_CRAZY_ERRORS);
    }

    if ( ERR > ERRMAX_CRAZY ) {
      printf(" CrazyERR WARNING: iz=%d  z=%.3f "
	     "M0ERR=%.5f ERRMAX_CRAZY=%.1f  NEVT=%d\n", 
	     iz, z, ERR, ERRMAX_CRAZY, NEVT); 
      fflush(stdout);
      n_crazy_M0_error++ ;
      sprintf(string_flag,"%s ", STRING_HAS_CRAZY_ERRORS);
    }
  }
  
  crazy_error_flag = ( n_crazy_M0_error >= N_CRAZYERR_SETFLAG ) ;

  if ( FITRESULT.MNSTAT == 2 ) {    // May 27 2024
    strcat(string_flag, STRING_COV_PROBLEM);
    crazy_error_flag = true;
  }
  
  // load global for each DRIVER_EXEC iteration
  NWARN_CRAZYERR[NCALL_SALT2mu_DRIVER_EXEC] = n_crazy_M0_error; 

  printf("\t Found %d crazy M0 fit-errors and MNSTAT=%d    %s\n\n", 
	 n_crazy_M0_error, FITRESULT.MNSTAT, string_flag );

  fflush(stdout);

  return crazy_error_flag ;
 
} // end crazy_M0_errors


// =========================================================
void  compute_AVG_muCOVscale(double *AVG_muCOVscale) {

  int  NSN_DATA  = INFO_DATA.TABLEVAR.NSN_ALL ;
  int  NBINz     = INPUTS.BININFO_z.nbin ;
  //  bool DO_COVADD = (INPUTS.opt_biasCor & MASK_BIASCOR_MUCOVADD  ) > 0;
  int  iz, isn;
  double SUM_z[MXz], SUM_muCOVscale[MXz], COVscale ;
  int LDMP = 0 ;
  char fnam[] = "compute_AVG_muCOVscale" ;  (void)fnam;

  // ----------- BEGIN ------------

  for(iz=0; iz < NBINz; iz++ ) 
    { SUM_z[iz] = SUM_muCOVscale[iz] = 0 ;   AVG_muCOVscale[iz]=1.0; }

  if ( INPUTS.opt_biasCor == 0 ) { return; }

  for ( isn=0; isn < NSN_DATA; isn++ ) {
    if ( INFO_DATA.TABLEVAR.CUTMASK[isn] > 0 ) { continue; }
    iz       = INFO_DATA.TABLEVAR.IZBIN[isn];
    COVscale = INFO_DATA.muCOVscale[isn]; // applied COVscale

    if ( COVscale <= 0.01 ) { continue ; }
    SUM_z[iz]          +=  1.0 ;
    SUM_muCOVscale[iz] +=  COVscale;
  }
  for(iz=0; iz < NBINz; iz++ ) { 
    if ( SUM_z[iz] > 0.0 ) { 
      AVG_muCOVscale[iz] = SUM_muCOVscale[iz]/SUM_z[iz] ;
      if ( LDMP ) {
	printf(" xxx %s: iz=%d AVG = %f/%f = %f \n",
	       fnam, iz, SUM_muCOVscale[iz], SUM_z[iz], AVG_muCOVscale[iz]);
	fflush(stdout);
      }
    }
  }


  return ;

} // end compute_AVG__muCOVscale

// ******************************************
void printmsg_repeatFit(char *msg) {
  fprintf(FP_STDOUT, "\n");
  fprintf(FP_STDOUT, "# %s\n", dotDashLine);
  fprintf(FP_STDOUT, "    REPEAT fit: %s\n", msg);
  fprintf(FP_STDOUT, "# %s\n", dotDashLine);
  fprintf(FP_STDOUT, "\n");
  fflush(FP_STDOUT);
} 


#ifdef USE_THREAD
void fcn(int *npar, double grad[], double *fval, double xval[],
	 int *iflag, void *not_used) {

  int  NSN_DATA    = INFO_DATA.TABLEVAR.NSN_ALL ;
  int  nthread     = INPUTS.nthread ;
  int  NFITPAR_ALL = FITINP.NFITPAR_ALL ; // Ncospar + Nzbin
  int  ipar, t, rc, NERR, NSN_per_thread, isn_min, isn_max ;

  pthread_t thread[MXTHREAD];
  thread_chi2sums_def  thread_chi2sums[MXTHREAD];
  char fnam[] = "fcn";

  // ----------- BEGIN ----------------

  FITRESULT.NCALL_FCN++ ;

  // bail on inf or nan.
  for(ipar=1; ipar<=5; ipar++ ) {
    if ( isnan(xval[ipar]) ) { *fval = 1.0E14; return; }
    if ( isinf(xval[ipar]) ) { *fval = 1.0E14; return; }
  }

  if ( nthread == 1 ) 
    { NSN_per_thread = NSN_DATA; }
  else
    { NSN_per_thread = (int)( (float)NSN_DATA/(float)nthread )  + 1 ; } 

  // - - - - - - - - - - - - - - - - - - -
  for ( t = 0; t < nthread; t++ ) {

    isn_min = t    * NSN_per_thread;
    isn_max = (t+1)* NSN_per_thread;
    if ( isn_max > NSN_DATA ) { isn_max = NSN_DATA; }

    thread_chi2sums[t].nthread   = nthread;
    thread_chi2sums[t].id_thread = t ;
    thread_chi2sums[t].isn_min   = isn_min ;
    thread_chi2sums[t].isn_max   = isn_max ;
    

    // load fcn args to typedef struct
    thread_chi2sums[t].npar_fcn  = *npar ;
    thread_chi2sums[t].iflag_fcn = *iflag ;
    if ( DO_H0marg ) { thread_chi2sums[t].iflag_fcn = 3; } // Feb 25 2026

    for(ipar=0; ipar < NFITPAR_ALL ; ipar++ ) 
      { thread_chi2sums[t].xval_fcn[ipar] = xval[ipar];   }

    if ( nthread == 1 )
      {  MNCHI2FUN(&thread_chi2sums);  } 
#ifdef USE_THREAD
    else  { 
      rc = pthread_create(&thread[t], NULL, MNCHI2FUN, 
			  &thread_chi2sums[t] ) ; 
    }
#endif
  }  // end t loop over threads

  // - - - - - - - 
#ifdef USE_THREAD
  // for threads, wait for them all to finish
  if ( nthread > 1 ) {
    NERR = 0 ;
    for ( t = 0; t < nthread; t++ ) { 
      rc = pthread_join(thread[t], NULL); 
      if ( rc != 0 ) {
	NERR++; 
	printf(" ERROR: thread return errcode=%d for t=%d\n", rc,t); }
    }

    if ( NERR > 0 ) {
      sprintf(c1err,"%d thread return code errors", NERR);
      sprintf(c2err,"NCALL_FCN=%d", FITRESULT.NCALL_FCN );
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);  
    }  
  } // end ntrhread>1
#endif

  // ===============================================
  // ============= WRAP UP =========================
  // ===============================================

  // sum each thread
  int nsnfit = 0, nsnfit_truecc=0;
  double chi2sum_Ia=0.0, chi2sum_tot=0.0;
  double nsnfitIa=0.0, nsnfitcc=0.0, nsnspecIa=0.0 ;
  //  double alpha, beta, gamma, logmass  ;
  for ( t = 0; t < nthread; t++ ) { 
    nsnfit        += thread_chi2sums[t].nsnfit ;
    nsnfit_truecc += thread_chi2sums[t].nsnfit_truecc ;
    nsnfitIa      += thread_chi2sums[t].nsnfitIa ;
    nsnfitcc      += thread_chi2sums[t].nsnfitcc ;
    nsnspecIa     += thread_chi2sums[t].nsnspecIa ;
    chi2sum_Ia    += thread_chi2sums[t].chi2sum_Ia ;
    chi2sum_tot   += thread_chi2sums[t].chi2sum_tot ;
  }


  // load globals
  FITRESULT.NSNFIT        = nsnfit ;
  FITRESULT.NSNFIT_TRUECC = nsnfit_truecc ;
  FITRESULT.NSNFIT_SPLITRAN[NJOB_SPLITRAN] = nsnfit ;
    
  if ( *iflag == 3 )  {   // done with fit
    double xdof = nsnfitIa - (double)FITINP.NFITPAR_FLOAT ;
    FITRESULT.CHI2SUM_IA = chi2sum_Ia ;
    FITRESULT.CHI2RED_IA = chi2sum_Ia/(xdof + 0.00000001) ;
    FITRESULT.NSNFIT_IA  = nsnfitIa ; 
    FITRESULT.NSNFIT_CC  = nsnfitcc ; 
    FITRESULT.NSNSPEC_IA = nsnspecIa ; // Dec 01 2024
    
    // a,b,g stored for re-computing COV between fit iterations
    FITRESULT.ALPHA      = xval[IPAR_ALPHA0];
    FITRESULT.BETA       = xval[IPAR_BETA0];
    FITRESULT.GAMMA      = xval[IPAR_GAMMA0];
  }
  
  *fval = chi2sum_tot;

  return ;
    
} // end fcn for pthread

// =================================================================
void *MNCHI2FUN(void *thread) {

  // Created Aug 31 2020
  // Essentially this is fcn, but called from wrapper than has
  // pthread option to distribute chi2 loop over many cores.
  // The data loop starts at id_thread, and skips in steps of
  // nthread. For default nthread=1 (no thread), it is a normal 
  // loop over all events from 0 to NSN_DATA-1 
  //
  // Apr 8 2021: subtract muerr_vpec from muerr_raw
  // Sep 24 2021: abort on muerrsq < 0
  // Sep 27 2021: require muCOVadd>0 to implement; fixes rare muerrsq<0 problem.
  // May 05 2025: abort if PIa < 0 or > 1
  // Aug 05 2026 TZ Tang: pass event x1 (=s) to fcnFetch_AlphaBetaGamma for
  //              broken-alpha branch selection; force INTERPFLAG_abg=2 if USE_ALPHA1

  thread_chi2sums_def *thread_chi2sums = (thread_chi2sums_def *)thread;
  //  int  npar      = thread_chi2sums->npar_fcn ;
  int  iflag     = thread_chi2sums->iflag_fcn ;
  double *xval   = thread_chi2sums->xval_fcn ;
  int  nthread   = thread_chi2sums->nthread;
  int  id_thread = thread_chi2sums->id_thread ;
  int  isn_min   = thread_chi2sums->isn_min ;
  int  isn_max   = thread_chi2sums->isn_max ;
  char fnam[]    = "MNCHI2FUN" ;
  char *name ;

  // int  OPT_CCPRIOR = INPUTS.opt_ccprior ;
  // bool DO_COVSCALE = (INPUTS.opt_biasCor & MASK_BIASCOR_MUCOVSCALE) > 0;
  bool DO_COVADD   = (INPUTS.opt_biasCor & MASK_BIASCOR_MUCOVADD  ) > 0;
  bool APPLY_COVADD ;

  bool ISMODEL_LCFIT_SALT2  = INPUTS.ISMODEL_LCFIT_SALT2 ;
  bool ISMODEL_LCFIT_BAYESN = INPUTS.ISMODEL_LCFIT_BAYESN ;

  int NDIM_BIASCOR, INTERPFLAG_abg;
  double logmass, omega_l, omega_k, wde, wa;
  double alpha, beta, gamma, scalePROB_fitpar, *hostPar ;
  double cosPar[NCOSPAR], ProbRatio_Ia, ProbRatio_CC ;
  double chi2sum_tot, chi2sum_Ia, sqmures, mures, mu, muBias, muBiasErr ;
  double z, zmuerr, d, s, c,  mumodel_store, muCOVscale, muCOVadd ;
  double PTOTRAW_Ia=0.0, PTOTRAW_CC=0.0, muBias_zinterp=0.0 ;
  double muerr, muerrsq, muerrsq_last ;
  double PSUM,Prob_SUM,PTOT_Ia,PTOT_CC, dPdmu_Ia, dPdmu_CC, Prob_Ia, Prob_CC ;
  double sqsigCC=0.001, sigCC_chi2penalty=0.0;
  double covmat_tot[NLCPAR][NLCPAR], covmat_fit[NLCPAR][NLCPAR] ;
  double gammaDM, M0, dl, mumodel ;
  double muerr_raw, muerrsq_raw, muerr_vpec, muerrsq_vpec;
  double muerrsq_tmp, muerr_update, muerrsq_update ; 
  double chi2evt=0.0, chi2evt_Ia=0.0, scalePIa, scalePCC, nsnfitIa=0.0, nsnfitcc=0.0;
  int    n, nsnfit, nsnfit_truecc, nsnspecIa, ipar, ipar2 ;
  int    cutmask, idsample, SIM_TEMPLATE_INDEX, IS_SIM ; 
  int    ia, ib, ig, optmask_muerrsq, nevt_biascor, i3d=-9 ;
  int    dumpFlag_muerrsq=0, DUMPFLAG=0 ;
  int    USE_CCPRIOR=0, USE_CCPRIOR_H11=0 ;
  bool   set_fitwgt0 = false, IS_SPEC_CONFIRMED ;
  MUZMAP_DEF  *CCPRIOR_MUZMAP ;

  int  ILCPAR_MIN = INFO_BIASCOR.ILCPAR_MIN ;
  int  ILCPAR_MAX = INFO_BIASCOR.ILCPAR_MAX ;  

  BIASCORLIST_DEF     BIASCORLIST ;
  INTERPWGT_AlphaBetaGammaDM INTERPWGT ;
  FITPARBIAS_DEF FITPARBIAS_ALPHABETA[MXa][MXb][MXg]; // bias at each a,b

  // int REFAC_SPEED = (INPUTS.debug_flag == 1026 );
  // int LEGACY_SPEED = !REFAC_SPEED ;

  double  MUCOVSCALE_ALPHABETA[MXa][MXb][MXg]; // (I) muCOVscale at each a,b
  double  MUCOVADD_ALPHABETA[MXa][MXb][MXg]; // (I) muCOVadd at each a,b

  double   *fitParBias;

  bool LDMP          = ISMODEL_LCFIT_SALT2 ;
  
  // -------------- BEGIN ------------

  //Set input cosmology parameters
  //  alpha0       = xval[IPAR_ALPHA0] ;
  //  beta0        = xval[IPAR_BETA0] ;
  //  da_dz        = xval[3] ;
  //  db_dz        = xval[4] ;
  //  gamma0       = xval[IPAR_GAMMA0] ;
  //  dg_dz        = xval[6] ;
  //  logmass_cen  = xval[7] ; 
  //  logmass_tau  = xval[8] ;


  omega_l      = xval[IPAR_OL] ;
  omega_k      = xval[IPAR_Ok] ;
  wde          = xval[IPAR_w0] ;
  wa           = xval[IPAR_wa] ;
  scalePROB_fitpar  = xval[IPAR_scalePCC] ;
  hostPar      = &xval[IPAR_GAMMA0];
  //  da_dm        = xval[15];  // added Apr 2 2018
  //  db_dm        = xval[16];  // idem

  NDIM_BIASCOR = INFO_BIASCOR.NDIM;

  // load cosPar array to pass to functions below
  cosPar[0] = omega_l ;
  cosPar[1] = omega_k ;
  cosPar[2] = wde ;
  cosPar[3] = wa ;

  USE_CCPRIOR      = INFO_CCPRIOR.USE; 
  USE_CCPRIOR_H11  = INFO_CCPRIOR.USEH11; 
  CCPRIOR_MUZMAP   = &INFO_CCPRIOR.MUZMAP;
  
  if ( USE_CCPRIOR  ) {   
    // load CCPRIOR_MUZMAP
    fcn_ccprior_muzmap(xval, USE_CCPRIOR_H11, CCPRIOR_MUZMAP);   
    ProbRatio_Ia = ProbRatio_CC = 0.0 ;
  }

  // -------------------------------
  // For biasCor, get INTERP weights for alpha and beta grid.
  // Beware that this is not quite right for z-dependent alpha,beta,
  // but it's faster to compute ia,ib here outside the data loop.
  INTERPFLAG_abg = 0;
  if ( (INPUTS.opt_biasCor & MASK_BIASCOR_5D) ||
       (INPUTS.opt_biasCor & MASK_BIASCOR_1D5DCUT)  ) {
    INTERPFLAG_abg = 1; 
    // check for z-dependent alpha or beta
    if ( INPUTS.ipar[3] || INPUTS.ipar[4] ) { INTERPFLAG_abg = 2; } 
    // check for hostmass-dependent alpha or beta (April 2 2018)
    if ( INPUTS.ipar[15] || INPUTS.ipar[16] ) { INTERPFLAG_abg = 2; }
    // check for broken alpha, which makes alpha depend on x1
    if ( INPUTS.USE_ALPHA1 ) { INTERPFLAG_abg = 2; }  // Aug 2026: x1-dependent alpha
  }

  chi2sum_tot = chi2sum_Ia    = 0.0;
  nsnfit      = nsnfit_truecc = 0 ;
  nsnfitIa    = nsnfitcc      = 0.0 ;
  nsnspecIa   = 0 ;

  // - - - - - - - - - - - - - - - - -
  for ( n = isn_min; n < isn_max; n++ ) {

    cutmask  = INFO_DATA.TABLEVAR.CUTMASK[n] ; 
    if ( cutmask ) { continue; }

    // - - - - -

    INFO_DATA.mures[n]     = -999. ;
    INFO_DATA.mupull[n]    = -999. ;
    INFO_DATA.mu[n]        = -999. ;
    INFO_DATA.muerr[n]     = -999. ;    
    INFO_DATA.muerr_raw[n] = -999. ;  // no scale and no sigInt
    INFO_DATA.muerr_vpec[n] = -999. ;  // muerr from vpec only
    name     = INFO_DATA.TABLEVAR.name[n] ;
    idsample = (int)INFO_DATA.TABLEVAR.IDSAMPLE[n] ;
    z        = (double)INFO_DATA.TABLEVAR.zhd[n] ;     
    logmass  = (double)INFO_DATA.TABLEVAR.host_logmass[n];
    zmuerr   = (double)INFO_DATA.TABLEVAR.zmuerr[n] ; // for muerr calc

    d       = (double)INFO_DATA.TABLEVAR.fitpar[INDEX_d][n] ; // mB or mu
    s        = (double)INFO_DATA.TABLEVAR.fitpar[INDEX_s][n] ;
    c        = (double)INFO_DATA.TABLEVAR.fitpar[INDEX_c][n] ;

    mumodel_store   = (double)INFO_DATA.TABLEVAR.mumodel[n] ; 

    IS_SPEC_CONFIRMED = INFO_DATA.TABLEVAR.IS_SPEC_CONFIRMED[n];
    
    SIM_TEMPLATE_INDEX = (int)INFO_DATA.TABLEVAR.SIM_TEMPLATE_INDEX[n];
    IS_SIM          = (INFO_DATA.TABLEVAR.IS_SIM == true);
    
    if ( USE_CCPRIOR ) { 
      PTOTRAW_Ia  = (double)INFO_DATA.TABLEVAR.pIa[n] ; 
      if ( PTOTRAW_Ia < -1.0E-09 || PTOTRAW_Ia > 1.0000001 ) {
	int idsurvey   = INFO_DATA.TABLEVAR.IDSURVEY[n]; 
	char *survey   = SURVEY_INFO.SURVEYDEF_LIST[idsurvey] ;
	sprintf(c1err,"Invalid PIa = %f for CID=%s (%s)", PTOTRAW_Ia, name, survey);
	sprintf(c2err,"Consider option:  SALT2mu.exe | grep  idsurvey_list_probcc0 ");
	errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);  
      }
    }

    muerrsq_last   = INFO_DATA.muerrsq_last[n] ;

    for(ipar=0; ipar < NLCPAR; ipar++ ) {
      for(ipar2=0; ipar2 < NLCPAR; ipar2++ ) 
	{ covmat_tot[ipar][ipar2] = 
	    (double)INFO_DATA.TABLEVAR.covmat_tot[n][ipar][ipar2] ; 
	}
    }


    if ( NDIM_BIASCOR > 0 ) {
      muBias_zinterp = INFO_DATA.muBias_zinterp[n] ; 
      set_fitwgt0    = INFO_DATA.set_fitwgt0[n];
            
      for(ia=0; ia<MXa; ia++ ) {
	for(ib=0; ib<MXb; ib++ ) {
	  for(ig=0; ig<MXg; ig++ ) {
	    
	    MUCOVSCALE_ALPHABETA[ia][ib][ig] = INFO_DATA.MUCOVSCALE_ALPHABETA[n][ia][ib][ig] ; 
	  
	    if ( DO_COVADD ) 
	      { MUCOVADD_ALPHABETA[ia][ib][ig] = INFO_DATA.MUCOVADD_ALPHABETA[n][ia][ib][ig] ; 	}
	    
	    if (set_fitwgt0) { 
	      MUCOVSCALE_ALPHABETA[ia][ib][ig] = 1.0; 
	      MUCOVADD_ALPHABETA[ia][ib][ig]   = 1.0; 
	    }
	  
	    FITPARBIAS_ALPHABETA[ia][ib][ig].NEVT_BIASCOR =
	      INFO_DATA.FITPARBIAS_ALPHABETA[n][ia][ib][ig].NEVT_BIASCOR ; 
	    for(ipar = ILCPAR_MIN; ipar <= ILCPAR_MAX; ipar++ ) {
	      FITPARBIAS_ALPHABETA[ia][ib][ig].VAL[ipar] = 
		INFO_DATA.FITPARBIAS_ALPHABETA[n][ia][ib][ig].VAL[ipar] ; 
	      FITPARBIAS_ALPHABETA[ia][ib][ig].ERR[ipar] = 
		INFO_DATA.FITPARBIAS_ALPHABETA[n][ia][ib][ig].ERR[ipar] ; 
	    } // end ipar
	  }  // end ig
	}    // end ib 
      }     // end ia
    

      fitParBias = INFO_DATA.fitParBias[n] ; 
    } // end NDIM_BIASCOR if block
    else {
      double dummy;
      fitParBias = &dummy; // does nothing but avoid -Wall warnings
    }

    // set fitparBias outside NDIM_BIASCOR>0 block to avoid -Wall warnings

    // - - - - - - - - - - - - - - - - - 

    if ( z < 1.0E-8 ) { continue ; } // Jun 3 2013 (obsolete?)

    // fetch alpha,beta,gamma (include z-dependence)
    // s = x1 (stretch) selects the broken-alpha branch (Aug 5 2026, TZ Tang)
    fcnFetch_AlphaBetaGamma(xval, z, logmass, s, &alpha, &beta, &gamma);

    gammaDM = get_gammadm_host(z, logmass, hostPar );

    DUMPFLAG = 0 ; // ( strcmp(name,"93018")==0 ) ; 
    if ( INTERPFLAG_abg ) {
      get_INTERPWGT_abg(alpha, beta, gammaDM, DUMPFLAG, &INTERPWGT, name);
    }

    DUMPFLAG = 0 ;

    // get mag offset for this z-bin
    M0    = fcn_M0(n, &xval[MXCOSPAR] );

    // compute distance modulus from cosmology params
    if ( INPUTS.FLOAT_COSPAR ) {
      // not tested, so beware !!!
      dl       = cosmodl_forFit(z, z, cosPar) ; // not used, so no need to fix zhel
      mumodel  = 5.0*log10(dl) + 25.0 ;
    }
    else {
      // intended use for BBC
      mumodel = mumodel_store ; 
    }


    optmask_muerrsq = 0;
    if ( set_fitwgt0 ) { optmask_muerrsq += DOFLAG_SELECT_FITWGT0; }

    // compute error-squared on distance mod
    muerrsq  = fcn_muerrsq(name, alpha, beta, gamma, covmat_tot,
			   z, zmuerr, optmask_muerrsq );


    // --------------------------------
    // Compute bias from biasCor sample
    BIASCORLIST.z            = z;
    BIASCORLIST.host_logmass = logmass;
    BIASCORLIST.alpha        = alpha ;
    BIASCORLIST.beta         = beta ;
    BIASCORLIST.gammadm      = gammaDM ;
    BIASCORLIST.idsample     = idsample;
    BIASCORLIST.FITPAR[INDEX_d] =  d ;
    BIASCORLIST.FITPAR[INDEX_s]  = s ;
    BIASCORLIST.FITPAR[INDEX_c]  = c ;

    if (ISMODEL_LCFIT_SALT2){             
      BIASCORLIST.alpha           = alpha ;
      BIASCORLIST.beta            = beta ;
    }
    else if (INPUTS.ISMODEL_LCFIT_BAYESN) {       // Put something ??
      // B.P - generalise BIASCORLIST.FITPAR[INDEX_*]. Maybe DONE 
    }

    muBias = muBiasErr = 0.0 ;  
    muCOVscale =1.0 ;
    muCOVadd = 0.0;

    if ( NDIM_BIASCOR >= 5 ) {
      get_muBias(name, &BIASCORLIST,      // (I) misc inputs
		 FITPARBIAS_ALPHABETA,    // (I) bias at each a,b,g
		 MUCOVSCALE_ALPHABETA,    // (I) muCOVscale at each a,b
		 MUCOVADD_ALPHABETA,    // (I) muCOVscale at each a,b
		 &INTERPWGT,              // (I) wgt at each a,b,g grid point
		 fnam,            // (I)
		 fitParBias,     // (O) interp bias on mB,s,c
		 &muBias,        // (O) interp bias on mu
		 &muBiasErr,     // (O) stat-error on above
		 &muCOVscale,   // (O) scale bias on muCOV  
		 &muCOVadd,     // (O) add bias on muCOV
		 &nevt_biascor  // (O) nevt used to compute biascor
		 );
    }
    else if ( NDIM_BIASCOR == 1 ) {
      muBias  = muBias_zinterp ; 
    }
       
    if ( n == -95 ) { 
      fprintf(FP_STDOUT," xxx %s-%3.3d %s  a,b,g=%.4f,%.4f,%.4f  "
	     "muBias=%7.4f  (fpb0=%.4f,%.4f) \n",
	     fnam, FITRESULT.NCALL_FCN, name, alpha,beta,gamma, 
	     muBias,
	     FITPARBIAS_ALPHABETA[0][0][0].VAL[ILCPAR_MAX],
	     FITPARBIAS_ALPHABETA[0][1][0].VAL[ILCPAR_MAX]
	     );
      fflush(FP_STDOUT);
    }

    // load muBias info into globals

    if ( NDIM_BIASCOR > 0 ) {
      INFO_DATA.muBias[n]     = muBias ;
      INFO_DATA.muBiasErr[n]  = muBiasErr ;
      INFO_DATA.muCOVscale_calc[n] = muCOVscale ; // original calculated value
      INFO_DATA.muCOVscale[n]      = muCOVscale ; // can change depending on muCOVadd
      INFO_DATA.nevt_biascor[n] = nevt_biascor;

      if ( DO_COVADD ) {
	INFO_DATA.muCOVadd[n] = muCOVadd ;
      }
    }

    // zero out muBiasErr after storing it, since adding this
    // would contradict the muCOVscale correction.
    muBiasErr = 0.0 ; 

    APPLY_COVADD = ( DO_COVADD && muCOVadd > 0.0  );
                 
    if ( INPUTS.debug_flag == 526 ) // May 26 debug hack
      { APPLY_COVADD = ( DO_COVADD && (muCOVadd+muerrsq)>0.001  ); }


    if ( APPLY_COVADD ) {
      // Aug 2 2021: Dillon's sigint in bins. note that global sigint = 0
      muerrsq += muCOVadd; 
      INFO_DATA.muCOVscale[n] = 1.0; // Effective muCOVscale = 1 since only muCOVadd is applied

      if ( muerrsq < 0.0 ) {
	double muerrsq_orig = muerrsq - muCOVadd;
	print_preAbort_banner(fnam);
	printf("   SNID=%s  IDSAMPLE=%d \n", name, idsample );
	printf("   z=%.5f, %s=%.3f  s=%.4f  c=%.4f  logmass=%.3f \n", 
	       z, BIASCOR_NAME_LCFIT[INDEX_d], d, s, c, logmass);
	printf("   alpha=%.4f  beta=%.4f  gDM=%.4f\n", 
	       alpha, beta, gammaDM);
	dump_muCOVcorr_event(n);
	
	sprintf(c1err,"Insane muerrsq = %.5f for snid=%s (muerrsq_orig=%.5f)", 
		muerrsq, name, muerrsq_orig );
	sprintf(c2err,"muCOV[scale,add] = %.5f,%.5f ", 
		muCOVscale, muCOVadd );
	errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);  
      }

    } else {
      // Scale as in original BBC
      muerr_vpec    = fcn_muerrz(1, z, zmuerr); 
      muerrsq_vpec  = muerr_vpec * muerr_vpec ;
      muerrsq       = (muerrsq-muerrsq_vpec) * muCOVscale + muerrsq_vpec ;
    }
    
    muerr     = sqrt(muerrsq);	
    // ------------------------

    if ( ISMODEL_LCFIT_SALT2 ) 
      { mu   = d  + alpha*s - beta*c - gammaDM ;  } // d = mB;
    else if ( ISMODEL_LCFIT_BAYESN ) 
      { mu   = d ; }  
    else {
      mu = -9.0; // should abort before getting here
    }

    mu      -= muBias ;      // bias correction 
    mures    = mu - M0 - mumodel ;
    sqmures  = mures*mures ;

    // store info
    INFO_DATA.mu[n]       = mu ;
    INFO_DATA.mures[n]    = mures ;
    INFO_DATA.mupull[n]   = mures/muerr ;
    INFO_DATA.mumodel[n]  = mumodel ;
    INFO_DATA.muerr[n]    = muerr ;
    INFO_DATA.M0[n]       = M0 ;

    chi2evt_Ia = 0.0 ;
    if ( !USE_CCPRIOR  ) {
      // original SALT2mu chi2 with only spec-confirmed SNIa 
      nsnfit++ ;      nsnfitIa  = (double)nsnfit ;
      chi2evt_Ia    = sqmures/muerrsq ;
      chi2sum_Ia   += chi2evt_Ia ;
      chi2evt       = chi2evt_Ia ;

      // check option to add log(sigma) term for 5D biasCor
      if ( INPUTS.fitflag_sigmb == 2 ) 
      	{ chi2evt  += log(muerrsq/muerrsq_last); } 

      if ( iflag == 3 ) { INFO_DATA.probcc_beams[n] = 0.0 ; } // Dec 2020
    } 

    if ( LDMP && n < -20 && FITRESULT.NCALL_FCN < 20 )  { 
      fprintf(FP_STDOUT," xxx %s: NCALL=%2d n=%3d CID=%s mures = %6.3f +_ %.3f  mumodel=%.3f "
	      "chi2evt=%.1f\n", 
	      fnam, FITRESULT.NCALL_FCN, n, name, mures , muerr, mumodel,  chi2evt_Ia ); 
      fflush(FP_STDOUT); 
    }
    
    if ( USE_CCPRIOR  ) {
      // BEAMS-like chi2 = -2ln [ PIa + PCC ]
      DUMPFLAG = 0; //  (strcmp(name,"1302942") == 0) 
      nsnfit++ ;

      if ( INPUTS.ipar[IPAR_scalePCC] <= 1 ) {
	scalePCC    = scalePROB_fitpar ; 
	PTOTRAW_CC  = 1.0 - PTOTRAW_Ia ;  // CC prob 
	PSUM        = PTOTRAW_Ia + scalePCC*PTOTRAW_CC ;
	PTOT_CC     = scalePCC * PTOTRAW_CC/PSUM ;
	PTOT_Ia     = PTOTRAW_Ia/PSUM ;
      }
      else {
	// u13=2 --> Use H11, Eq4  Bayes factor (Sep 30 2019)
	scalePIa = scalePROB_fitpar;
	PTOT_Ia  = (PTOTRAW_Ia * scalePIa)/(1.0 + (scalePIa-1.0)*PTOTRAW_Ia);
	PTOT_CC  = 1.0 - PTOT_Ia ;
      }

      if ( INPUTS.fitflag_sigmb == 2 ) 
	{ muerrsq_update = muerrsq ; }  // current muerr for 5D biasCor
      else
	{ muerrsq_update = muerrsq_last ; } //  fixed muerr for 1D biasCor
      muerr_update   = sqrt(muerrsq_update);

      chi2evt_Ia = sqmures/( muerrsq - muBiasErr*muBiasErr)  ;
      dPdmu_Ia   = ( exp(-0.5*chi2evt_Ia) ) * (PIFAC/muerr_update) ; 
      Prob_Ia    = PTOT_Ia * dPdmu_Ia ;

      if ( USE_CCPRIOR_H11 ) {
	dPdmu_CC = prob_CCprior_H11(n, mures, &xval[IPAR_H11], 
				    &sqsigCC, &sigCC_chi2penalty );
      }
      else { // CC prob from sim

	//	DUMPFLAG = ( strcmp(name,"1257419") == 0 ) ; // CCPRIOR IZBIN=3  

	// pre-computed during init with user-input alpha,beta
	if ( INPUTS.DO_CCPRIOR_UPDATE ) {
	  // re-compute prior with updated alpha, beta
	  i3d = INFO_DATA.PROB_CCPRIOR.I3D[n];
	  dPdmu_CC = prob_CCprior_sim(idsample, CCPRIOR_MUZMAP, 
				      i3d, z, mures, DUMPFLAG, fnam );
	}
	else {
	  // use pre-computed PROB(DMU) based on user-defined alpha, beta
	  dPdmu_CC = INFO_DATA.PROB_CCPRIOR.PROB[n];  
	}

	/* xxxxxxxxxxxxxxx 
	if ( strcmp(name,"1251536") == 0 ) {   
	  printf(" xxx %s: snid=%s  NCALL=%4d  i3d=%3d z=%.3f mures=%.3f  dPdmu_CC = %.4f \n",
		 fnam, name, FITRESULT.NCALL_FCN, i3d, z, mures, dPdmu_CC ); fflush(stdout);
	}
        xxxxxxxxxxxxxxx*/

      }

      Prob_CC   = PTOT_CC * dPdmu_CC ;

      Prob_SUM  = Prob_Ia + Prob_CC ; // BEAMS prob in Eq. 6 of BBC paper

      // xxxxxxxxxxxxxxxxxxx
      if ( DUMPFLAG ) {
	fprintf(FP_STDOUT, " xxx ---------------------------------- \n");
	fprintf(FP_STDOUT, " xxx fcn dump for CID = '%s'  (NCALL=%d) \n", 
		name, FITRESULT.NCALL_FCN );
	fprintf(FP_STDOUT, " xxx dPdmu_[Ia,CC] = %.4f, %.4f \n", dPdmu_Ia, dPdmu_CC);
	fprintf(FP_STDOUT, " xxx PTOT_Ia = %.4f \n", PTOT_Ia);
	fprintf(FP_STDOUT, " xxx PTOT_CC = scale*PTOTRAW/PSUM  = "
		"%.4f * %.4f/%.4f = %le\n",
		scalePCC, PTOTRAW_CC, PSUM, PTOT_CC );
	fprintf(FP_STDOUT, " xxx Prob(Ia,CC) = %.5f, %.5f \n", Prob_Ia, Prob_CC);
	if(IS_SIM) fprintf(FP_STDOUT, " xxx SIM_TEMPLATE_INDEX = %d \n", SIM_TEMPLATE_INDEX );
	fflush(FP_STDOUT);
	//	if ( FITRESULT.NCALL_FCN > 3000 )  { debugexit(fnam); }
      }
      // xxxxxxxxxxxxxxxxxxx

      
      // sum total prob that includes Ia + CC
      if ( Prob_SUM > 0.0 ) {
	ProbRatio_Ia = Prob_Ia / Prob_SUM ;
	ProbRatio_CC = Prob_CC / Prob_SUM ;
	nsnfitIa    +=  ProbRatio_Ia ; 
	nsnfitcc    +=  ProbRatio_CC ; 
	chi2sum_Ia  += (ProbRatio_Ia * chi2evt_Ia) ; 

	if ( IS_SPEC_CONFIRMED ) { nsnspecIa++ ; }

	if ( iflag == 3 ) { INFO_DATA.probcc_beams[n] = ProbRatio_CC;}

	Prob_SUM    *= (0.15/PIFAC)  ;  
	chi2evt      = -2.0*log(Prob_SUM);
	//  chi2evt += sigCC_chi2penalty ; // prevent sigCC<0 (7.17.2018)
      }
      else {
	chi2evt      = 1.0E8 ;
      }

    } // end USE_CCPRIOR if block

    chi2sum_tot      += chi2evt;
    INFO_DATA.chi2[n] = chi2evt; // store each chi2 to allow for outlier cut

    // check things on final pass
    if (  iflag==3 ) {	

      // Jan 26 2018: store raw muerr without intrinsic cov
      for(ipar=0; ipar < NLCPAR; ipar++ ) {
	for(ipar2=0; ipar2 < NLCPAR; ipar2++ ) {	  
	  covmat_fit[ipar][ipar2] =
	    (double)INFO_DATA.TABLEVAR.covmat_fit[n][ipar][ipar2];
	}
      }

      muerrsq_raw = fcn_muerrsq(name,alpha,beta,gamma,covmat_fit, z,zmuerr,
				optmask_muerrsq );

      // compute diagnostic muerr_raw(from LC fit, no vpec, no sigint)
      // and muerr_vpec (from vpec only). Neither include COVscale.
      muerr_vpec      = fcn_muerrz(1, z, zmuerr); 
      muerrsq_vpec    = muerr_vpec * muerr_vpec;
      muerr_raw       = sqrt(muerrsq_raw - muerrsq_vpec);
      INFO_DATA.muerr_raw[n]  = muerr_raw ;
      INFO_DATA.muerr_vpec[n] = muerr_vpec ;

      // check user dump with total error (Jun 19 2018)
      dumpFlag_muerrsq = ( strcmp(name,INPUTS.SNID_MUCOVDUMP) == 0 );
      if ( dumpFlag_muerrsq ) {
	int optmask_dump = optmask_muerrsq + 1 ;
	muerrsq_tmp = fcn_muerrsq(name,alpha,beta,gamma, covmat_fit, z,zmuerr,
				  optmask_dump );
	muerrsq_tmp = fcn_muerrsq(name,alpha,beta,gamma, covmat_tot, z,zmuerr,
				  optmask_dump );
	(void)muerrsq_tmp;
      }
      
      if ( IS_SIM && SIM_TEMPLATE_INDEX !=0 ) { nsnfit_truecc++ ; } 

      // store reference errors for 1/sigma term
      if ( DOFIT_FLAG == FITFLAG_CHI2 ) {
	INFO_DATA.muerr_last[n]   = muerr;
	INFO_DATA.muerrsq_last[n] = muerrsq;
	INFO_DATA.sigCC_last[n]   = sqrt(sqsigCC) ;
	INFO_DATA.sqsigCC_last[n] = sqsigCC ;
      }
    }  // end iflag==3 
    
    // ----------------------------------
	  
  } // end loop over SN

  // - - - - - - - - - - - - - - - - - - - - 
  // load sums in output typedef  
 
  thread_chi2sums->nsnfit        = nsnfit ;
  thread_chi2sums->nsnfit_truecc = nsnfit_truecc ;
  thread_chi2sums->nsnfitIa      = nsnfitIa ;
  thread_chi2sums->nsnfitcc      = nsnfitcc ;
  thread_chi2sums->nsnspecIa     = nsnspecIa ; // Dec 1 1024
  
  thread_chi2sums->chi2sum_tot   = chi2sum_tot ;
  thread_chi2sums->chi2sum_Ia    = chi2sum_Ia  ;

  // check CPU-load balance on first FCN call
  if ( FITRESULT.NCALL_FCN == 1 && nthread > 1 ) {
    printf("\t %s-%3.3d: id_thread = %d of %d  nsnfit=%d \n", 
	   fnam, FITRESULT.NCALL_FCN, id_thread, nthread, nsnfit );
    fflush(stdout);
  }

  return(void *) 0 ;

} // end MNCHI2FUN

#endif 


// ==============================================
void  fcnFetch_AlphaBetaGamma(double *xval, double z, double logmass, double x1,
			      double *alpha, double *beta, double *gamma) {

  // Apr 2 2018
  // Return alpha and beta for fcn fit function
  //
  // Aug 19 2018: set OPT_LOGMASS_SLOPE if either ipar<=1 (instead of ==1)
  //              Allows fixing dalpha/dmass & dbeta/dmass wihtout floating.
  //
  // Aug 4 2026: replace hard-wired xval-indices with IPAR_XXX
  //
  // Aug 05 2026 TZ Tang: add broken-alpha branch selection (alpha1 for x1 < x1_cen)
  // Aug 05 2026 TZ Tang: add optional sigmoid smoothing over width x1_tau (p27):
  //   alpha = alpha1_z + (alpha0_z - alpha1_z) * S((x1-x1_cen)/x1_tau),
  //   S = sigmoid; x1_tau -> 0 recovers the step; makes chi2 differentiable
  //   in x1_cen so the pivot can float (u26=1). Beware that muerr propagation
  //   ignores the dalpha/dx1 gradient term near the pivot.
  //

  double a0          = xval[IPAR_ALPHA0] ;      // alpha0
  double b0          = xval[IPAR_BETA0] ;       // beta0
  double da_dz       = xval[IPAR_DALPHA_DZ] ;   // dalpha/dz
  double db_dz       = xval[IPAR_DBETA_DZ] ;    // dbeta/dz
  double g0          = xval[IPAR_GAMMA0] ;      // gamma
  double dg_dz       = xval[IPAR_DGAMMA_DZ] ;
  double aHost       = xval[IPAR_DALPHA_DLOGM];   // dalpha/dlog(Mhost)
  double bHost       = xval[IPAR_DBETA_DLOGM];    // dbeta/dlog(Mhost)
  double logmass_cen = xval[IPAR_LOGMASS_CEN];    // log(Msplit) for gamma0
  double a1          = xval[IPAR_ALPHA1];         // for broken alpha
  double da1_dz      = xval[IPAR_DALPHA1_DZ];     // idem
  double dlogmass    = logmass - logmass_cen ;
  double a0_use= -9.0,  da_dz_use = -9.0 ;
  double alpha_local, beta_local, gamma_local ;
  int    OPT_LOGMASS_SLOPE=0, OPT_LOGMASS_SPLIT=0 ;

  if ( INPUTS.USE_ALPHA1 ) {
    // broken alpha: pick low-stretch branch for x1 < x1_cen, or
    // sigmoid-blend the two branches if x1_tau > 0 (Aug 5 2026, TZ Tang)
    double x1_tau = xval[IPAR_X1_TAU] ;
    double x1_cen = xval[IPAR_X1_CEN] ;
    bool   valid_x1_tau = (x1_tau > 1.0E-9 );
    if ( valid_x1_tau ) {
      double arg = ( x1 - x1_cen ) / x1_tau ;
      double S ;
      if      ( arg >  20.0 ) { S = 1.0 ; }  // avoid exp overflow far from pivot
      else if ( arg < -20.0 ) { S = 0.0 ; }
      else                    { S = 1.0 / ( 1.0 + exp(-arg) ) ; }
      a0_use    = a1     + ( a0    - a1     ) * S ;
      da_dz_use = da1_dz + ( da_dz - da1_dz ) * S ;
    }
    else if ( x1 < x1_cen  ) {
      // low-stretch region using broken alpha step
      a0_use    = a1 ;
      da_dz_use = da1_dz ;
    }
    else {
      // high-stretch region using step
      a0_use    = a0 ;
      da_dz_use = da_dz ;
    }
  }
  else {
    // default with single alpha
    a0_use    = a0 ;
    da_dz_use = da_dz ;
  }

  // - - - - - - - - - - - - 
  alpha_local = a0_use + z*da_dz_use ;
  beta_local  = b0     + z*db_dz ;
  gamma_local = g0     + z*dg_dz ;

  if ( INPUTS.ipar[IPAR_DALPHA_DLOGM]<=1 || INPUTS.ipar[IPAR_DBETA_DLOGM]<=1 ) 
    { OPT_LOGMASS_SLOPE = 1; }

  if ( INPUTS.ipar[IPAR_DALPHA_DLOGM]==2 || INPUTS.ipar[IPAR_DBETA_DLOGM]==2 ) 
    { OPT_LOGMASS_SPLIT = 1; }

  if ( OPT_LOGMASS_SLOPE ) {
    // alphaHost & betaHost are slopes w.r.t. logmass
    alpha_local += (aHost * dlogmass ) ; 
    beta_local  += (bHost * dlogmass ) ;
  }

  if ( OPT_LOGMASS_SPLIT ) {
    // aalphaHost and betaHost are split values around logmass_cen
    if ( dlogmass > 0.0 ) 
      { alpha_local += aHost/2;  beta_local += bHost/2.0; }
    else
      { alpha_local -= aHost/2;  beta_local -= bHost/2.0; }
  }

  *alpha = alpha_local ;
  *beta  = beta_local ;
  *gamma = gamma_local ;

  return ;

} // end fcnFetch_AlphaBetaGamma

// ================================
double fcn_M0(int n, double *M0LIST) {

  // return model M0 for this data index 'n'
  // and list of M0LIST in each z bin
  // Jun 27 2017: REFACTOR z bins
  // Jan 29 2019: if no iz1 bin, return(M0) instead of retrn(M0bin0)

  int LDMP=0;
  int iz, iz0, iz1, NBINz, NSN_BIASCOR ;
  double M0, zdata, zbin0, zbin1, zfrac, M0bin0, M0bin1, *ptr_zM0 ;  
  char fnam[] = "fcn_M0";

  // ----------- BEGIN ----------

  M0      = M0_DEFAULT ;

  iz0     = INFO_DATA.TABLEVAR.IZBIN[n];
  zdata   = INFO_DATA.TABLEVAR.zhd[n];
  ptr_zM0 = INFO_BIASCOR.zM0 ;
  NSN_BIASCOR = INFO_BIASCOR.TABLEVAR.NSN_ALL ;
  
  if ( INPUTS.uM0 == M0FITFLAG_CONSTANT ||
       INPUTS.uM0 == M0FITFLAG_ZBINS_FLAT ) {
    iz    = iz0;
    M0    = M0LIST[iz] ;
  }
  else if ( INPUTS.uM0 == M0FITFLAG_ZBINS_INTERP ) {
    // linear interp
    if ( NSN_BIASCOR <= 0 ) {
      sprintf(c1err,"Cannot implement option uM0=%d", INPUTS.uM0 );
      sprintf(c2err,"without simFile_bias");
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);  
    }
    
    NBINz   = INPUTS.BININFO_z.nbin ;
    zbin0   = ptr_zM0[iz0]; // wgt z-avg in this z bin

    // get neighbor-bin z value to use for interp
    if ( iz0 == 0 )           // 1st z-bin
      { iz1 = iz0 + 1 ; }

    else if ( iz0 == NBINz-1 ) // last z-bin
      { iz1 = iz0 - 1 ; }

    else if ( zdata > zbin0 ) 
      { iz1 = iz0 + 1 ; }

    else if ( zdata < zbin0 ) 
      { iz1 = iz0 - 1 ; }

    else {
      iz1 = -9 ;
      sprintf(c1err,"Could not determine iz1" );
      sprintf(c2err,"iz0=%d zbin0=%f  NBINz=%d", iz0, zbin0, NBINz);
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);  
    }

    // if interp z-bin does not float M0, then just return
    // constant M0 in this z-bin (Jun 2017)
    if ( FITINP.ISFLOAT_z[iz1] == 0  ) { return(M0); }

    zbin1  = ptr_zM0[iz1];
    M0bin0 = M0LIST[iz0];
    M0bin1 = M0LIST[iz1];

    zfrac = ( zdata - zbin0 ) / ( zbin1 - zbin0) ;
    M0    = M0bin0 + (M0bin1-M0bin0) * zfrac ;

    LDMP = (n == -95 ); 
    if ( LDMP ) {    
      fprintf(FP_STDOUT, " xxx -------------------------- \n");
      fprintf(FP_STDOUT, " xxx iz0=%d  iz1=%d \n", iz0, iz1);
      fprintf(FP_STDOUT, " xxx zdata=%.4f  zbin0=%.4f zbin1=%.4f  zfrac=%.3f\n",
	     zdata, zbin0, zbin1, zfrac );
      fprintf(FP_STDOUT, " xxx M0bin0=%.3f  M0bin1=%.3f   M0=%.3f\n",
	     M0bin0, M0bin1, M0);
      fflush(FP_STDOUT);
      //      debugexit(fnam);
    }

  }
  else {
    sprintf(c1err,"Invalid uM0=%d", INPUTS.uM0 );
    sprintf(c2err,"data index n=%d", n);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);  
  }

  return(M0);

} // end fcn_M0



// ==================================================
void set_INTERPWGT_abg(INTERPWGT_AlphaBetaGammaDM *INTERPWGT, double VAL) {

  // Created May 2024
  // Set all elements of INTERPWGT to input *VAL.

  int ia, ib, ig;
  // ------- BEGIN ---------

  for(ia=0; ia < MXa; ia++ ) {
    for(ib=0; ib < MXb; ib++ ) {
      for(ig=0; ig < MXg; ig++ ) {
	INTERPWGT->WGT[ia][ib][ig] = VAL;  
      }
    }
  }

  INTERPWGT->ia_min = INTERPWGT->ia_max = 0 ;
  INTERPWGT->ib_min = INTERPWGT->ib_max = 0 ;
  INTERPWGT->ig_min = INTERPWGT->ig_max = 0 ;
  
  return;

} // end set_INTERPWGT_abg

// ==================================================
void get_INTERPWGT_abg(double alpha, double beta, double gammadm, int DUMPFLAG,
		      INTERPWGT_AlphaBetaGammaDM *INTERPWGT, char *callFun ) {

  // Created April 26 2016 by R.Kessler
  //
  // Inputs:  alpha, beta, gammadm, DUMPFLAG
  //   (beware that gammadm is the mag offset, NOT gamma)
  //
  // Ouput struct *INTERPWGT with WGT at each alpha,beta corner
  //     used for interpolation in get_muBias.
  //   
  //  This function is called from fcn before the loop over
  //  data in order to reduce the CPU overhead for data event.
  //
  // Sep 4 2017: init INTERPWGT->WGT[ia][ib] = 0.0 
  // Dec 21 2017: widen min,max bound to allow extrapolation

  BININFO_DEF *BININFO_SIM_ALPHA, *BININFO_SIM_BETA, *BININFO_SIM_GAMMADM ;
  int    IA, IB, IG, ia, ib, ig, NBINa, NBINb, NBINg ;
  double a_binSize, b_binSize, g_binSize ;
  double a_bound_min, a_bound_max, b_bound_min, b_bound_max ;
  double g_bound_min, g_bound_max ;
  double a_interp, b_interp, g_interp ;

  char fnam[60];
  concat_callfun_plus_fnam(callFun, "get_INTERPWGT_abg", fnam);

  // ------------------ BEGIN ---------------

  if ( INPUTS.ISMODEL_LCFIT_BAYESN ) {
    // there is no alpha, beta grid for BayeSN, so just set all a,b,g wgts to 1.0.
    // Beware that later may need to include gammaDM grid
    set_INTERPWGT_abg(INTERPWGT, (double)1.0);
    return ;
  }

  
  BININFO_SIM_ALPHA   = &INFO_BIASCOR.BININFO_SIM_ALPHA ;
  BININFO_SIM_BETA    = &INFO_BIASCOR.BININFO_SIM_BETA ;
  BININFO_SIM_GAMMADM = &INFO_BIASCOR.BININFO_SIM_GAMMADM ;

  NBINa     = (*BININFO_SIM_ALPHA).nbin ;
  NBINb     = (*BININFO_SIM_BETA).nbin ;
  NBINg     = (*BININFO_SIM_GAMMADM).nbin ;
  a_binSize = (*BININFO_SIM_ALPHA).binSize ;
  b_binSize = (*BININFO_SIM_BETA).binSize ;
  g_binSize = (*BININFO_SIM_GAMMADM).binSize ;

  a_bound_min = (*BININFO_SIM_ALPHA).avg[0];
  a_bound_max = (*BININFO_SIM_ALPHA).avg[NBINa-1] ;
  b_bound_min = (*BININFO_SIM_BETA).avg[0];
  b_bound_max = (*BININFO_SIM_BETA).avg[NBINb-1] ;
  g_bound_min = (*BININFO_SIM_GAMMADM).avg[0];
  g_bound_max = (*BININFO_SIM_GAMMADM).avg[NBINg-1] ;

  IA = IBINFUN(alpha,   BININFO_SIM_ALPHA,   2, fnam );
  IB = IBINFUN(beta,    BININFO_SIM_BETA,    2, fnam );
  IG = IBINFUN(gammadm, BININFO_SIM_GAMMADM, 2, fnam );

  // get local "interp" values of alpha&beta which do not
  // extend past the storage grid to avoid crazy extrapolations.
  a_interp = alpha ;
  if ( a_interp < a_bound_min ) { a_interp = a_bound_min; }
  if ( a_interp > a_bound_max ) { a_interp = a_bound_max; }

  b_interp = beta ;  
  if ( b_interp < b_bound_min ) { b_interp = b_bound_min; }
  if ( b_interp > b_bound_max ) { b_interp = b_bound_max; }

  g_interp = gammadm ;  
  if ( g_interp < g_bound_min ) { g_interp = g_bound_min; }
  if ( g_interp > g_bound_max ) { g_interp = g_bound_max; }

  int FIRST = 1;
  double a_grid, b_grid, g_grid, Da, Db, Dg ;
  double DUMPLIST_Da[MXa][MXb][MXg], DUMPLIST_Db[MXa][MXb][MXg];
  double DUMPLIST_Dg[MXa][MXb][MXg];
  double SUMWGT = 0.0 ;
  //  double WGT[MXa][MXb][MXg];


  // init WGT map
  set_INTERPWGT_abg(INTERPWGT, (double)0.0);


  for(ia=IA-1; ia <= IA+1; ia++ ) {
    if ( ia < 0      ) { continue ; }
    if ( ia >= NBINa ) { continue ; }
    
    for(ib=IB-1; ib <= IB+1; ib++ ) {
      if ( ib < 0      ) { continue ; }
      if ( ib >= NBINb ) { continue ; }

      for(ig=IG-1; ig <= IG+1; ig++ ) {
	if ( ig < 0      ) { continue ; }
	if ( ig >= NBINg ) { continue ; }

	a_grid = (*BININFO_SIM_ALPHA).avg[ia] ;
	b_grid = (*BININFO_SIM_BETA).avg[ib] ;
	g_grid = (*BININFO_SIM_GAMMADM).avg[ig] ;

	Da     = fabs(a_interp  - a_grid) ;
	Db     = fabs(b_interp  - b_grid) ;
	Dg     = fabs(g_interp  - g_grid) ;

	if ( NBINa > 1 ) { Da /= a_binSize; } else { Da = 0.0 ; }
	if ( NBINb > 1 ) { Db /= b_binSize; } else { Db = 0.0 ; }
	if ( NBINg > 1 ) { Dg /= g_binSize; } else { Dg = 0.0 ; }

	if ( DUMPFLAG ) {
	  DUMPLIST_Da[ia][ib][ig] = Da;
	  DUMPLIST_Db[ia][ib][ig] = Db;
	  DUMPLIST_Dg[ia][ib][ig] = Dg;
	}

	if ( fabs(Da) > 0.99999 ) { continue ; }
	if ( fabs(Db) > 0.99999 ) { continue ; }
	if ( fabs(Dg) > 0.99999 ) { continue ; }
      
	INTERPWGT->WGT[ia][ib][ig] = (1.0 - Da) * (1.0 - Db) * (1.0 - Dg) ;
	SUMWGT     += INTERPWGT->WGT[ia][ib][ig] ;
	
	if ( FIRST ) { 
	  INTERPWGT->ia_min = ia ;
	  INTERPWGT->ib_min = ib ; 
	  INTERPWGT->ig_min = ig ;  
	}
	INTERPWGT->ia_max = ia ;
	INTERPWGT->ib_max = ib ;
	INTERPWGT->ig_max = ig ;
	
	FIRST = 0 ;

      } // end ig
    } // end ib
  } // end ia


  // ------------------------------
  if ( SUMWGT < 1.0E-9 ) {
    print_preAbort_banner(fnam);
    printf("   Alpha  =%.3f   Alpha_interp=%.3f  (bnd: %.3f to %.3f)\n",  
	   alpha, a_interp, a_bound_min, a_bound_max);
    printf("   Beta   =%.3f   Beta_interp=%.3f   (bnd: %.3f to %.3f)\n",
	   beta,    b_interp, b_bound_min, b_bound_max );
    printf("   Gammadm=%.3f   Gammadm_interp=%.3f (bnd: %.3f to %.3f)\n", 
	   gammadm, g_interp, g_bound_min, g_bound_max );

    for(ia=0; ia < MXa; ia++ ) {
      for(ib=0; ib < MXb; ib++ ) {
	for(ig=0; ig < MXg; ig++ ) {
	printf("\t WGT[ia,ib,ig=%d,%d,%d] = %f \n", 
	       ia,ib,ig, INTERPWGT->WGT[ia][ib][ig] );
	}
      }
    }

    sprintf(c1err,"Invalid SUMWGT=%f ", SUMWGT);
    sprintf(c2err,"IA=%d  IB=%d  IG=%d", IA, IB, IG);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);  
  }

  // divide WGT by SUMWGT so that \Sum WGT = 1
  int NEGWGT=0;
  for(ia=INTERPWGT->ia_min; ia<=INTERPWGT->ia_max; ia++ ) {
    for(ib=INTERPWGT->ib_min; ib<=INTERPWGT->ib_max; ib++ ) {
      for(ig=INTERPWGT->ig_min; ig<=INTERPWGT->ig_max; ig++ ) {
	INTERPWGT->WGT[ia][ib][ig] /= SUMWGT ;
	if ( INTERPWGT->WGT[ia][ib][ig] < 0.0 ) { NEGWGT = 1; }
      }
    }
  }

  int LDMP = DUMPFLAG ;
  if ( LDMP || NEGWGT ) {
    int ia_min = INTERPWGT->ia_min ;    int ia_max = INTERPWGT->ia_max ;
    int ib_min = INTERPWGT->ib_min ;    int ib_max = INTERPWGT->ib_max ;
    int ig_min = INTERPWGT->ig_min ;    int ig_max = INTERPWGT->ig_max ;
    printf("xxx ------------------ [%s] ------------------------------ \n", 
	   callFun);
    printf("xxx alpha/alpha_interp = %f/%f \n", alpha,   a_interp);
    printf("xxx beta /beta_interp  = %f/%f \n", beta,    b_interp);
    printf("xxx gDM/gDM_interp     = %f/%f \n", gammadm, g_interp);
    printf("xxx SUMWGT = %le \n", SUMWGT);
    printf("xxx ia=%d to %d  ib=%d to %d  ig=%d to %d\n",
	   ia_min,ia_max, ib_min,ib_max, ig_min,ig_max );
    printf("xxx binsize(a,b,g) = %.4f, %.4f, %.4f \n",
	   a_binSize, b_binSize, g_binSize);
    
    for(ia=ia_min; ia<=ia_max; ia++ ) {
      for(ib=ib_min; ib<=ib_max; ib++ ) {
	for(ig=ig_min; ig<=ig_max; ig++ ) {
	  printf("xxx ia,ib,ig=%d,%d,%d: "
		 "WGT = %.4f  Da,Db,Dg=%.3f,%.3f,%.3f\n",
		 ia,ib,ig, INTERPWGT->WGT[ia][ib][ig],
		 DUMPLIST_Da[ia][ib][ig], DUMPLIST_Db[ia][ib][ig],
		 DUMPLIST_Dg[ia][ib][ig] );
	}
      }
    }
    
  } // end LDMP

  if ( NEGWGT ) {
    sprintf(c1err,"Invalid Negative weight ");
    sprintf(c2err,"See dump above.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);  
  }

  return ;
  
} // end get_INTERPWGT_abg


// ===========================================================
double fcn_muerrsq(char *name, double alpha, double beta, double gamma,
		   double (*COV)[NLCPAR], 
		   double z, double zerr, int optmask ) {

  // Created Feb 29 2016 by R.Kessler
  //
  // return mu-error for inputs as follows:
  //
  // *name      : name of SN (in case of error msg)
  // alpha,beta : SALT2 standardization parmas for stretch & color
  // gamma      : SALT2 standard param for logmass (NOT USED)
  // COV        : fit cov matrix + intrinsic cov matrix
  //              For BAYESN, COV[0,0] = MUERR^2 is the only non-zero element
  //
  // z,zerr     : redshift & vpec error
  // 
  // optmask += 1 -> dump flag
  // optmask += 2 -> return MUERR_FITWGT0^2
  //
  // Jun 27 2017: REFACTOR z bins
  // Sep 04 2017: use matrix-vector summing:
  //    MUERRSQ = (1,a,b) x COV x (1,a,b)
  //
  // Jun 19 2018: pass dumpFlag argument.
  // Jan 22 2021: change dumpFlag arg to optmask arg; check MUERR_WGT option
  // Jul 10 2023: refactor to work for BAYESN (pass alpha=beta=0 for BAYESN)

  bool ISMODEL_LCFIT_SALT2  = INPUTS.ISMODEL_LCFIT_SALT2 ;
  bool ISMODEL_LCFIT_BAYESN = INPUTS.ISMODEL_LCFIT_BAYESN ;
  
  bool   flag_dump    = (optmask & 1) > 0 ;
  bool   flag_fitwgt0 = (optmask & 2) > 0 ;

  double muerrsq=0.0, sqtmp, muerr_z=0.0, muerrsq_z=0.0, dmuLens;
  double VEC[NLCPAR], COVMU[NLCPAR][NLCPAR];
  int    i,j ;
  //  char VECNAME[3][8] = { "ONE  ", "ALPHA", "-BETA" } ;
  
  char fnam[] = "fcn_muerrsq" ;

  // ---------------- BEGIN ------------

  if ( flag_dump ) {
    printf(" xxx \n");
    printf(" xxx --- %s dump for SNID=%s ----- \n", fnam, name);
    printf(" xxx alpha=%le  beta=%le  z=%le   zerr=%le  optmask=%d\n",
	   alpha, beta, z, zerr, optmask );
    fflush(stdout);
  }
  
  
  if ( flag_fitwgt0 )   { return(MUERR_FITWGT0*MUERR_FITWGT0) ; }

  if ( ISMODEL_LCFIT_SALT2 ) {
    VEC[INDEX_d] = +1.0;    VEC[INDEX_s] = +alpha ;    VEC[INDEX_c] = -beta;
  }
  else if ( ISMODEL_LCFIT_BAYESN ) {
    VEC[INDEX_d] = +1.0;    VEC[INDEX_s] = 0.0 ;    VEC[INDEX_c] = 0.0;
  }
  else {
    for(i=0; i<NLCPAR; i++ ) { VEC[i] = -9.0; }
  }
  
  for(i=0; i<NLCPAR; i++ ) {
    for(j=0; j<NLCPAR; j++ ) {
      sqtmp       = VEC[j] * COV[i][j] * VEC[i] ;
      COVMU[i][j] = sqtmp;  // for diagnostic only
      muerrsq    += sqtmp ;	
    } // end j loop
  } // end i loop

  
  if( flag_dump ) { printf(" xxx mucov  = %le from COV \n", muerrsq);  }
  
  // add peculiar velocity error
  if ( zerr > 0.0 ) {
    muerr_z     = fcn_muerrz(1, z, zerr );
    muerrsq_z   = muerr_z*muerr_z;
    muerrsq    += muerrsq_z ;
  }
  else {
    muerr_z = muerrsq_z = 0.0 ;
  }

  if( flag_dump ) {
    printf(" xxx mucov  = %le with dmu(z,vpec)=%le \n",
			muerrsq, muerr_z);   fflush(stdout);
  }
    
  // add lensing error (Sep 9 2016)
  dmuLens  = INPUTS.lensing_zpar * z;
  muerrsq += (dmuLens * dmuLens);

  if( flag_dump ) {
    printf(" xxx mucov  = %le with dmuLens=%le \n",
	   muerrsq, dmuLens) ;
    printf(" xxx mucov(FINAL) = %le (does not include biasScale_muCOV)\n",
	   muerrsq);
    fflush(stdout);
  }

    
  if ( muerrsq < muerrsq_z )  {
    print_preAbort_banner(fnam);

    printf("   COV(SALT2) = \n" );
    for(i=0; i<NLCPAR; i++ ) {      
      for(j=0; j<NLCPAR; j++ )
	{ printf(" %12.6f ", COV[i][j] ); }
      printf("\n");
    }

    printf("   COV(MU) = \n" );
    for(i=0; i<NLCPAR; i++ ) {      
      for(j=0; j<NLCPAR; j++ )
	{ printf(" %12.6f ", COVMU[i][j] ); }
      printf("\n");
    }

    printf("   muerr_z  = %f (zerr=%f)\n", muerr_z, zerr);
    printf("   muerrsq(noVpec) = %le \n", muerrsq - muerrsq_z);
    printf("   dmuLens  = %f \n", dmuLens);
    printf("   alpha = %f  beta=%f \n", alpha, beta);
    sprintf(c1err,"muerrsq = %le is less than muerrsq_z = %le", 
	    muerrsq, muerrsq_z );	
    sprintf(c2err,"for SN = %s ", name);   
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  return(muerrsq) ;

} // end fcn_muerrsq

// =============================================
double fcn_muerrz(int OPT, double z, double zerr) {

  // Created July 1 2017
  // Compute muerr from redshift (z) and its error (zerr)
  // 
  // OPT=1 --> low-z approx for empty universe
  // OPT=2 --> exact calc.

  // Note that OPT=1 & 2 get closer as z increases.
  //
  // Jan 9 2018: remove zpecerr argment.

  double zerrtot, zlo, zhi, muerr = 0.0 ;
  double FAC   = 5.0/LOGTEN ;  
  double *cosPar = &INPUTS.parval[IPAR_OL] ;
  char fnam[]  = "fcn_muerrz" ;  (void)fnam;

  // --------------- BEGIN --------------

  //if(ISMODEL_LCFIT_BAYESN ) { return(0.0) ; } // ??? enable if/when this is added into LCFIT_MUERR

  
  if ( OPT == 1 ) {
    zerrtot = zerr ;
    muerr    = FAC*(zerrtot/z) * (1.0+z)/(1.0+z/2.0);
  }
  else if ( OPT == 2 )  {

    double dl1, dl2, mu1, mu2 ;
    zlo    = z-zerr;  zhi = z+zerr;
    dl1    = cosmodl(zlo,zlo,cosPar); // zhel not needed here
    dl2    = cosmodl(zhi,zhi,cosPar); // zhel not needed here
    mu1    = 5.0*log10(dl1) + 25.0 ;
    mu2    = 5.0*log10(dl2) + 25.0 ;
    muerr  = (mu2-mu1)/2.0 ;
  }

  return(muerr);

} // end fcn_muerrz


// ================================================
void fcn_ccprior_muzmap(double *xval, int USE_CCPRIOR_H11, MUZMAP_DEF *MUZMAP ) {

  // Created Jun 2019     [code moved from fcn]
  //
  // Setup info needed to compute CC prior.
  // Do not include z-dependence for each event because it's
  // too slow to compute this inside the data loop.
  // Get DMUPDF in each z bin
  //
  // Inputs:
  //   xval[]          : array of parameters passed to fcn
  //   USE_CCPRIOR_H11 : H11 option for BEAMS
  //
  // Output:
  //   MUZMAP structure
  //
  // Sep 11 2025: load MUZMAP->cosPar = INPUTS.COSPAR_UNBLIND
  //
  int NSAMPLE                      = NSAMPLE_BIASCOR ;
  TABLEVAR_DEF* TABLEVAR_CUTS      = &INFO_CCPRIOR.TABLEVAR_CUTS; // should be passed as arg?
  PROB_CCPRIOR_DEF *PROB_CCPRIOR   = &INFO_CCPRIOR.PROB_CCPRIOR ;

  double  ABGM[4]  = { xval[IPAR_ALPHA0], xval[IPAR_BETA0], 0.0, M0_DEFAULT } ;
  
  int i, idsample ;
  char fnam[] = "fcn_ccprior_muzmap";  (void)fnam ;

  // ----------- BEGIN ------------

  MUZMAP->alpha = xval[IPAR_ALPHA0];
  MUZMAP->beta  = xval[IPAR_BETA0];
  MUZMAP->M0    = M0_DEFAULT;

  // 9.11.2025 : load user cospar before blinding with random offset
  for(i=0; i < NCOSPAR ; i++ ) { MUZMAP->cosPar[i] = INPUTS.COSPAR_UNBLIND[i] ; } 

  load_DMU_CCprior(TABLEVAR_CUTS, ABGM, PROB_CCPRIOR); // load PROB_CCPRIOR->DMU[icc]

  // load MUZMAP and reset PROB_CCPRIOR
  for(idsample=0; idsample < NSAMPLE; idsample++ ) 
    { setup_MUZMAP_DMUPDF_CCPRIOR(idsample, TABLEVAR_CUTS, MUZMAP, PROB_CCPRIOR, false ); }
   
  // - - - - -

  if ( USE_CCPRIOR_H11 ) {
    for(i=0; i<NPAR_H11_TOT; i++)  { MUZMAP->H11_fitpar[i]=xval[IPAR_H11+i];}
  }

  return;

} // end fcn_ccprior_muzmap

// ================================================
void test_muerrz(void) {

  double z, muerr1, muerr2;
  double zerr = 0.001 ;
  char fnam[] = "test_muerrz" ;

  z = 0.01;

  while ( z < 2.5 ) { 
    muerr1 = fcn_muerrz(1, z, zerr);
    muerr2 = fcn_muerrz(2, z, zerr);
    printf(" xxx z=%.3f : muerr(OPT1,2) = %.4f, %.4f  DIF=%0.5f  Ratio=%.3f\n",
	   z, muerr1, muerr2, muerr1-muerr2, muerr1/muerr2 ) ; fflush(stdout);

    if ( z < 0.05 ) 
      { z += 0.002; }
    else if ( z < .5 ) 
      { z += 0.02; }
    else
      { z += 0.1; }
  }

  debugexit(fnam);

} // end test_muerrz


// ============================================
double zerr_adjust(double z, double zerr, double vpecerr, char *name) {

  // Created Jan 9 2018
  // If INPUTS.zpecerr == 0, returns zerr.
  // Otherwise, subtract vpecerr/c in quadrature, and add INPUTS.zpecerr.
  // Thus, zpecerr REPLACES vpec/c.
  //
  // Inputs:
  //   z       = CMB redshift, to apply (1+z) correction on vpecerr
  //   zerr    = zHDERR from input FITRES table
  //   vpecerr = pec-velocity error from input FITRES table
  //   name    = SN name, for error message only
  //
  // May 1 2018:
  //  + z -> CMB redshift
  //  + apply 1E-5 redshift tolerance on abort trap.
  //     --> allows for numerical truncation in FITRES file .
  //
  // Feb 18 2019: abort if arg of sqrt is negative

  double zerr_new      = zerr;
  double zpecerr_orig  = vpecerr/LIGHT_km; // from data file
  double zpecerr_user  = INPUTS.zpecerr;   // override with this user value
  double z1            = (1+z) ;
  double sqz1          = z1*z1 ;
  double sqzerr1, sqzerr2, sqzerr3, sqarg;
  double zdif_tol = 1.0E-5 ;
  char fnam[] = "zerr_adjust" ;
  
  // ---------- BEGIN ------------

  if ( zpecerr_user < 1.0E-9 ) { return(zerr); }

  sqzerr1 = zerr * zerr;
  sqzerr2 = sqz1 * zpecerr_orig * zpecerr_orig ; // original 
  sqzerr3 = sqz1 * zpecerr_user * zpecerr_user ; // user-defined

  // allow tolerance on difference to allow for
  // precision truncation on FITRES file.
  if ( z1*zpecerr_orig > zerr+zdif_tol ) {
    print_preAbort_banner(fnam);
    printf("    z1*zpecerr = %f * %f = %f \n", 
	   z1, zpecerr_orig, z1*zpecerr_orig);
    printf("    zerr = %f \n", zerr);
    sprintf(c1err,"Cannot subtract zpecerr from zerr for SNID=%s", name );
    sprintf(c2err,"zerr=%f > (1+z)*zpecerr = (%f)*%f", 
	    zerr, 1+z, zpecerr_orig);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 	
  }

  sqarg    = (sqzerr1 - sqzerr2 + sqzerr3 );

  if ( sqarg < 0.0 ) {
    print_preAbort_banner(fnam);
    printf("   sqzerr[1,2,3] = %le, %le, %le \n",
	   sqzerr1, sqzerr2, sqzerr3 );
    printf("   zpecerr_user = %f \n", zpecerr_user);
    sprintf(c1err,"sqrt(negative number); Cannot adjust zHDERR for CID=%s", name);
    sprintf(c2err,"Check pre-abort dump above.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }
  zerr_new = sqrt(sqarg );

  return(zerr_new) ;

} // end zerr_adjust 


// ******************************************
void set_defaults(void) {

  // Aug 05 2026 TZ Tang: add broken-alpha defaults (IPAR_ALPHA1, IPAR_DALPHA1_DZ,
  //                      IPAR_X1_CEN, x1_cen = -0.25, USE_ALPHA1 = 0)

  int isurvey, ifield, order, ipar, N ;
  char fnam[] = "set_defaults";
  
  // ---------------- BEGIN -----------------
  
  set_EXIT_ERRCODE(EXIT_ERRCODE_SALT2mu);
  N = store_PARSE_WORDS(-1,"", fnam); (void)N;
  sprintf( PATH_SNDATA_ROOT, "%s", getenv("SNDATA_ROOT") );

  INPUTS.ISMODEL_LCFIT_SALT2  = false  ;
  INPUTS.ISMODEL_LCFIT_BAYESN = false  ;
  sprintf(INPUTS.model_lcfit,"SALT2");

  INPUTS.cutwin_only   = false ; // same as fixpar_all, but no biasCor and no output MU,MUERR ...
  INPUTS.fixpar_all    = 0;

  INPUTS.cat_only   = false ;
  INPUTS.cat_prescale = 1;
  INPUTS.cat_file_out[0] = 0 ;
  INPUTS.write_yaml = 0 ;
  INPUTS.write_csv  = 0 ;
  INPUTS.write_chi2grid  = 0 ;

  INPUTS.minos      = 0 ; // disable default minos, Apr 22 2022
  INPUTS.nfile_data = 0 ;
  INPUTS.nfile_data_override = 0 ;
  sprintf(INPUTS.PREFIX,     "NONE" );
  INPUTS.KEYNAME_DUMPFLAG      = false ;

  INPUTS.opt_biasCor           = 0 ;
  INPUTS.sigint_biasCor        = -9.0 ; 
  INPUTS.snrmin_sigint_biasCor = BIASCOR_SNRMIN_SIGINT ;

  INPUTS.prescale_biasCor[0]   = 0;  // subset number
  INPUTS.prescale_biasCor[1]   = 1;  // integer pre-scale

  INPUTS.sigma_cell_biasCor    = 50.0; // flat WGT distribution in each cell
  INPUTS.nfile_biasCor         = 0 ;

  sprintf(INPUTS.fieldGroup_biasCor, "NONE" );
  INPUTS.use_fieldGroup_biasCor = 0 ;

  sprintf(INPUTS.fieldList_biasCor, "NONE" );
  INPUTS.use_fieldList_biasCor = 0 ;

  INPUTS.ndump_nobiasCor  = 0 ;
  INPUTS.frac_warn_nobiasCor = 0.02 ;

  INPUTS.surveyGroup_biasCor_abortFlag = 1 ;
  sprintf(INPUTS.surveyGroup_biasCor, "NONE" );
  INPUTS.use_surveyGroup_biasCor = 0 ;

  sprintf(INPUTS.surveyList_noBiasCor, "NONE" );
  INPUTS.zspec_errmax_idsample = 0.0 ;
  INPUTS.zphot_shift    = 0.0 ;

  INPUTS.min_per_cell_biasCor = 3; // Mar 2023: used to be BIASCOR_MIN_PER_CELL

  INPUTS.select_trueIa  = 0;
  INPUTS.force_realdata = 0 ;
  INPUTS.interp_biascor_logmass=1; // default is to do biasCor interp

  // default is to blind cosmo params for data
  INPUTS.blindFlag = BLINDMASK_FIXPAR; 

  INPUTS.NSPLITRAN      = 1; // default is all SN in one job
  INPUTS.JOBID_SPLITRAN = -9;

  INPUTS.iflag_duplicate = IFLAG_DUPLICATE_ABORT ;

  reset_SELECT_VAR(&INPUTS.SELECT_CUTWIN);
  reset_SELECT_VAR(&INPUTS.SELECT_PARSHIFT);  
  
  INPUTS.NCUTWIN   = 0 ; // xxx soon to be obsolete (Oct 1 2024)
  INPUTS.NPARSHIFT = 0 ; // xxx soon to be obsolete
  
  INPUTS.NFIELDLIST   = 0 ;

  INPUTS.uM0   = M0FITFLAG_ZBINS_FLAT;
  INPUTS.uzsim = 0 ; // option to set z=simz (i.e., to cheat)

  // stuff for CC prior
  INPUTS.opt_ccprior = OPT_CCPRIOR_LEGACY;
  
  INPUTS.dmubin_ccprior = 0.5 ;  // Jul 2025

  INPUTS.nfile_CCprior  = 0 ;
  INPUTS.varname_pIa[0] = 0 ;
  INPUTS.sameFile_flag_CCprior = false ;

  sprintf(INPUTS.append_varname_missing,"PROB*");
  INPUTS.force_pIa      = -9.0;
  INPUTS.perfect_pIa    = false ;
  INPUTS.typeIa_ccprior       = -9  ;

  INPUTS_PROBCC_ZERO.USE       = false ;
  INPUTS_PROBCC_ZERO.ntype     = 0 ;
  INPUTS_PROBCC_ZERO.nidsurvey = 0 ;
  INPUTS_PROBCC_ZERO.str_type_list[0]     = 0;
  INPUTS_PROBCC_ZERO.str_idsurvey_list[0] = 0;

  INPUTS.zmin = -0.01 ;
  INPUTS.zmax =  9.99 ;

  // ---------------------
  // keep obsolete input parameters (4/24/2012 RK)
  // Mar 2022: update to use nominal SALT2 cuts
  INPUTS.x1min = -3.0;
  INPUTS.x1max = +3.0;
  INPUTS.cmin  = -0.3; 
  INPUTS.cmax  = +0.3;

  INPUTS.thetamin = -3.0; // Nov 6 2025
  INPUTS.thetamax = +3.0;
  INPUTS.avmin    =  0.0; 
  INPUTS.avmax    = +1.0;

  INPUTS.nbinc_mucovscale  = 3 ;

  INPUTS.logmass_min  = -40.0 ;
  INPUTS.logmass_max  = +40.0 ;
  INPUTS.nbin_logmass =  1 ; 

  INPUTS.chi2max       = 1.0E9 ;
  INPUTS.iflag_chi2max = 0;       // Dec 2020
  INPUTS.opt_chi2max = 0;     // Aug 2026: 0 -> off; chi2max alone -> 1 (legacy)

  // ---------------------

  INPUTS.cutmask_write = 0;  // default -> write events used in fit

  INPUTS.write_biascor = 0 ;
  INPUTS.write_ccprior = 0 ;
  INPUTS.write_ccprior_status = 0 ;

  INPUTS.IDSAMPLE_SELECT.NID = 0;
  INPUTS.IDSURVEY_SELECT.NID = 0;
  INPUTS.SNTYPE_SELECT.NID = 0;


  INPUTS.nmaxString[0]   = 0 ;

  INPUTS.ncidFile_data   = 0;
  INPUTS.ncidList_data   = 0;
  INPUTS.acceptFlag_cidFile_data = 0 ;
  INPUTS.izbin_from_cidFile = 0;

  INPUTS.nmax_tot = 999888777 ;
  for(isurvey=0; isurvey < MXIDSURVEY; isurvey++ ) 
    { INPUTS.nmax_survey[isurvey] = 999888777 ; }
  for(ifield=0; ifield < MXFIELD_OVERLAP; ifield++ ) 
    { INPUTS.nmax_field[ifield]   = 999888777 ; }

  INPUTS.nzbin    =  0 ;
  INPUTS.nlogzbin =  0 ;
  INPUTS.powzbin  =  0.0 ; 
  INPUTS.znhalf   = -9.0 ;
  INPUTS.varname_z[0]   = 0 ; // use default z Z zSPEC
  INPUTS.zbinuser[0]    = 0 ; // comma-sep list of bin edges

  INPUTS.min_per_zbin = MINEVT_PER_ZBIN_DEFAULT ;

  INPUTS.nzbin_ccprior = 0 ; // 0-> use default z-bin size of 0.1
  INPUTS.nsbin_ccprior = 1 ; // number of stretch bins for CC prior
  INPUTS.ncbin_ccprior = 1 ; // number of colour bins for CC prior

  // global scatter matrix
  INPUTS.sigmB  = 0.00 ; 
  INPUTS.sigx1  = 0.00 ;
  INPUTS.sigc   = 0.00 ;
  INPUTS.xi01   = 0.0  ;
  INPUTS.xi0c   = 0.0  ;
  INPUTS.xi1c   = 0.0  ;

  INPUTS.sigint_fix[0] = 0 ;
  
  // default abort is for any fitpar error <=0
  INPUTS.maxerr_abort_c  = 0.0 ;
  INPUTS.maxerr_abort_x1 = 0.0 ;
  INPUTS.maxerr_abort_x0 = 0.0 ;

  // redshift dependent scatter matrix
  INPUTS_ZPOLY_COVMAT.NSURVEY = 0;

  for ( isurvey=0; isurvey < MXSURVEY_ZPOLY_COVMAT; isurvey++ ) {
    INPUTS_ZPOLY_COVMAT.IDSURVEY_LIST[isurvey] = -9;
    for ( order=0; order <= ORDER_ZPOLY_COVMAT; order++ ) {
	INPUTS_ZPOLY_COVMAT.sigmB[isurvey][order] = 0.0 ;
	INPUTS_ZPOLY_COVMAT.sigx1[isurvey][order] = 0.0 ;
	INPUTS_ZPOLY_COVMAT.sigc[isurvey][order]  = 0.0 ;
	INPUTS_ZPOLY_COVMAT.xi01[isurvey][order]  = 0.0 ;
	INPUTS_ZPOLY_COVMAT.xi0c[isurvey][order]  = 0.0 ;
	INPUTS_ZPOLY_COVMAT.xi1c[isurvey][order]  = 0.0 ;
    }
  }


  //Defaults
  INPUTS.zpecerr = 0.;     // error on v/c
  INPUTS.lensing_zpar = 0.0 ;

  INPUTS.zwin_vpec_check[0] = 0.01 ;  // Oct 28 2020
  INPUTS.zwin_vpec_check[1] = 0.05 ; 

  INPUTS.fitflag_sigmb       = 0;     // >0 -> option to repeat fit until chi2/dof=1
  INPUTS.redchi2_tol         = 0.02;  // tolerance on chi2.dof
  INPUTS.sigint_step1        = 0.01 ; // size of 1st sigint step 
  INPUTS.dchi2red_dsigint    = 0.0 ;
  INPUTS.scale_covint_step1  = 0.04 ; // for scale_covint

  INPUTS.prescale_simData  = 1.0 ; // include all simData by default
  INPUTS.prescale_simCC    = 1.0 ; // include all simcc by default.
  INPUTS.prescale_simIa    = 1.0 ; // include all simIa by default.
  INPUTS.ZRATE_SCALE.file[0] = 0 ; // ignore by default
  INPUTS.ZRATE_SCALE.nzbin   = 0 ;

  DOFIT_FLAG = FITFLAG_CHI2 ;
  INPUTS.zpolyflag = 0;
  //Default distance modulus parameters
  INPUTS.H0         = 70.0;
  INPUTS.uave       = 1;

  // Default parameters 

  // set IPAR_XXX params to access FITRESULTS.
  IPAR_ALPHA0=1; IPAR_BETA0=2;
  IPAR_DALPHA_DZ = 3;  IPAR_DBETA_DZ=4;
  IPAR_DALPHA_DLOGM=15; IPAR_DBETA_DLOGM=16;
  IPAR_GAMMA0=5; IPAR_DGAMMA_DZ=6;  IPAR_LOGMASS_CEN=7; IPAR_LOGMASS_TAU=8;
  IPAR_scalePCC=13, IPAR_COVINT_PARAM=14 ;
  IPAR_OL=9; IPAR_Ok=10; IPAR_w0=11;  IPAR_wa=12;
  IPAR_H11=17; NPAR_H11_TOT=6; NPAR_H11_USER=0;
  IPAR_ALPHA1=24; IPAR_DALPHA1_DZ=25; IPAR_X1_CEN=26; IPAR_X1_TAU=27; // broken alpha, Aug 2026


  for(ipar=0; ipar < MAXPAR; ipar++ ) {
    INPUTS.ipar[ipar]    = 0;
    INPUTS.parval[ipar]  = 0.0;
    INPUTS.parstep[ipar] = 0.0;
  }

  // set a few non-zero parval defaults to avoid spurious mnparm errors.
  INPUTS.parval[IPAR_LOGMASS_CEN]  = 10.0;
  INPUTS.parval[IPAR_COVINT_PARAM] = .10;
  INPUTS.parval[IPAR_H11+1]        = .1;
  INPUTS.parval[IPAR_H11+2]        = .1;
  INPUTS.parval[IPAR_H11+3]        = .1;
  INPUTS.parval[IPAR_X1_CEN]       = -0.25 ;  // default x1 pivot for broken alpha
  INPUTS.parval[IPAR_X1_TAU]       =  0.0  ;  // default 0 = hard step (no smoothing)


  for(ipar=0; ipar < MAXPAR; ipar++ )  {  INPUTS.izpar[ipar] = -99;   }
  FITINP.NFITPAR_FLOAT = 0 ;

  // ======== misc ======
  INPUTS.NDUMPLOG = 1000 ;
  INPUTS.SNID_MUCOVDUMP[0] = 0 ;
  INPUTS.debug_flag        = 0 ; 

  INPUTS.debug_malloc      = 0 ;
  INPUTS.debug_mucovscale  = -9 ; // negative to avoid i1d dump
  INPUTS.check_duplicates_biasCor = 0 ;
  
  INPUTS.restore_sigz      = 0 ; // 0->new, 1->old(legacy)
  INPUTS.restore_des5yr         = 0 ; // Sep 12 2025: disable restore flag -> implement CC prior bug fix
  INPUTS.restore_sn_unite       = 0 ; // enable Jun 8 2026; disable after SN_UNITE publication
  INPUTS.restore_bug_sigint0    = 0 ;
  INPUTS.restore_bug_muzerr     = 0 ;
  INPUTS.restore_bug_zmax_biascor = 0 ;
  INPUTS.restore_bug_mumodel_zhel = 0;
  INPUTS.restore_bug_ccprior      = 0;
  INPUTS.dustflag_keep_sim_alpha  = 0 ;

  INPUTS.nthread           = 1 ; // 1 -> no thread

  INPUTS.cidlist_debug_biascor[0] = 0 ;

  // === set blind-par values to be used if blindflag=2 (Aug 2017)
  for(ipar=0; ipar < MAXPAR; ipar++ )  {   
    INPUTS.blind_cosinePar[ipar][0] = 0.0 ;
    INPUTS.blind_cosinePar[ipar][1] = 0.0 ;
  }

  ISDATA_REAL = 1 ;
  INPUTS.blind_cosinePar[IPAR_OL][0] = 0.06;   
  INPUTS.blind_cosinePar[IPAR_OL][1] = 23434. ;

  INPUTS.blind_cosinePar[IPAR_w0][0] = 0.20 ; 
  INPUTS.blind_cosinePar[IPAR_w0][1] = 8430. ;

  sprintf(INPUTS.varname_gamma,VARNAME_LOGMASS);
  INPUTS.USE_GAMMA0  = 0 ;
  INPUTS.USE_ALPHA1  = 0 ;

  INPUTS.LCUTWIN_DISABLE  = false;
  INPUTS.APPLY_CUTWIN_pIa = false;
  init_CUTMASK();

  init_GENPOLY(&INPUTS.GENPOLY_MUREF);

#ifdef USE_SUBPROCESS
  SUBPROCESS.USE         = false ;
  SUBPROCESS.ITER        = -9;
  SUBPROCESS.INPUT_ISEED = 12345;
  SUBPROCESS.STDOUT_CLOBBER  = 1; // default is to clobber each stdout
  SUBPROCESS.NEVT_SIM_PRESCALE     = -9; 
#endif


  return ;

}   // end of set_defaults

// =====================================
void init_CUTMASK(void) {
  int bit,evtype;

  for (bit=0; bit < MXCUTBIT; bit++ ) {
    CUTMASK_LIST[bit] = (1 << bit);
    for(evtype=0; evtype < MXEVENT_TYPE; evtype++ ) { 
      NSTORE_CUTBIT[evtype][bit] = 0 ; 
    }
  }

  for(bit=0; bit < MXNUM_SAMPLE; bit++ ) { NREJECT_BIASCOR_BYSAMPLE[bit] = 0;  }


  sprintf(CUTSTRING_LIST[CUTBIT_z],         "z"  );
  sprintf(CUTSTRING_LIST[CUTBIT_s],        "x1" );
  sprintf(CUTSTRING_LIST[CUTBIT_c],         "c"  );
  sprintf(CUTSTRING_LIST[CUTBIT_logmass],   "logmass"  );
  sprintf(CUTSTRING_LIST[CUTBIT_MINBIN],    "min per zbin");
  sprintf(CUTSTRING_LIST[CUTBIT_CUTWIN],    "CUTWIN");
  sprintf(CUTSTRING_LIST[CUTBIT_FIELD],     "CUTFIELD");
  sprintf(CUTSTRING_LIST[CUTBIT_sntype],    "sntype");
  sprintf(CUTSTRING_LIST[CUTBIT_HOST],      "HOST");
  sprintf(CUTSTRING_LIST[CUTBIT_BADERR],    "BADERR among SALT2 fitPar");
  sprintf(CUTSTRING_LIST[CUTBIT_BADCOV],    "BADCOV among SALT2 fitPar");
  sprintf(CUTSTRING_LIST[CUTBIT_SPLITRAN],  "SPLITRAN-subset"); 
  sprintf(CUTSTRING_LIST[CUTBIT_SIMPS],     "sim Prescale" ) ;
  sprintf(CUTSTRING_LIST[CUTBIT_BIASCOR],   "valid BIASCOR" );
  sprintf(CUTSTRING_LIST[CUTBIT_zBIASCOR],  "z-range BIASCOR" );
  sprintf(CUTSTRING_LIST[CUTBIT_sBIASCOR], "x1-range BIASCOR" );
  sprintf(CUTSTRING_LIST[CUTBIT_cBIASCOR],  "c-range BIASCOR" );
  sprintf(CUTSTRING_LIST[CUTBIT_TRUESNIa],  "TRUESNIa" );
  sprintf(CUTSTRING_LIST[CUTBIT_TRUESNCC],  "TRUESNCC" );
  sprintf(CUTSTRING_LIST[CUTBIT_DUPL],      "DUPLICATE" );
  sprintf(CUTSTRING_LIST[CUTBIT_NMAXCUT],   "NMAXCUT" );
  sprintf(CUTSTRING_LIST[CUTBIT_IDSAMPLE],  "IDSAMPLE" );
  sprintf(CUTSTRING_LIST[CUTBIT_IDSURVEY],  "IDSURVEY" );
  sprintf(CUTSTRING_LIST[CUTBIT_CHI2],      "CHI2" );
  sprintf(CUTSTRING_LIST[CUTBIT_CID],       "CID"  );

} // end init_CUTMASK

// ============================================
void set_fitPar(int ipar, double val, double step, 
		double bndmin, double bndmax, int use) {
  INPUTS.parval[ipar]    = val ;
  INPUTS.parstep[ipar]   = step ;
  INPUTS.parbndmin[ipar] = bndmin;  
  INPUTS.parbndmax[ipar] = bndmax ;
  INPUTS.ipar[ipar]      = use ;
  INPUTS.izpar[ipar]     = -9; // init

  sprintf(INPUTS.blindString[ipar], "UNDEFINED");
}


// ******************************************
void read_data(void) {

  // Created Jun 4 2019: Refactored data-read.
  // 
  // May 12 2021: call read_data_override here before set_CUTMASK is called.
  //
  // Dec 13 2022: call prepare_IDSAMPLE_biasCor() here before applying
  //              cuts so that IDSAMPLE-dependent cuts can be applied.
  //
  // Nov 25 2026: set IFORMAT

  int  NFILE = INPUTS.nfile_data;
  int  NEVT_TOT, NEVT[MXFILE_DATA], ifile, NVAR_ORIG, IFILETYPE, LEN_MALLOC ;
  int  ISTART, NROW, isn, NF_TEXT=0, NF_NPZ=0 ;
  TABLEVAR_DEF *TABLEVAR = &INFO_DATA.TABLEVAR;
  char *dataFile ;
  char fnam[] = "read_data" ;

  // -------------- BEGIN --------------

  sprintf(BANNER,"%s", fnam);
  fprint_banner(FP_STDOUT,BANNER);   

  USE_EVENT_TYPE[EVENT_TYPE_DATA] = true;
  SNTABLE_VERSION_PHOTOMETRY[0] = 0 ; // reset list of phot versions

  // read each file quickly to get total size of arrays to malloc
  NEVT_TOT = 0 ;
  for(ifile=0; ifile < NFILE; ifile++ ) {
    dataFile     = INPUTS.dataFile[ifile];
    NEVT[ifile]  = SNTABLE_NEVT(dataFile,TABLENAME_FITRES);  
    NEVT_TOT    += NEVT[ifile];
    fprintf(FP_STDOUT, "\t Found %d events in %s \n", NEVT[ifile], dataFile);
    fflush(FP_STDOUT);
    if ( ISFILE_NPZ(dataFile) ) { NF_NPZ++; } else { NF_TEXT++; }
  }  
   
  // check format
  INFO_DATA.IFORMAT = -9;
  if ( NF_TEXT > 0 ) { INFO_DATA.IFORMAT = IFORMAT_TEXT; }
  if ( NF_NPZ  > 0 ) { INFO_DATA.IFORMAT = IFORMAT_NPZ; }

  if ( NF_TEXT > 0 && NF_NPZ > 0 ) {
    sprintf(c1err,"NFILE[TEXT,NPZ] = %d, %d", NF_TEXT, NF_NPZ);
    sprintf(c2err,"Cannot mix formats among input data tables.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 	
  }

  // - - - - --  
  // malloc arrays to read fitres data file
  LEN_MALLOC = NEVT_TOT + 10 ;
  TABLEVAR->LEN_MALLOC = LEN_MALLOC ;
  malloc_INFO_DATA(+1,LEN_MALLOC);

  // loop again over each data file: read and append INFO_DATA arrays
  for(ifile=0; ifile < NFILE; ifile++ ) {
    dataFile    = INPUTS.dataFile[ifile];
    IFILETYPE   = TABLEFILE_OPEN(dataFile,"read", fnam);
    NVAR_ORIG   = SNTABLE_READPREP(IFILETYPE,"FITRES");  (void)NVAR_ORIG;
    ISTART      = TABLEVAR->NSN_ALL ;

    SNTABLE_READPREP_TABLEVAR(ifile, ISTART, NEVT[ifile],
			      TABLEVAR);

    if ( INPUTS.cat_only ) 
      { NROW = NEVT[ifile]; SNTABLE_CLOSE_TEXT(); }
    else
      { NROW = SNTABLE_READ_EXEC(0); }    // read entire file; load arrays
    TABLEVAR->NSN_ALL += NROW ;

    TABLEVAR->EVENT_RANGE[ifile][0] = ISTART ;
    TABLEVAR->EVENT_RANGE[ifile][1] = ISTART + NROW - 1;
    sprintf(TABLEVAR->INPUT_FILE[ifile],"%s", dataFile);
    store_input_varnames(ifile, TABLEVAR) ;
  }

  
  // store comma-sep list of VERSION_PHOTOMETRY; note that
  // SNTABLE_VERSION_PHOTOMETRY appends comma-sep list internally
  // so here we just do a simple copy.
  sprintf(VERSION_PHOTOMETRY_EVENT_TYPE[EVENT_TYPE_DATA],"%s",
	  SNTABLE_VERSION_PHOTOMETRY);

  // apply parameter blinding (after we know if DATA are real or sim)
  apply_blindpar();

  store_output_varnames(); // May 2020
  
  // compute more table variables
  for(isn=0; isn < TABLEVAR->NSN_ALL; isn++ ) { 
    compute_more_TABLEVAR(isn, TABLEVAR ); 
  }

  // Nov 2024: shift data values
  apply_data_parshift(TABLEVAR, &INPUTS.SELECT_PARSHIFT) ;

  // Nov 2020: e.g., replace VPEC, HOST_LOGMASS, etc ..
  read_data_override(); 

  prepare_IDSAMPLE_biasCor(); 

  // apply cuts after data override
  int NPASS=0;
  for(isn=0; isn < TABLEVAR->NSN_ALL; isn++ ) { 
    compute_CUTMASK(isn, TABLEVAR ); 
    if ( TABLEVAR->CUTMASK[isn] == 0 ) { NPASS++ ; }
  }


  if ( NPASS == 0 ) {
    print_preAbort_banner(fnam);
    print_eventStats(EVENT_TYPE_DATA, fnam);
    sprintf(c1err,"All DATA events fail cuts");
    sprintf(c2err,"Check cut-windows in SALT2mu input file.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 	
  }

  return;

} // end read_data 


// ****************************************            
float malloc_MUCOV(int opt, int IDSAMPLE, CELLINFO_DEF *CELLINFO, char *WHAT ) {

  // Created July 28 2021 by Dillon Brout
  // Compute CELLINFO bins and malloc arrays.
  // Used later for adjusting muErr based on RMS from sim.
  // Input opt not used,.
  // Sep 14 2021: malloc USE element
  // Jan 12 2023: changed hard-coded logmass binning values to use inputs.logmass_min[max]
  // May 31 2026: print binning for z, c, m

  int debug_malloc = INPUTS.debug_malloc ;
  bool DO_MAD      = (INPUTS.opt_biasCor & MASK_BIASCOR_MAD)        > 0;
  bool DO_COVSCALE = (INPUTS.opt_biasCor & MASK_BIASCOR_MUCOVSCALE) > 0;
  bool DO_COVADD   = (INPUTS.opt_biasCor & MASK_BIASCOR_MUCOVADD)   > 0;

  float f_MEM = 0.0;
  int NCELL;

  int NBINa,NBINb,NBINg,NBINm,NBINz,NBINc ;
  double cmin,cmax,cbin,c_lo,c_hi,c_avg, zmin, zmax;
  double mmin,mmax,mbin,m_lo,m_hi,m_avg;
  int ic,im ;

  int NPERCELL_REALLOC=2000;
  char fnam[] = "malloc_MUCOV";

  // ------------- BEGIN --------------

  NBINa    = INFO_BIASCOR.BININFO_SIM_ALPHA.nbin ;
  NBINb    = INFO_BIASCOR.BININFO_SIM_BETA.nbin ;  
  NBINg    = INFO_BIASCOR.BININFO_SIM_GAMMADM.nbin ;  

  // redshift bins are same as for biasCor
  copy_BININFO(&CELLINFO_BIASCOR[IDSAMPLE].BININFO_z, 
	       &CELLINFO->BININFO_z);

  NBINz = CELLINFO->BININFO_z.nbin ;
  zmin  = CELLINFO->BININFO_z.lo[0] ;
  zmax  = CELLINFO->BININFO_z.hi[NBINz-1] ;

  // setup color bins that are coarser than those for muBias.
  // Note that other bins (a,b,z) are same for muCOVscale and muBias.
  if ( INPUTS.ISMODEL_LCFIT_SALT2 ) 
    { cmin=INPUTS.cmin; cmax=INPUTS.cmax; }
  else if ( INPUTS.ISMODEL_LCFIT_BAYESN ) 
    { cmin=INPUTS.avmin; cmax=INPUTS.avmax; }
  else
    { cmin = cmax = -9.0 ; }

  NBINc=INPUTS.nbinc_mucovscale; // user input instead of hard-wired (March 2022 MVincenzi)
  cbin=(cmax-cmin)/(double)NBINc;


  // Jun 11 2021: include logmass bins.
  NBINm = CELLINFO_BIASCOR[IDSAMPLE].BININFO_m.nbin ;
  if ( NBINm == 1 ) 
    { NBINm = 1; mmin=-15.0; mmax=15.0; mbin=30.0 ; } // legacy behavior
  else  { 
    // start with 2 logmass bins for devel; later decide on either
    // biasCor logmass bins, or hard-wired bins such as for color
    NBINm = 2; 
    mmin=INPUTS.logmass_min; 
    mmax=INPUTS.logmass_max; 
    mbin=(mmax-mmin)/(double)NBINm ;
  }

  // - - - - 
  NCELL    = NBINa * NBINb * NBINg * NBINz * NBINc * NBINm ;
  CELLINFO->NCELL = NCELL ; 

  // ---------------------------------------------
  // malloc global struct to store CELLINFO
  fprintf(FP_STDOUT, "\t Malloc %s CELL-INFO arrays with size=%d "
	  "(IDSAMPLE=%d)\n", WHAT, NCELL, IDSAMPLE);


  printf("\t  NBINz = %d: %.3f < z < %.3f \n",  NBINz, zmin, zmax);
  printf("\t  NBINc = %d: %.3f < c < %.3f \n",  NBINc, cmin, cmax );
  printf("\t  NBINm = %d: %.3f < m < %.3f \n",  NBINm, mmin, mmax );

  int MEMD     = NCELL   * sizeof(double);
  int MEMI     = NCELL   * sizeof(int);
  int MEMB     = NCELL   * sizeof(bool);

  print_debug_malloc(+1*debug_malloc,fnam);

  // allocate redshift bins
  CELLINFO->USE      =  (bool   *) malloc(MEMB);
  CELLINFO->NperCell =  (int    *) malloc(MEMI);
  CELLINFO->WperCell =  (double *) malloc(MEMD);
  CELLINFO->AVG_z    =  (double *) malloc(MEMD);
  CELLINFO->AVG_m    =  (double *) malloc(MEMD);
  CELLINFO->AVG_LCFIT[INDEX_c] = (double *) malloc(MEMD);

  // set color bins; and note that color bins are different ...
  CELLINFO->BININFO_LCFIT[INDEX_c].nbin    = NBINc ;
  CELLINFO->BININFO_LCFIT[INDEX_c].binSize = cbin ;
  for(ic=0; ic < NBINc; ic++ ) {
    c_lo  = cmin + cbin * (double)ic ;
    c_hi  = c_lo + cbin ;
    c_avg = 0.5*(c_lo + c_hi) ;
    CELLINFO->BININFO_LCFIT[INDEX_c].lo[ic]  = c_lo ;
    CELLINFO->BININFO_LCFIT[INDEX_c].hi[ic]  = c_hi ;
    CELLINFO->BININFO_LCFIT[INDEX_c].avg[ic] = c_avg ;
  }

  
  // June 11 2021: set logmass bins
  CELLINFO->BININFO_m.nbin    = NBINm ;
  CELLINFO->BININFO_m.binSize = mbin ;
  for(im=0; im < NBINm; im++ ) {
    m_lo  = mmin + mbin * (double)im ;
    m_hi  = m_lo + mbin ;
    m_avg = 0.5*(m_lo + m_hi) ;
    CELLINFO->BININFO_m.lo[im]  = m_lo ;
    CELLINFO->BININFO_m.hi[im]  = m_hi ;
    CELLINFO->BININFO_m.avg[im] = m_avg ;
  }

  f_MEM += malloc_double2D(+1, NCELL, NPERCELL_REALLOC, &CELLINFO->WGT_POP );
  f_MEM += malloc_double2D(+1, NCELL, NPERCELL_REALLOC, &CELLINFO->PULL );

  if ( DO_MAD ) {
    if (DO_COVSCALE || DO_COVADD) {

      f_MEM += malloc_double2D(+1, NCELL, NPERCELL_REALLOC, &CELLINFO->ABSPULL );

      /* xxx mark delete Jun 3 2026 xxxxxxxx
      CELLINFO->ABSPULL =  (double **) malloc(sizeof(double*)*NCELL);
      CELLINFO->PULL    =  (double **) malloc(sizeof(double*)*NCELL);
      int MEMD_REALLOC = sizeof(double)*NPERCELL_REALLOC ;
      for (i1d=0; i1d<NCELL; i1d++) { 
	CELLINFO->ABSPULL[i1d] = (double *) malloc(MEMD_REALLOC);
	CELLINFO->PULL[i1d]    = (double *) malloc(MEMD_REALLOC);
      }
      xxxxxxxx end mark xxxxxx */

    }
    if ( DO_COVADD ) {

      f_MEM += malloc_double2D(+1, NCELL, NPERCELL_REALLOC, &CELLINFO->MURES );
      f_MEM += malloc_double2D(+1, NCELL, NPERCELL_REALLOC, &CELLINFO->MUCOV );

      /* xxx mark delete Jun 3 2026 xxxxxxxx    
      CELLINFO->MURES =  (double **) malloc(sizeof(double*)*NCELL);
      CELLINFO->MUCOV =  (double **) malloc(sizeof(double*)*NCELL);
      for (i1d=0; i1d<NCELL; i1d++){
	CELLINFO->MURES[i1d] = (double *) malloc(sizeof(double)*NPERCELL_REALLOC);
	CELLINFO->MUCOV[i1d] = (double *) malloc(sizeof(double)*NPERCELL_REALLOC);
      }
      xxxxxxxx end mark xxxxxx */
    }
  }


  return f_MEM;
} // end malloc_MUCOV


void release_all_malloc(void) {

  // Created Feb 26 2026

  int itable ;
  char fnam[] = "release_all_malloc" ;

  // --------- BEGIN ---------

  print_banner(fnam); 

  malloc_INFO_DATA(-1,0);

  if ( SUBPROCESS.USE ) {
    for(itable=0; itable < SUBPROCESS.N_OUTPUT_TABLE; itable++ )
      { SUBPROCESS_MALLOC_OUTPUT_TABLE(-1, itable, 0);  } 

    SUBPROCESS_MALLOC_INPUTS(-1);

    //    free(SUBPROCESS.SIM_REWGT); 
    free(SUBPROCESS.RANFLAT_REWGT); 
    free(SUBPROCESS.RANFLAT_PRESCALE);
    free(SUBPROCESS.DUMPFLAG_REWGT);
  }

  return;

} // end release_all_malloc

// ****************************************
void malloc_INFO_DATA(int opt, int LEN_MALLOC ) {

  // Created June 5 2019
  // Malloc or free INFO_DATA strucure.
  // opt > 0 --> malloc
  // opt < 0 --> free
  //
  // Jan 22 2021: malloc set_fitwgt0
  // Jun 29 2021: check nfile_biasCor for biascor-dependent mallocs

  int nfile_biasCor = INPUTS.nfile_biasCor ;
  int EVENT_TYPE    = EVENT_TYPE_DATA;
  int debug_malloc = INPUTS.debug_malloc ;
  int MEMD, MEMI, MEMB, i_mem, N_MEM=0;
  long long MEMTOT=0 ;
  float f_MEMORY = 0.0 ;
  float f_MEM[10];
  char  COMMENT_MEM[10][80];
  char fnam[] = "malloc_INFO_DATA";

  // ------------- BEGIN --------------

  print_debug_malloc(opt*debug_malloc,fnam);

  if ( opt > 0 ) {

    // start with generic malloc to read any FITRES file
    f_MEM[N_MEM] = malloc_TABLEVAR(opt, LEN_MALLOC, &INFO_DATA.TABLEVAR);
    sprintf(COMMENT_MEM[N_MEM], "TABLEVAR");	  N_MEM++;

    CUTMASK_POINTER[EVENT_TYPE]         = &INFO_DATA.TABLEVAR.CUTMASK[0];
    IDSAMPLE_POINTER[EVENT_TYPE]        = &INFO_DATA.TABLEVAR.IDSAMPLE[0];
    NALL_CUTMASK_POINTER[EVENT_TYPE]    = &INFO_DATA.TABLEVAR.NSN_ALL;
    NPASS_CUTMASK_POINTER[EVENT_TYPE]   = &INFO_DATA.TABLEVAR.NSN_PASSCUTS;
    NREJECT_CUTMASK_POINTER[EVENT_TYPE] = &INFO_DATA.TABLEVAR.NSN_REJECT;

    // DATA-specific mallocs ...
    MEMD  = LEN_MALLOC * sizeof(double);
    MEMI  = LEN_MALLOC * sizeof(int);
    MEMB  = LEN_MALLOC * sizeof(bool);

    INFO_DATA.mumodel        = (double*) malloc(MEMD); MEMTOT+=MEMD;
    INFO_DATA.M0             = (double*) malloc(MEMD); MEMTOT+=MEMD;
    INFO_DATA.mu             = (double*) malloc(MEMD); MEMTOT+=MEMD;
    INFO_DATA.muerr          = (double*) malloc(MEMD); MEMTOT+=MEMD; 
    INFO_DATA.muerr_raw      = (double*) malloc(MEMD); MEMTOT+=MEMD;
    INFO_DATA.muerr_vpec     = (double*) malloc(MEMD); MEMTOT+=MEMD;
    INFO_DATA.mures          = (double*) malloc(MEMD); MEMTOT+=MEMD;
    INFO_DATA.mupull         = (double*) malloc(MEMD); MEMTOT+=MEMD;
    INFO_DATA.muerr_last     = (double*) malloc(MEMD); MEMTOT+=MEMD;
    INFO_DATA.muerrsq_last   = (double*) malloc(MEMD); MEMTOT+=MEMD;
    INFO_DATA.sigCC_last     = (double*) malloc(MEMD); MEMTOT+=MEMD;
    INFO_DATA.sqsigCC_last   = (double*) malloc(MEMD); MEMTOT+=MEMD;
    INFO_DATA.chi2           = (double*) malloc(MEMD); MEMTOT+=MEMD;
    INFO_DATA.probcc_beams   = (double*) malloc(MEMD); MEMTOT+=MEMD;

    if ( nfile_biasCor > 0 ) {
      INFO_DATA.muCOVscale_calc = (double*) malloc(MEMD); MEMTOT+=MEMD;
      INFO_DATA.muCOVscale     = (double*) malloc(MEMD); MEMTOT+=MEMD;
      INFO_DATA.muCOVadd       = (double*) malloc(MEMD); MEMTOT+=MEMD;
      INFO_DATA.muBias         = (double*) malloc(MEMD); MEMTOT+=MEMD;
      INFO_DATA.muBiasErr      = (double*) malloc(MEMD); MEMTOT+=MEMD;
      INFO_DATA.muBias_zinterp = (double*) malloc(MEMD); MEMTOT+=MEMD;
      INFO_DATA.set_fitwgt0    = (bool  *) malloc(MEMB); MEMTOT+=MEMB;
      INFO_DATA.set_fitwgt0_cutwin = (bool *) malloc(MEMB); MEMTOT+=MEMB;
      INFO_DATA.nevt_biascor   = (int   *) malloc(MEMI); MEMTOT+=MEMI;
    }

    f_MEM[N_MEM] = (float)(MEMTOT/1.0E6);
    sprintf(COMMENT_MEM[N_MEM], "INFO_DATA");  N_MEM++;

    if ( nfile_biasCor > 0 ) {
      // fitParBias[isn][ipar] to allow passing mB,x1,c via array
      f_MEM[N_MEM] = malloc_double2D(opt, LEN_MALLOC, NLCPAR+1, 
				     &INFO_DATA.fitParBias ); // <== returned
      sprintf(COMMENT_MEM[N_MEM], "INFO_DATA.fitparBias");  N_MEM++;

      f_MEM[N_MEM] = 
	malloc_FITPARBIAS_ALPHABETA(opt, LEN_MALLOC,
				    &INFO_DATA.FITPARBIAS_ALPHABETA );
      sprintf(COMMENT_MEM[N_MEM], "INFO_DATA.FITPARBIAS_AB");  N_MEM++;

      // MUCOVSCALE_AB[isn][ia][ib][ig]
      f_MEM[N_MEM] = 
	malloc_double4D(opt, LEN_MALLOC, MXa, MXb, MXg,
			&INFO_DATA.MUCOVSCALE_ALPHABETA ); //<==return
      sprintf(COMMENT_MEM[N_MEM], "INFO_DATA.MUCOVSCALE");  N_MEM++; 

      f_MEM[N_MEM] = 
	malloc_double4D(opt, LEN_MALLOC, MXa, MXb, MXg,
			&INFO_DATA.MUCOVADD_ALPHABETA ); //<==return
      sprintf(COMMENT_MEM[N_MEM], "INFO_DATA.MUCOVADD");  N_MEM++; 

      f_MEM[N_MEM] = 
	malloc_shortint4D(opt, LEN_MALLOC, MXa, MXb, MXg,
			  &INFO_DATA.I1D_MUCOVSCALE ); //<==return
      sprintf(COMMENT_MEM[N_MEM], "INFO_DATA.I1D_MUCOVSCALE");  N_MEM++; 

    }

    for(i_mem=0; i_mem < N_MEM; i_mem++ ) {
      f_MEMORY += f_MEM[i_mem];
      fprintf(FP_STDOUT, "\t %s: allocate %7.3f MB for %s\n", 
	      fnam, f_MEM[i_mem], COMMENT_MEM[i_mem] );
    }

    INFO_DATA.MEMORY = f_MEMORY; 
    fprintf(FP_STDOUT, "\t %s:   TOTAL  %7.3f MB \n\n", fnam, f_MEMORY); 
    fflush(FP_STDOUT);
  }
  else {
    malloc_TABLEVAR(opt, LEN_MALLOC, &INFO_DATA.TABLEVAR);
    free(INFO_DATA.mumodel);
    free(INFO_DATA.M0);
    free(INFO_DATA.mu);
    free(INFO_DATA.muerr);
    free(INFO_DATA.muerr_raw);
    free(INFO_DATA.muerr_vpec);
    free(INFO_DATA.mures);
    free(INFO_DATA.mupull);
    free(INFO_DATA.muerr_last);
    free(INFO_DATA.muerrsq_last);
    free(INFO_DATA.sigCC_last);
    free(INFO_DATA.sqsigCC_last);
    free(INFO_DATA.muBias);
    free(INFO_DATA.muBiasErr);
    free(INFO_DATA.muBias_zinterp);
    free(INFO_DATA.chi2);
    free(INFO_DATA.probcc_beams);


    if ( nfile_biasCor > 0 ) {
      free(INFO_DATA.muCOVscale_calc);
      free(INFO_DATA.muCOVscale);
      free(INFO_DATA.muCOVadd);
      free(INFO_DATA.muBias);
      free(INFO_DATA.muBiasErr); 
      free(INFO_DATA.muBias_zinterp); 
      free(INFO_DATA.set_fitwgt0);
      free(INFO_DATA.set_fitwgt0_cutwin);
      free( INFO_DATA.nevt_biascor);

      malloc_double2D(opt, LEN_MALLOC, NLCPAR+1, &INFO_DATA.fitParBias ); 
      malloc_FITPARBIAS_ALPHABETA(opt, LEN_MALLOC,
				  &INFO_DATA.FITPARBIAS_ALPHABETA );
      malloc_double4D(opt, LEN_MALLOC, MXa, MXb, MXg, 
		      &INFO_DATA.MUCOVSCALE_ALPHABETA ); 
      malloc_double4D(opt, LEN_MALLOC, MXa, MXb, MXg, 
		      &INFO_DATA.MUCOVADD_ALPHABETA ); 
    }

  }


  return ;

} // end malloc_INFO_DATA


// ****************************************
void apply_data_parshift(TABLEVAR_DEF *TABLEVAR, SELECT_VAR_DEF *PARSHIFT) {

  // Created Oct 2024
  //     output fitres to have the shifted value; use OVERRIDE structure??
  //
  int NVAR_TABLE = TABLEVAR->NVAR[0];
  int EVENT_TYPE = TABLEVAR->EVENT_TYPE ;
  char *STRTYPE  = STRING_EVENT_TYPE[EVENT_TYPE];
  bool IS_DATA   = ( EVENT_TYPE == EVENT_TYPE_DATA);
  int NVAR_TOT = OUTPUT_VARNAMES.NVAR_TOT ;
    
  bool DOFLAG, MATCH;
  int ivar, ipar ;
  double SHIFT_VAL ;

  int IPAR_SHIFT_zHD     = -9;
  int IPAR_SHIFT_VPEC    = -9;
  int IPAR_SHIFT_LOGMASS = -9;
  int IPAR_SHIFT_mB      = -9;    
  
  char *varName_table, *varName_parshift ;
  char fnam[] = "apply_data_parshift" ;
  
  // --------- BEGIN ----------

  if ( PARSHIFT->NVAR == 0 ) { return; }

  // map ivar_out to ivar_parshift so that output function can
  // quickly identify which output variables get replaced.
  if ( IS_DATA ) {
    INFO_DATA.IVAR_PARSHIFT_OUTPUT_INVMAP = (int*) malloc(NVAR_TOT*sizeof(int));
    for(ivar=0; ivar < NVAR_TOT; ivar++ ) 
      { INFO_DATA.IVAR_PARSHIFT_OUTPUT_INVMAP[ivar] = -9; }
  }
  
  for(ivar=0; ivar < NVAR_TABLE; ivar++ ) { 
    varName_table = TABLEVAR->VARNAMES_LIST[0][ivar];
    
    for ( ipar=0; ipar < PARSHIFT->NVAR ; ipar++ ) {
      varName_parshift = PARSHIFT->NAME_LIST[ipar];
      SHIFT_VAL        = PARSHIFT->VAL_LIST[ipar];
      
      MATCH  = ( strcmp(varName_table,varName_parshift) == 0 ) ;
      DOFLAG = set_DOFLAG_SELECT_VAR(ivar, ipar, IS_DATA, PARSHIFT ) ;
      
      if ( MATCH && DOFLAG ) {

	// store ivar -> ipar map to use later when writing output FITRES file.
	if(IS_DATA) { INFO_DATA.IVAR_PARSHIFT_OUTPUT_INVMAP[ivar] = ipar ; }
	
	printf("   %s: shift %-20s by %7.3e for %s\n",
	       fnam, varName_table, SHIFT_VAL, STRTYPE );
	fflush(stdout);
	
	if ( strcmp(VARNAME_zHD,varName_table) == 0 )
	  { IPAR_SHIFT_zHD = ipar; }
	else if ( strcmp(VARNAME_VPEC,varName_table) == 0 )
	  { IPAR_SHIFT_VPEC = ipar; }
	else if ( strcmp(VARNAME_LOGMASS,varName_table) == 0 )
	  { IPAR_SHIFT_LOGMASS = ipar; }
	else if ( strcmp(VARNAME_SALT2_mB,varName_table) == 0 )
	  { IPAR_SHIFT_mB = ipar; }
	else if ( strcmp(VARNAME_SALT2_mx,varName_table) == 0 )
	  { IPAR_SHIFT_mB = ipar; }			
	else {
	  sprintf(c1err,"PARSHIFT for %s is not defined", varName_table);
	  sprintf(c2err,"Need to update function %s", fnam);
	  errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);	  
	}
	
      }
    }  // end ipar loop over user parshift keys
    
  } // end ivar loop over table vars


  // - - - - - - - - - - - - - - - - - - - - -
  
  int isn ;
  for (isn=0; isn < TABLEVAR->NSN_ALL; isn++ ) {   

    ipar = IPAR_SHIFT_zHD ;
    if ( ipar >= 0 ) {
      TABLEVAR->zhd[isn] += PARSHIFT->VAL_LIST[ipar];
      INFO_DATA.PTRVAL_PARSHIFT[ipar] = TABLEVAR->zhd ;
    }

    ipar = IPAR_SHIFT_VPEC ;
    if ( ipar >= 0 ) {
      TABLEVAR->vpec[isn] += PARSHIFT->VAL_LIST[ipar];
      INFO_DATA.PTRVAL_PARSHIFT[ipar] = TABLEVAR->vpec ;
    }

    ipar = IPAR_SHIFT_LOGMASS ;
    if ( ipar >= 0 ) {
      TABLEVAR->host_logmass[isn] += PARSHIFT->VAL_LIST[ipar];
      INFO_DATA.PTRVAL_PARSHIFT[ipar] = TABLEVAR->host_logmass ;
    }

    ipar = IPAR_SHIFT_mB ;
    if ( ipar >= 0 ) {
      TABLEVAR->fitpar[INDEX_d][isn] += PARSHIFT->VAL_LIST[ipar];
      INFO_DATA.PTRVAL_PARSHIFT[ipar] = TABLEVAR->fitpar[INDEX_d] ;
    }
    
  } // end isn loop
  
  
  //debugexit(fnam);
  return ;

} // end apply_data_parshift


// ****************************************
void read_data_override(void) {

  // Created Nov 13 2020
  // Read optional data_override file, and replace value in data arrays. 
  // For VPEC and VPEC_ERR, also modify zHD and zHDERR, respectively. 
  // Similarly, for zHEL override, update zCMB and zHD.
  //
  // May 12 2021: for HOST_LOGMASS, also set CUTVAL for applying cuts.
  // Nov 18 2021: 
  //   + allow VPECERR or VPEC_ERR
  //   + avoid double-counting zHD override if zHEL and VPEC are both
  //      on override list. Same for zHDERR with ZHELERR and VPECERR.
  //
  // Aug 19 2026:
  //   + abort on zHDERR since we don't know how to decompose into vpec and zhel errors
  //   + fix bugs so that zHD override works
  //
  // Aug 25 2026: 
  //   + major refactor to clean up mess from few years ago. I had defined 
  //     variables for most z-quantities, but only implmented what was needed at the time.
  //     New logic is much simpler.
  //     ABORT on duplicate CID in override file.
  //
  // Sep 14 2026:
  //   + add more protection for PTRVAL_OVERRIDE
  //   + for zHD update, check TABLEVAR.zXXX instead pf PTRVAL_OVERRIDE

  int IVAR_OVER_VPEC = -9, IVAR_OVER_VPECERR = -9 ;
  int IVAR_OVER_zHEL = -9, IVAR_OVER_zHELERR = -9 ;
  int IVAR_OVER_zHD  = -9, IVAR_OVER_zHDERR  = -9 ;
  int IVAR_OVER_zCMB = -9, IVAR_OVER_zCMBERR = -9 ;
  int IVAR_OVER_LOGMASS = -9 ;

  int NSN_CHANGE[MXVAR_OVERRIDE];
  int nfile_over     = INPUTS.nfile_data_override;
  int ICUTWIN_GAMMA  = INFO_DATA.TABLEVAR.ICUTWIN_GAMMA ;
  int debug_malloc   = INPUTS.debug_malloc ;
  int ifile_data, ifile_over, NROW;
  int ivar_data, NVAR_DATA, ivar_over, NVAR_OVER, OPTMASK, ntmp;
  char *ptrFile, *varName, *VARNAMES_STRING_DATA, *VARNAMES_STRING_OVER ;
  char fnam[] = "read_data_override" ;

  int LDMP = 0;
  // ------------- BEGIN --------------

  INFO_DATA.NVAR_OVERRIDE = 0;
  if ( nfile_over == 0 ) { return; }

  print_banner(fnam);  printf("\n");

  // prepare comma sep list of all varNames in first data files
  // (later may need to check all data files?)
  print_debug_malloc(+1*debug_malloc,fnam);
  VARNAMES_STRING_DATA = (char*) malloc(MXCHAR_VARLIST*sizeof(char));
  VARNAMES_STRING_DATA[0] = 0;
  ifile_data = 0 ; // primary file index
  NVAR_DATA = INFO_DATA.TABLEVAR.NVAR[ifile_data];
  for(ivar_data=0; ivar_data < NVAR_DATA; ivar_data++ ) { 
    varName = INFO_DATA.TABLEVAR.VARNAMES_LIST[ifile_data][ivar_data];
    catVarList_with_comma(VARNAMES_STRING_DATA,varName);
  }


  // read in all of the override files and store variables
  // that appear in the data
  OPTMASK = 4; // append each file
  for(ifile_over=0; ifile_over < nfile_over; ifile_over++ ) {
    ptrFile = INPUTS.dataFile_override[ifile_over];
    ENVreplace(ptrFile,fnam,1);
    NROW = SNTABLE_AUTOSTORE_INIT(ptrFile,"OVERRIDE", 
				  VARNAMES_STRING_DATA, OPTMASK);
    (void)NROW;
  }

  // check each data varName and store those which exist in 
  // an override file

  VARNAMES_STRING_OVER    = (char*) malloc(MXCHAR_VARLIST*sizeof(char));
  VARNAMES_STRING_OVER[0] = NVAR_OVER = 0 ;
  for(ivar_data=0; ivar_data < NVAR_DATA; ivar_data++ ) { 
    varName = INFO_DATA.TABLEVAR.VARNAMES_LIST[0][ivar_data];
    if ( EXIST_VARNAME_AUTOSTORE(varName) )  { 
      catVarList_with_comma(VARNAMES_STRING_OVER,varName); 

      if ( strcmp(varName,VARNAME_VPEC) == 0     ) 
	{ IVAR_OVER_VPEC = NVAR_OVER ; }

      if ( strcmp(varName,VARNAME_VPECERR) == 0 ) 
	{ IVAR_OVER_VPECERR = NVAR_OVER ; }
      if ( strcmp(varName,VARNAME_VPECERR2) == 0 ) // alternate key 11.18.2021
	{ IVAR_OVER_VPECERR = NVAR_OVER ; }

      if ( strcmp(varName,VARNAME_zHEL) == 0     ) 
	{ IVAR_OVER_zHEL = NVAR_OVER ; }

      if ( strcmp(varName,VARNAME_zHELERR) == 0     ) 
	{ IVAR_OVER_zHELERR = NVAR_OVER ; }

      if ( strcmp(varName,VARNAME_zCMB) == 0     ) 
	{ IVAR_OVER_zCMB = NVAR_OVER ; }

      if ( strcmp(varName,VARNAME_zCMBERR) == 0     ) 
	{ IVAR_OVER_zCMBERR = NVAR_OVER ; }

      if ( strcmp(varName,VARNAME_zHD) == 0  ) 
	{ IVAR_OVER_zHD = NVAR_OVER ; }     

      if ( strcmp(varName,VARNAME_zHDERR) == 0  ) 
	{ IVAR_OVER_zHDERR = NVAR_OVER ; }  

      if ( strcmp(varName,VARNAME_LOGMASS) == 0     ) 
	{ IVAR_OVER_LOGMASS = NVAR_OVER ; }

      NVAR_OVER++ ;
    }
  }

  printf("\t IVAR_OVER[VPEC, VPECERR]  = %2d, %2d \n", IVAR_OVER_VPEC, IVAR_OVER_VPECERR);
  printf("\t IVAR_OVER[zHEL, zHELERR]  = %2d, %2d \n", IVAR_OVER_zHEL, IVAR_OVER_zHELERR);
  printf("\t IVAR_OVER[zCMB, zCMBERR]  = %2d, %2d \n", IVAR_OVER_zCMB, IVAR_OVER_zCMBERR);
  printf("\t IVAR_OVER[zHD,  zHDERR ]  = %2d, %2d \n", IVAR_OVER_zHD,  IVAR_OVER_zHDERR );
  fflush(stdout);

  // - - - - - - - -
  // check for conflicts

  if ( NVAR_OVER == 0 ) {
    sprintf(c1err,"Found zero override variables.");
    sprintf(c2err,"Check VARNAMES in datafile_override");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }
  
  if ( IVAR_OVER_zHD >= 0 ) {
    sprintf(c1err,"Won't override zHD because VPEC & zHEL are ambiguous.");
    sprintf(c2err,"Suggest providing VPEC and/or zHEL");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 	  
  }
  if ( IVAR_OVER_zHDERR >= 0 ) {
    sprintf(c1err,"Won't override zHDERR because VPECERR & zHELERR are ambiguous.");
    sprintf(c2err,"Suggest providing VPEC_ERR and/or zHELERR");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 	  
  }
    
  /* xxxx mark delete Aug 25 2026 xxxxxxxx
  if ( IVAR_OVER_zCMB >= 0 ) {
    sprintf(c1err,"Cannot override zCMB.");
    sprintf(c2err,"Try overrid for zHEL or zHD");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  if ( IVAR_OVER_zHELERR >= 0 ) {
    sprintf(c1err,"Sorry, zHELERR override not implemented yet.");
    sprintf(c2err,"Please post Github issue if this is important.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }
  xxxxxx end mark xxxxx */

  // - - - - - - 
  // if VPEC or zHEL or zCMB is on override list, add recalc zHD to override list.

  if ( IVAR_OVER_VPEC >= 0 || IVAR_OVER_zHEL >= 0 || IVAR_OVER_zCMB >= 0 ) {   
    if ( IVAR_OVER_zHD < 0 ) {
      IVAR_OVER_zHD = NVAR_OVER ;
      printf("\t Append IVAR_OVER_zHD = %d \n", IVAR_OVER_zHD);
      NVAR_OVER++; catVarList_with_comma(VARNAMES_STRING_OVER,VARNAME_zHD); 
    }
  }

  // if zHELERR or VPEC_ERR is on override list, add recalculated zHDERR
  // Note that explicit zHDERR on override list results in abort.
  if ( IVAR_OVER_VPECERR >= 0 || IVAR_OVER_zHELERR >= 0 || IVAR_OVER_zCMBERR >=0 )  {
    if ( IVAR_OVER_zHDERR < 0 ) {
      IVAR_OVER_zHDERR = NVAR_OVER ; 
      printf("\t Append IVAR_OVER_zHDERR = %d \n", IVAR_OVER_zHDERR);
      NVAR_OVER++;   catVarList_with_comma(VARNAMES_STRING_OVER,VARNAME_zHDERR); 
    }
  }


  INFO_DATA.NVAR_OVERRIDE = NVAR_OVER;

  if ( NVAR_OVER >= MXVAR_OVERRIDE )  {
    sprintf(c1err,"NVAR_OVERRIDE=%d exceeds bound.", NVAR_OVER);
    sprintf(c2err,"Check MXVAR_OVERRIDE=%d parameter", MXVAR_OVERRIDE);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }


  // - - - - - -
  // convert comma sep list to array
  parse_commaSepList("OVERRIDE", VARNAMES_STRING_OVER, 
		     MXVAR_OVERRIDE, MXCHAR_VARNAME, &ntmp, 
		     &INFO_DATA.VARNAMES_OVERRIDE);

  // - - - - - - -
  // assign pointer to float array for each override variable
  for(ivar_over=0; ivar_over < NVAR_OVER; ivar_over++ ) {
    varName   = INFO_DATA.VARNAMES_OVERRIDE[ivar_over] ;
    NSN_CHANGE[ivar_over] = 0 ;

    if ( strcmp(varName,VARNAME_VPEC) == 0 )
      { INFO_DATA.PTRVAL_OVERRIDE[ivar_over] = INFO_DATA.TABLEVAR.vpec ;  }   

    // Nov 18 2021: allow VPECERR or VPEC_ERR
    else if ( strcmp(varName,VARNAME_VPECERR) == 0 ) 
      { INFO_DATA.PTRVAL_OVERRIDE[ivar_over] = INFO_DATA.TABLEVAR.vpecerr; }  
    else if ( strcmp(varName,VARNAME_VPECERR2) == 0 ) 
      { INFO_DATA.PTRVAL_OVERRIDE[ivar_over] = INFO_DATA.TABLEVAR.vpecerr; }  

    else if ( strcmp(varName,"HOST_LOGMASS") == 0 ) 
      { INFO_DATA.PTRVAL_OVERRIDE[ivar_over] = INFO_DATA.TABLEVAR.host_logmass ;  }

    
    // - - - - - 
    else if ( strcmp(varName,"zCMB") == 0 ) 
      { INFO_DATA.PTRVAL_OVERRIDE[ivar_over] = INFO_DATA.TABLEVAR.zcmb ; }
    else if ( strcmp(varName,"zCMBERR") == 0 ) 
      { INFO_DATA.PTRVAL_OVERRIDE[ivar_over] = INFO_DATA.TABLEVAR.zcmberr ;  }

    else if ( strcmp(varName,"zHEL") == 0 ) 
      { INFO_DATA.PTRVAL_OVERRIDE[ivar_over] = INFO_DATA.TABLEVAR.zhel ;  }
    else if ( strcmp(varName,"zHELERR") == 0 ) 
      { INFO_DATA.PTRVAL_OVERRIDE[ivar_over] = INFO_DATA.TABLEVAR.zhelerr ;  }

    else if ( strcmp(varName,"zHD") == 0 ) 
      { INFO_DATA.PTRVAL_OVERRIDE[ivar_over] = INFO_DATA.TABLEVAR.zhd ;  }
    else if ( strcmp(varName,"zHDERR") == 0 ) 
      { INFO_DATA.PTRVAL_OVERRIDE[ivar_over] = INFO_DATA.TABLEVAR.zhderr ;  }

    else {
      sprintf(c1err,"Unable to implement override for %s", varName);
      sprintf(c2err,"Might need to update function %s", fnam );
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }
  }  // end ivar_over loop

  // - - - - - - - - -  
  // loop over each data event and each varname to override, 
  // and replace value.

  int NSN_DATA = INFO_DATA.TABLEVAR.NSN_ALL ;
  int istat, isn, NROW_MATCH;
  bool  override_zhd, override_zhderr;
  char *name, cval[MXCHAR_CCID] ;
  double dval_array[10], dval, dz ;    
  double zhd_orig=-9.0,  zhd_over=-9.0,  zhderr_orig=-9.0,  zhderr_over=-9.0 ;   
  double zhel_orig=-9.0, zhel_over=-9.0, zhelerr_orig=-9.0, zhelerr_over=-9.0 ;  
  double zcmb_orig=-9.0, zcmb_over=-9.0, zcmberr_orig=-9.0, zcmberr_over=-9.0 ; 
  double vpec_orig=-9.0, vpec_over=-9.0, vpecerr_orig=-9.0, vpecerr_over=-9.0 ;  

  // use void to avoid compile warnings for unused variables
  (void)zhd_orig;   (void)zhd_over;   (void)zhderr_orig ;   (void)zhderr_over;
  (void)zhel_orig;  (void)zhel_over;  (void)zhelerr_orig ;  (void)zhelerr_over;
  (void)zcmb_orig;  (void)zcmb_over;  (void)zcmberr_orig ;  (void)zcmberr_over;
  (void)vpec_orig;  (void)vpec_over;  (void)vpecerr_orig ;  (void)vpecerr_over;

  // - - - - -  - -
  for(isn=0; isn < NSN_DATA; isn++ ) { 

    name       = INFO_DATA.TABLEVAR.name[isn] ;
    zhel_orig  = (double)INFO_DATA.TABLEVAR.zhel[isn];
    zcmb_orig  = (double)INFO_DATA.TABLEVAR.zcmb[isn];
    zhd_orig   = (double)INFO_DATA.TABLEVAR.zhd[isn];
    vpec_orig  = (double)INFO_DATA.TABLEVAR.vpec[isn];

    zhelerr_orig = (double)INFO_DATA.TABLEVAR.zhelerr[isn];
    zcmberr_orig = (double)INFO_DATA.TABLEVAR.zcmberr[isn];
    zhderr_orig  = (double)INFO_DATA.TABLEVAR.zhderr[isn];
    vpecerr_orig = (double)INFO_DATA.TABLEVAR.vpecerr[isn];

    LDMP = ( strcmp(name,"xxx1369567") == 0 ) ;
    if ( LDMP ) {
      printf(" 0. xxx ----------------------------------------------------------- \n");
      printf(" 1. xxx %s isn=%d  SNID=%s  zHEL(orig) = %.4f\n", fnam, isn, name, zhel_orig );
      fflush(stdout);
    }

    override_zhd = override_zhderr = false;

    for(ivar_over=0; ivar_over < NVAR_OVER; ivar_over++ ) {

      if ( ivar_over == IVAR_OVER_zHD    ) { continue ; }
      if ( ivar_over == IVAR_OVER_zHDERR ) { continue ; }


      varName = INFO_DATA.VARNAMES_OVERRIDE[ivar_over];
      istat   = 0 ;
      NROW_MATCH = SNTABLE_AUTOSTORE_READ(name, varName, &istat, dval_array, cval );      
      dval       = dval_array[0];  // dval_array holds duplicates to avoid mem overwrite

      if ( NROW_MATCH > 1 ) {
	sprintf(c1err,"Override file has %d duplicates for SNID = %s", NROW_MATCH, name);
	sprintf(c2err,"Remove duplicates from OVERRIDE file");
	errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 	
      }
     
      if ( LDMP ) {
	printf(" 2. xxx %s:\t isn=%d  ivar_over=%d(%s) of %d  istat=%d  NROW_MATCH=%d \n", 
	       fnam, isn, ivar_over, varName, NVAR_OVER, istat, NROW_MATCH );
	fflush(stdout);
      }

      if ( istat == 0 ) {

	// check computed zhd changes based on changes to vpec[err] and/or zhel

	if ( ivar_over == IVAR_OVER_VPEC ) {
	  // override zHD, but NOT zHEL nor zCMB
	  if(!override_zhd) { NSN_CHANGE[IVAR_OVER_zHD]++ ; }
	  override_zhd = true ;
	}
	else if ( ivar_over == IVAR_OVER_zHEL || ivar_over == IVAR_OVER_zCMB ) {
	  // override zHEL, zCMB and zHD

	  if ( ivar_over == IVAR_OVER_zHEL ) 
	    { dz = (dval-zhel_orig); }  // dval = zhel override value
	  else
	    { dz = (dval-zcmb_orig); }  // dval = zcmb override value

	  if ( LDMP ) { 
	    printf(" 2b. xxx %s: \t isn=%d zhel_orig=%.4f  zcmb_orig=%.4f  dz=%.4f \n",
		   fnam, isn, zhel_orig, zcmb_orig, dz );
	    printf(" 2c  xx %s: \t IVAR_OVER_zHEL=%d  IVAR_OVER_zCMB=%d \n",
		   fnam, IVAR_OVER_zHEL, IVAR_OVER_zCMB );
	    fflush(stdout);
	  }

	  if ( IVAR_OVER_zHEL >= 0 ) 
	    { INFO_DATA.PTRVAL_OVERRIDE[IVAR_OVER_zHEL][isn] = zhel_orig + dz ;  }
	  if ( IVAR_OVER_zCMB >= 0 ) 
	    { INFO_DATA.PTRVAL_OVERRIDE[IVAR_OVER_zCMB][isn] = zcmb_orig + dz ; }

	  if( !override_zhd ) { NSN_CHANGE[IVAR_OVER_zHD]++ ; }
	  override_zhd = true ;
	}

	else if ( ivar_over == IVAR_OVER_VPECERR ) {	 
	  vpecerr_over = dval;
	  INFO_DATA.TABLEVAR.zmuerr[isn] = vpecerr_over/LIGHT_km ;// Erik Peterson 11/19
	  if ( !override_zhderr ) { NSN_CHANGE[IVAR_OVER_zHDERR]++ ; }
          override_zhderr = true ;
	}
	else if ( ivar_over == IVAR_OVER_zHELERR || ivar_over == IVAR_OVER_zCMBERR ) {

	  if ( IVAR_OVER_zHELERR >= 0 ) 
	    { INFO_DATA.PTRVAL_OVERRIDE[IVAR_OVER_zHELERR][isn] = dval; }

	  if ( IVAR_OVER_zCMBERR >= 0 ) 
	    { INFO_DATA.PTRVAL_OVERRIDE[IVAR_OVER_zCMBERR][isn] = dval; }

	  if ( !override_zhderr ) { NSN_CHANGE[IVAR_OVER_zHDERR]++ ; }
          override_zhderr = true ;
	}
	
	else if ( ivar_over == IVAR_OVER_LOGMASS && ICUTWIN_GAMMA >= 0 ) {
	  double logmass = dval;
	  INFO_DATA.TABLEVAR.CUTVAL[ICUTWIN_GAMMA][isn] = logmass ;
	}

	if ( LDMP ) 
	  { printf(" 3. xxx %s:\t isn=%d \n", fnam, isn); fflush(stdout); }

	// apply override on current ivar_over variable AFTER checking zhd[err] overrides
	INFO_DATA.PTRVAL_OVERRIDE[ivar_over][isn] = dval;
	NSN_CHANGE[ivar_over]++ ;

	// update zhd and mumodel
	if ( override_zhd ) {

	  /* xxxxxxxxx mark del 9.14.2026 xxxxxx
	  double zhel    = INFO_DATA.PTRVAL_OVERRIDE[IVAR_OVER_zHEL][isn] ;
	  double zcmb    = INFO_DATA.PTRVAL_OVERRIDE[IVAR_OVER_zCMB][isn] ;	  
	  double vpec    = INFO_DATA.PTRVAL_OVERRIDE[IVAR_OVER_VPEC][isn] ;	  
	  xxxxxxxx end mark */

	  double zhel    = INFO_DATA.TABLEVAR.zhel[isn];
	  double zcmb    = INFO_DATA.TABLEVAR.zcmb[isn];
	  double vpec    = INFO_DATA.TABLEVAR.vpec[isn];

	  double zhd     = zhd_compute(zcmb, vpec); 
	  double dl      = cosmodl_forFit(zhel, zhd, INPUTS.COSPAR);  
	  double mumodel = 5.0*log10(dl) + 25.0 ;
	  INFO_DATA.PTRVAL_OVERRIDE[IVAR_OVER_zHD][isn]  = zhd;
	  INFO_DATA.TABLEVAR.mumodel[isn]                = mumodel;
	}
	
	// update zhd error
	if ( override_zhderr ) {
	  /* xxxxxx mark del 9.14.2026 xxxxxx
	  double zcmb    = INFO_DATA.PTRVAL_OVERRIDE[IVAR_OVER_zCMB][isn] ;	  
	  double zcmberr = INFO_DATA.PTRVAL_OVERRIDE[IVAR_OVER_zCMBERR][isn] ; 
	  double vpecerr = INFO_DATA.PTRVAL_OVERRIDE[IVAR_OVER_VPECERR][isn] ;
	  xxxxxxx end */

	  double zcmb    = INFO_DATA.TABLEVAR.zcmb[isn];
	  double zcmberr = INFO_DATA.TABLEVAR.zcmberr[isn];
	  double vpecerr = INFO_DATA.TABLEVAR.vpecerr[isn];
	  double zhderr  = zhderr_compute(zcmb, zcmberr, vpecerr); 
	  INFO_DATA.PTRVAL_OVERRIDE[IVAR_OVER_zHDERR][isn] = zhderr ;
	}
       
      } // end istat if-block

    } // end ivar_over
  } // end isn 


  // - - - - - - 
  // Finally, map ivar_out to ivar_over so that output function can
  // quickly identify which output variables get replaced.
  int ivar_out, NVAR_TOT = OUTPUT_VARNAMES.NVAR_TOT ;  
  INFO_DATA.IVAR_OVERRIDE_OUTPUT_INVMAP = (int*) malloc(NVAR_TOT*sizeof(int));
  for(ivar_out=0; ivar_out < NVAR_TOT; ivar_out++ ) {
    varName   = OUTPUT_VARNAMES.LIST[ivar_out] ; 
    ivar_over = ivar_matchList(varName, NVAR_OVER, 
			       INFO_DATA.VARNAMES_OVERRIDE );   
    INFO_DATA.IVAR_OVERRIDE_OUTPUT_INVMAP[ivar_out] = ivar_over ;
  }

  // - - - - -
  // print summary of changes
  for(ivar_over=0; ivar_over < NVAR_OVER; ivar_over++ ) {
    varName   = INFO_DATA.VARNAMES_OVERRIDE[ivar_over] ;
    printf("   Override %-20.20s for %d of %d events \n",
	   varName, NSN_CHANGE[ivar_over], NSN_DATA ); 
    fflush(stdout);
  }

  print_debug_malloc(-1*debug_malloc,fnam);
  free(VARNAMES_STRING_DATA);
  free(VARNAMES_STRING_OVER);

  SNTABLE_AUTOSTORE_RESET(); // Oct 27 2025
  return ;

} // end  read_data_override


// ****************************************
void malloc_INFO_BIASCOR(int opt, int LEN_MALLOC ) {

  // Created June 5 2019
  // Malloc or free INFO_BIASCOR structure
  // opt > 0 --> malloc
  // opt < 0 --> free

  int  NSAMPLE    = NSAMPLE_BIASCOR;
  int  EVENT_TYPE = EVENT_TYPE_BIASCOR ;
  int  MEMB       = LEN_MALLOC * sizeof(int8_t);     // one byte
  int  MEMBIAS    = NSAMPLE * sizeof(FITPARBIAS_DEF*);
  int  MEMCOV     = NSAMPLE * sizeof(float*);
  int debug_malloc = INPUTS.debug_malloc ;

  int  MEMADD=0 ;
  float f_MEMORY = 0.0 ;
  char fnam[] = "malloc_INFO_BIASCOR";

  // ------------- BEGIN --------------

  print_debug_malloc(opt*debug_malloc,fnam);

  if ( opt > 0 ) {
    
    // start with generic malloc to read any FITRES file
    f_MEMORY = malloc_TABLEVAR(opt, LEN_MALLOC, &INFO_BIASCOR.TABLEVAR);

    // set pointers to track event stats vs. EVENT_TYPE
    CUTMASK_POINTER[EVENT_TYPE]         = &INFO_BIASCOR.TABLEVAR.CUTMASK[0];
    IDSAMPLE_POINTER[EVENT_TYPE]        = &INFO_BIASCOR.TABLEVAR.IDSAMPLE[0];
    NALL_CUTMASK_POINTER[EVENT_TYPE]    = &INFO_BIASCOR.TABLEVAR.NSN_ALL;
    NPASS_CUTMASK_POINTER[EVENT_TYPE]   = &INFO_BIASCOR.TABLEVAR.NSN_PASSCUTS;
    NREJECT_CUTMASK_POINTER[EVENT_TYPE] = &INFO_BIASCOR.TABLEVAR.NSN_REJECT ;

    // BIASCOR-specific mallocs ...

    MEMADD += MEMB; INFO_BIASCOR.iz  = (int8_t*)malloc(MEMB);
    MEMADD += MEMB; INFO_BIASCOR.IZ  = (int8_t*)malloc(MEMB);
    MEMADD += MEMB; INFO_BIASCOR.IA  = (int8_t*)malloc(MEMB);
    MEMADD += MEMB; INFO_BIASCOR.IB  = (int8_t*)malloc(MEMB);
    MEMADD += MEMB; INFO_BIASCOR.IG  = (int8_t*)malloc(MEMB);

    // allocate IDSAMPLE-dimention here. The NCELL dimension
    // is allocate later in set_MAPCELL_biascor (when NCELL is known)
    INFO_BIASCOR.FITPARBIAS = (FITPARBIAS_DEF**) malloc ( MEMBIAS );
    INFO_BIASCOR.MUCOVSCALE = (float **        ) malloc ( MEMCOV  );    
    INFO_BIASCOR.MUCOVADD   = (float **        ) malloc ( MEMCOV  );

    // print memory consumption to stdout
    f_MEMORY += ((float)MEMADD) / 1.0E6 ;
    INFO_BIASCOR.MEMORY = f_MEMORY;
    fprintf(FP_STDOUT, "\t %s: %6.3f MB \n", fnam, f_MEMORY); 
    fflush(FP_STDOUT);

  }
  else {
    // free memory
    malloc_TABLEVAR(opt, LEN_MALLOC, &INFO_BIASCOR.TABLEVAR);
    free(INFO_BIASCOR.iz); free(INFO_BIASCOR.IZ);
    free(INFO_BIASCOR.IA); free(INFO_BIASCOR.IB);
  }


  return ;
  

} // end malloc_INFO_BIASCOR

// ****************************************
void malloc_INFO_CCPRIOR(int opt, int LEN_MALLOC, int LEN_MALLOC_CUTS) {

  // Created June 5 2019
  // Malloc or free INFO_CCPRIOR structure.
  // opt > 0 --> malloc
  // opt < 0 --> free

  //  int EVENT_TYPE   = EVENT_TYPE_CCPRIOR ;
  int USE_BIASCOR  = ( INFO_BIASCOR.TABLEVAR.NSN_PASSCUTS > 0 ) ;
  int debug_malloc = INPUTS.debug_malloc ;
  int MEMTOT=0 ;
  float f_MEMORY = 0.0 ;
  char fnam[] = "malloc_INFO_CCPRIOR";

  // ------------- BEGIN --------------

  print_debug_malloc(opt*debug_malloc,fnam);

  if ( opt > 0 ) {
    
    // start with generic malloc to read any FITRES file
    if ( LEN_MALLOC ) { 
      f_MEMORY = malloc_TABLEVAR(opt, LEN_MALLOC, &INFO_CCPRIOR.TABLEVAR); 
      if ( USE_BIASCOR ) {
	f_MEMORY += 
	  malloc_FITPARBIAS_ALPHABETA(opt, LEN_MALLOC,
				      &INFO_CCPRIOR.FITPARBIAS_ALPHABETA );
      }
    }

    if ( LEN_MALLOC_CUTS ) {
      f_MEMORY = 
	malloc_TABLEVAR(opt, LEN_MALLOC_CUTS, &INFO_CCPRIOR.TABLEVAR_CUTS); 
   
      if ( USE_BIASCOR ) {
	f_MEMORY += 
	  malloc_FITPARBIAS_ALPHABETA(opt, LEN_MALLOC_CUTS,
				      &INFO_CCPRIOR.FITPARBIAS_ALPHABETA_CUTS);
      }
    }

    f_MEMORY += (float)(MEMTOT)/1.0E6 ;
    INFO_CCPRIOR.MEMORY = f_MEMORY;
    fprintf(FP_STDOUT, "\t %s: %6.3f MB \n", fnam, f_MEMORY); 
    fflush(FP_STDOUT);

  }
  else {
    if ( LEN_MALLOC ) {
      malloc_TABLEVAR(opt, LEN_MALLOC, &INFO_CCPRIOR.TABLEVAR);
      if ( USE_BIASCOR ) {
	malloc_FITPARBIAS_ALPHABETA(opt, LEN_MALLOC,
				    &INFO_CCPRIOR.FITPARBIAS_ALPHABETA );
      }
    }

  }


  return ;
  

} // end malloc_INFO_CCPRIOR


// ****************************************
float malloc_TABLEVAR(int opt, int LEN_MALLOC, TABLEVAR_DEF *TABLEVAR) {

  // Created June 5 2019
  // Malloc or free TABLEVAR elements (works for DATA,BIASCOR,CCPRIOR).
  // opt > 0 --> malloc TABLEVAR arrays with LEN_MALLOC elements
  // opt < 0 --> free TABLEVAR
  //
  // Functions returns memory allocated in Mega-bytes
  //
  // Jun 30 2021: fix bug summing memory from malloc_float3D; see f_MEM
  // Nov 17 2022: check REQUIRE_pIa to allocate pIa memory
  //     (for biasCor and CCprior, read pIa only if cutwin(pIa) is defined)

  int  EVENT_TYPE   = TABLEVAR->EVENT_TYPE;
  bool IS_DATA      = (EVENT_TYPE == EVENT_TYPE_DATA);
  bool REQUIRE_pIa  = TABLEVAR->REQUIRE_pIa;

  int MEMF    = LEN_MALLOC  * sizeof(float);
  int MEMI    = LEN_MALLOC  * sizeof(int);
  int MEMS    = LEN_MALLOC  * sizeof(short int);
  int MEMB    = LEN_MALLOC  * sizeof(bool);
  int MEMC    = LEN_MALLOC  * sizeof(char*);
  int MEMC2   = MXCHAR_CCID * sizeof(char);

  bool DOBIAS_MU = ( INPUTS.opt_biasCor & MASK_BIASCOR_MU     ) ;
  bool IDEAL     = ( INPUTS.opt_biasCor & MASK_BIASCOR_COVINT ) ;

  int  NLCPAR_LOCAL = NLCPAR ; // beware that ILCPAR_MIN/MAX isn't set yet
  if ( DOBIAS_MU ) { NLCPAR_LOCAL++ ; }

  bool USE_FIELD = true; // Nov 2024 
  long long MEMTOT=0;
  float f_MEMTOT, f_MEM ;
  int  i, NCUTWIN;
  int debug_malloc = INPUTS.debug_malloc ;
  char fnam[] = "malloc_TABLEVAR" ;

  // ------------- BEGIN --------------

  print_debug_malloc(opt*debug_malloc,fnam);

  if ( opt > 0 ) {   
    
    TABLEVAR->name =  (char**)malloc(MEMC);
    for(i=0; i<LEN_MALLOC; i++ )  { 
      TABLEVAR->name[i] = (char*)malloc(MEMC2); 
      MEMTOT += MEMC2; 
      TABLEVAR->name[i][0] = 0 ;
    }

    if ( USE_FIELD ) {
      TABLEVAR->field =  (char**)malloc(MEMC);
      for(i=0; i<LEN_MALLOC; i++ ) {
	 TABLEVAR->field[i] = (char*)malloc(MEMC2); MEMTOT+=MEMC2; 
      }  
    }


    // allocate 3D array: covmat[isn][ipar0][ipar1]
    // Note that this array cannot be read or passed as ISN-array,
    // but it can be passed as 2D array to functions.

    f_MEM = 0.0;
    f_MEM += malloc_float3D(+1, LEN_MALLOC, NLCPAR, NLCPAR,
			    &TABLEVAR->covmat_fit );
    f_MEM += malloc_float3D(+1, LEN_MALLOC, NLCPAR, NLCPAR,
			    &TABLEVAR->covmat_tot );
    MEMTOT += (int)(f_MEM * 1.0E6); // convert MB back to bytes (Jun 2021)

    if ( IDEAL ) { 
      TABLEVAR->x0_ideal = (float *) malloc(MEMF); MEMTOT+=MEMF;
      for (i=0; i < NLCPAR_LOCAL ; i++ ) 
	{ TABLEVAR->fitpar_ideal[i] = (float *) malloc(MEMF); MEMTOT+=MEMF; }
    }

    if ( IS_DATA ) 
      { TABLEVAR->peakmjd = (float *) malloc(MEMF); MEMTOT += MEMF;  }


      for (i=0; i < NLCPAR_LOCAL; i++ ) {
	TABLEVAR->fitpar[i]     = (float *) malloc(MEMF); MEMTOT+=MEMF;
	TABLEVAR->fitpar_err[i] = (float *) malloc(MEMF); MEMTOT+=MEMF;
      }


    if ( INPUTS.ISMODEL_LCFIT_SALT2 ) {
      TABLEVAR->warnCov       = (bool  *) malloc(MEMB); MEMTOT+=MEMB;
      TABLEVAR->x0            = (float *) malloc(MEMF); MEMTOT+=MEMF;
      TABLEVAR->x0err         = (float *) malloc(MEMF); MEMTOT+=MEMF;
      TABLEVAR->COV_x0x1      = (float *) malloc(MEMF); MEMTOT+=MEMF;
      TABLEVAR->COV_x0c       = (float *) malloc(MEMF); MEMTOT+=MEMF;
      TABLEVAR->COV_x1c       = (float *) malloc(MEMF); MEMTOT+=MEMF;
    }
    else if ( INPUTS.ISMODEL_LCFIT_BAYESN )  {      

    }

    TABLEVAR->zhd           = (float *) malloc(MEMF); MEMTOT+=MEMF;
    TABLEVAR->zhderr        = (float *) malloc(MEMF); MEMTOT+=MEMF;
    TABLEVAR->zcmb          = (float *) malloc(MEMF); MEMTOT+=MEMF;
    TABLEVAR->zcmberr       = (float *) malloc(MEMF); MEMTOT+=MEMF;
    TABLEVAR->zhel          = (float *) malloc(MEMF); MEMTOT+=MEMF;
    TABLEVAR->zhelerr       = (float *) malloc(MEMF); MEMTOT+=MEMF;

    if ( INPUTS.zspec_errmax_idsample > 0.0 ) {
      TABLEVAR->zprior      = (float *) malloc(MEMF); MEMTOT+=MEMF;
      TABLEVAR->zpriorerr   = (float *) malloc(MEMF); MEMTOT+=MEMF;
    }

    TABLEVAR->vpec          = (float *) malloc(MEMF); MEMTOT+=MEMF;
    TABLEVAR->vpecerr       = (float *) malloc(MEMF); MEMTOT+=MEMF;
    TABLEVAR->zmuerr        = (float *) malloc(MEMF); MEMTOT+=MEMF; // 6/2020
    TABLEVAR->snrmax        = (float *) malloc(MEMF); MEMTOT+=MEMF;

    if ( REQUIRE_pIa )  {
      TABLEVAR->pIa                = (float *) malloc(MEMF); MEMTOT+=MEMF;
    } 
    TABLEVAR->IS_SPEC_CONFIRMED  = (bool  *) malloc(MEMB); MEMTOT+=MEMB;
      
    MEMTOT += malloc_TABLEVAR_HOST(LEN_MALLOC,TABLEVAR,VARNAME_LOGMASS);

    TABLEVAR->IDSURVEY      = (short int *) malloc(MEMS); MEMTOT+=MEMS;
    TABLEVAR->IDFIELD       = (short int *) malloc(MEMS); MEMTOT+=MEMS;    
    TABLEVAR->IDSAMPLE      = (short int *) malloc(MEMS); MEMTOT+=MEMS;
    TABLEVAR->NUPD_SORT_IDSAMPLE = (short int*) malloc(MEMS); MEMTOT+=MEMS; // Feb 2026
    TABLEVAR->SNTYPE        = (short int *) malloc(MEMS); MEMTOT+=MEMS;
    TABLEVAR->OPT_PHOTOZ    = (short int *) malloc(MEMS); MEMTOT+=MEMS;
    TABLEVAR->IS_PHOTOZ     = (bool      *) malloc(MEMB); MEMTOT+=MEMB;
    TABLEVAR->IZBIN         = (short int *) malloc(MEMS); MEMTOT+=MEMS;
    TABLEVAR->CUTMASK       = (int *)       malloc(MEMI); MEMTOT+=MEMI;

    TABLEVAR->ICUTWIN_GAMMA       = -9 ;
    TABLEVAR->ICUTWIN_VARNAME_PIA = -9 ;

    NCUTWIN = INPUTS.SELECT_CUTWIN.NVAR ; 
    
    for(i=0; i < NCUTWIN; i++ ) 
      { MEMTOT += malloc_TABLEVAR_CUTVAL(LEN_MALLOC, i, TABLEVAR ); }
  
    TABLEVAR->SIM_TEMPLATE_INDEX  = (short int *) malloc(MEMS); MEMTOT+=MEMS;
    TABLEVAR->SIM_ZCMB         = (float *) malloc(MEMF); MEMTOT+=MEMF;
    TABLEVAR->SIM_VPEC         = (float *) malloc(MEMF); MEMTOT+=MEMF;
    TABLEVAR->SIM_MU           = (float *) malloc(MEMF); MEMTOT+=MEMF;
    TABLEVAR->SIM_MUz          = (float *) malloc(MEMF); MEMTOT+=MEMF;

    TABLEVAR->SIM_WGT_POPULATION = (float *) malloc(MEMF); MEMTOT+=MEMF;

    for (i=0; i < NLCPAR_LOCAL ; i++ ) 
      { TABLEVAR->SIM_FITPAR[i] = (float *) malloc(MEMF); MEMTOT+=MEMF; }
	  
    if ( INPUTS.ISMODEL_LCFIT_SALT2 ) {
      TABLEVAR->SIM_ALPHA        = (float *) malloc(MEMF); MEMTOT+=MEMF;
      TABLEVAR->SIM_BETA         = (float *) malloc(MEMF); MEMTOT+=MEMF;
      TABLEVAR->SIM_X0           = (float *) malloc(MEMF); MEMTOT+=MEMF;
    }
    TABLEVAR->SIM_GAMMADM      = (float *) malloc(MEMF); MEMTOT+=MEMF;
    TABLEVAR->SIM_AV           = (float *) malloc(MEMF); MEMTOT+=MEMF;

    if ( IS_DATA ) {
      TABLEVAR->mumodel       = (float *) malloc(MEMF); MEMTOT+=MEMF;
    }

    f_MEMTOT = (float)(MEMTOT)/1.0E6;
    return(f_MEMTOT);
  }
  else {
    // free memory
    for(i=0; i<LEN_MALLOC; i++ ) { free(TABLEVAR->name[i]); }
    free(TABLEVAR->name);

    if ( USE_FIELD ) {
      for(i=0; i<LEN_MALLOC; i++ ) { free(TABLEVAR->field[i]) ; }
      free(TABLEVAR->field);
    }

    for (i=0; i < NLCPAR_LOCAL; i++ ) {
      free(TABLEVAR->fitpar[i]);
      free(TABLEVAR->fitpar_err[i]);
    }

    
    if ( IDEAL ) {
      for (i=0; i < NLCPAR_LOCAL ; i++ ) 
	{ free(TABLEVAR->fitpar_ideal[i]); }
      free(TABLEVAR->x0_ideal);
    }

    if ( INPUTS.ISMODEL_LCFIT_SALT2 ) {
      free(TABLEVAR->x0);
      free(TABLEVAR->x0err);
      free(TABLEVAR->COV_x0x1);
      free(TABLEVAR->COV_x0c);
      free(TABLEVAR->COV_x1c);
      free(TABLEVAR->warnCov);
    }
    else if ( INPUTS.ISMODEL_LCFIT_BAYESN ) {

    }

    free(TABLEVAR->zhd);      free(TABLEVAR->zhderr);
    free(TABLEVAR->zcmb);     free(TABLEVAR->zcmberr);
    free(TABLEVAR->zhel);     free(TABLEVAR->zhelerr);
    free(TABLEVAR->vpec);     free(TABLEVAR->vpecerr);
    free(TABLEVAR->zmuerr);
    free(TABLEVAR->snrmax);

    if ( INPUTS.zspec_errmax_idsample > 0.0 ) 
      { free(TABLEVAR->zprior); free(TABLEVAR->zpriorerr); }
    
    free(TABLEVAR->IDSURVEY);
    free(TABLEVAR->IDFIELD);
    free(TABLEVAR->IDSAMPLE);
    free(TABLEVAR->SNTYPE);
    free(TABLEVAR->OPT_PHOTOZ);
    free(TABLEVAR->IS_PHOTOZ);
    free(TABLEVAR->IZBIN);
    free(TABLEVAR->CUTMASK);

    NCUTWIN = INPUTS.SELECT_CUTWIN.NVAR ;
    
    for(i=0; i < NCUTWIN; i++ ) {
      bool RDFLAG;
      RDFLAG = INPUTS.SELECT_CUTWIN.L_RDFLAG_LIST[i];     
      if ( RDFLAG ) { free(TABLEVAR->CUTVAL[i]); }
    }

    free(TABLEVAR->SIM_TEMPLATE_INDEX);
    free(TABLEVAR->SIM_ZCMB);
    free(TABLEVAR->SIM_VPEC);
    free(TABLEVAR->SIM_MU);
    free(TABLEVAR->SIM_MUz);
    for (i=0; i < NLCPAR_LOCAL ; i++ )  { free(TABLEVAR->SIM_FITPAR[i]); }
	  
    if ( INPUTS.ISMODEL_LCFIT_SALT2 ) {
      free(TABLEVAR->SIM_ALPHA);
      free(TABLEVAR->SIM_BETA);
      free(TABLEVAR->SIM_X0);
    }
    free(TABLEVAR->SIM_GAMMADM);
    free(TABLEVAR->SIM_AV);
    free(TABLEVAR->SIM_WGT_POPULATION);

    if ( REQUIRE_pIa ) { free(TABLEVAR->pIa);  }
    free(TABLEVAR->IS_SPEC_CONFIRMED);

    if ( IS_DATA ) {
      free(TABLEVAR->mumodel);
    }

    return(0.0);
  }

  // - - - - -
  return(0.0) ;

} // end malloc_TABLEVAR


// ***************************************************
int malloc_TABLEVAR_HOST(int LEN_MALLOC, TABLEVAR_DEF *TABLEVAR, 
			   char *VARNAME) {

  int MEMF    = LEN_MALLOC  * sizeof(float);
  int MEMTOT  = 0 ;
  if ( strcmp(VARNAME_LOGMASS,VARNAME)== 0 )  {
    TABLEVAR->host_logmass = (float*) malloc(MEMF);
    MEMTOT += MEMF;
  }
  else if ( strcmp(VARNAME_LOGSFR,VARNAME)== 0 ) {
    TABLEVAR->host_logsfr = (float*) malloc(MEMF);
    MEMTOT += MEMF;
  }
  else if ( strcmp(VARNAME_LOGsSFR,VARNAME)== 0 ) {
    TABLEVAR->host_logssfr = (float*) malloc(MEMF);
    MEMTOT += MEMF;
  }
  else if ( strcmp(VARNAME_COLOR,VARNAME)== 0 ) {
    TABLEVAR->host_color = (float*) malloc(MEMF);
    MEMTOT += MEMF;
  }

  return MEMTOT ;

} // end malloc_TABLEVAR_HOST

// *************************************************
int SNTABLE_READPREP_HOST(char *VARNAME, int ISTART, int LEN, 
			  TABLEVAR_DEF *TABLEVAR) {

  // Created Mar 7 2022
  // Call SNTABLE_READPREP_VARDEF for appropriate TABLEVAR pointer
  // to host variable based on input VARNAME.
  //
  // Inputs:
  //   *VARNAME   name of host variable in FITRES file
  //   ISTART     start index for TABLEVAR array
  //   LEN        length of TABLEVAR array
  //   TABLEVAR   structure with host_xxx arrays.

  int  ivar = -9, VBOSE = 1;
  char varCast[80];
  char fnam[] = "SNTABLE_READPREP_HOST";  (void)fnam;
  
  // ----------- BEGIN ------------

  sprintf(varCast,"%s:F", VARNAME);

  if ( strcmp(VARNAME,VARNAME_LOGMASS) == 0 ) {
      ivar = SNTABLE_READPREP_VARDEF(varCast, &TABLEVAR->host_logmass[ISTART], 
				     LEN, VBOSE);
  }
  else if ( strcmp(VARNAME,VARNAME_LOGSFR) == 0 ) {
      ivar = SNTABLE_READPREP_VARDEF(varCast, &TABLEVAR->host_logsfr[ISTART], 
				     LEN, VBOSE);
  }
  else if ( strcmp(VARNAME,VARNAME_LOGsSFR) == 0 ) {
      ivar = SNTABLE_READPREP_VARDEF(varCast, &TABLEVAR->host_logssfr[ISTART], 
				     LEN, VBOSE);
  }
  else if ( strcmp(VARNAME,VARNAME_COLOR) == 0 ) {
      ivar = SNTABLE_READPREP_VARDEF(varCast, &TABLEVAR->host_color[ISTART], 
				     LEN, VBOSE);
  }

  return ivar ;
} // end SNTABLE_READPREP_HOST


// ***************************************************
int malloc_TABLEVAR_CUTVAL(int LEN_MALLOC, int icut,
			     TABLEVAR_DEF *TABLEVAR ) {

  // Oct 29 2020: make substitution if CUTNAME = "varname_pIa"
  // Jan 12 2026: init CUTVAL[icut][i] = CUTVAL_NONE after malloc

  int MEMTOT = 0;
  int MEMF   = LEN_MALLOC * sizeof(float);
  int debug_malloc = INPUTS.debug_malloc ;
  bool RDFLAG = false;
  char *CUTNAME; 
  char *varname_pIa = INPUTS.varname_pIa ;
  char fnam[] = "malloc_TABLEVAR_CUTVAL" ;

  // --------------- BEGIN -----------------

  CUTNAME = INPUTS.SELECT_CUTWIN.NAME_LIST[icut] ;
  
  if ( strcmp(CUTNAME,"x0") == 0 )
    { TABLEVAR->CUTVAL[icut] = TABLEVAR->x0; }

  else if ( strcmp(CUTNAME,"x1") == 0 )
    { TABLEVAR->CUTVAL[icut] = TABLEVAR->fitpar[INDEX_s]; }
  else if ( strcmp(CUTNAME,"x1ERR") == 0 )
    { TABLEVAR->CUTVAL[icut] = TABLEVAR->fitpar_err[INDEX_s]; }

  else if ( strcmp(CUTNAME,"c") == 0 )
    { TABLEVAR->CUTVAL[icut] = TABLEVAR->fitpar[INDEX_c]; }
  else if ( strcmp(CUTNAME,"cERR") == 0 )
    { TABLEVAR->CUTVAL[icut] = TABLEVAR->fitpar_err[INDEX_c]; }

  else if ( strcmp(CUTNAME,"z") == 0 )
    { TABLEVAR->CUTVAL[icut] = TABLEVAR->zhd; }
  else if ( strcmp(CUTNAME,"zhd") == 0 )
    { TABLEVAR->CUTVAL[icut] = TABLEVAR->zhd; }
  else if ( strcmp(CUTNAME,"zERR") == 0 )
    { TABLEVAR->CUTVAL[icut] = TABLEVAR->zhderr; }

  else if ( strcmp(CUTNAME,varname_pIa) == 0 )
    { TABLEVAR->CUTVAL[icut] = TABLEVAR->pIa; }

  else if ( strcmp(CUTNAME,"varname_pIa") == 0 )  {  // Oct 29 2020
    TABLEVAR->CUTVAL[icut] = TABLEVAR->pIa; 
    TABLEVAR->ICUTWIN_VARNAME_PIA = icut;  
    sprintf(CUTNAME, "%s", varname_pIa) ;
  }

  // IDSURVEY, IDSAMPLE, SNTYPE are different because they are lists

  else {
    print_debug_malloc(+1*debug_malloc,fnam);
    RDFLAG = true;
    TABLEVAR->CUTVAL[icut] = (float*)malloc(MEMF);  MEMTOT += MEMF ; 

    int i;
    for(i=0; i < LEN_MALLOC; i++ ) { TABLEVAR->CUTVAL[icut][i] = CUTVAL_NONE; }

    if ( strcmp(CUTNAME,INPUTS.varname_gamma) == 0 ) 
      { TABLEVAR->ICUTWIN_GAMMA = icut;  }

  }

  INPUTS.SELECT_CUTWIN.L_RDFLAG_LIST[icut] = RDFLAG ;
 
  return(MEMTOT) ;

} // end malloc_TABLEVAR_CUTVAL

// ***************************************************
float malloc_FITPARBIAS_ALPHABETA(int opt, int LEN_MALLOC,
				  FITPARBIAS_DEF *****FITPARBIAS ) {

  // Created Jun 6 2019
  // Malloc 3D FITPARBIAS[LEN_MALLOC][MXa][MXb][MXg]
  // opt > 0 --> malloc
  // opt < 0 --> free
  //
  // Function returns memory allocated, in Mbytes.
  // 
  int ia, ib, isn;
  int MEML  = sizeof(FITPARBIAS_DEF***) * LEN_MALLOC ; 
  int MEMa  = sizeof(FITPARBIAS_DEF**)  * MXa ;
  int MEMb  = sizeof(FITPARBIAS_DEF*)   * MXb ;
  int MEMg  = sizeof(FITPARBIAS_DEF )   * MXg ;
  long long MEMTOT = 0 ;
  float f_MEMTOT;
  int debug_malloc = INPUTS.debug_malloc ;
  char fnam[] = "malloc_FITPARBIAS_ALPHABETA" ;
  // ----------- BEGIN ----------

  print_debug_malloc(opt*debug_malloc,fnam);

  if ( opt > 0 ) {

    *FITPARBIAS = (FITPARBIAS_DEF****) malloc(MEML) ; MEMTOT+=MEML;
    for(isn=0; isn<LEN_MALLOC; isn++ ) {
      (*FITPARBIAS)[isn] = (FITPARBIAS_DEF***) malloc(MEMa) ; MEMTOT+=MEMa;
      for(ia=0; ia<MXa; ia++ ) {
	(*FITPARBIAS)[isn][ia] = (FITPARBIAS_DEF**)malloc(MEMb); MEMTOT+=MEMb;
	for(ib=0; ib<MXb; ib++ ) {
	  (*FITPARBIAS)[isn][ia][ib] = (FITPARBIAS_DEF*) malloc(MEMg);
	  MEMTOT+=MEMg;
	}
      }
    }

    f_MEMTOT = (float)(MEMTOT)/1.0E6;
    return(f_MEMTOT);
  } 
  else {  
    for(isn=0; isn<LEN_MALLOC; isn++ ) {
      for(ia=0; ia<MXa; ia++ ) {	
	for(ib=0; ib<MXb; ib++ ) {
	  free((*FITPARBIAS)[isn][ia][ib]);  
	}
	free((*FITPARBIAS)[isn][ia]);  
      }
      free( (*FITPARBIAS)[isn]);
    }
    free( (*FITPARBIAS) );
  }

  return(0.0) ;

} // end malloc_FITPARBIAS_ALPHABETA



// ***********************************************
void SNTABLE_READPREP_TABLEVAR(int IFILE, int ISTART, int LEN, 
			       TABLEVAR_DEF *TABLEVAR) {

  // Created Jun 4 2019
  // prepare reading TABLEVAR arrays.
  // EVENT_TYPE specifies DATA,BIASCOR, or CCPRIOR,
  // but most of this function is independent of EVENT_TYPE.
  //
  // Inputs:
  //   IFILE      : file index 
  //   EVENT_TYPE : specifies DATA, BIASCOR, or CCPRIOR
  //   ISTART     : start index to store data
  //   LEN        : size of array to read
  //   TABLEVAR   : structure with arrays to initialize
  //
  //  May  8 2020: add IFILE argument.
  //  May 20 2020: check NFIELD
  //  Jul 06 2020: check SUBPROCESS GENPDF-variables
  //  Dec 11 2020: read zhel and zhelerr
  //  Jan 28 2021: read peakmjd for duplicate check (data only)
  //  Jun 16 2021: read explicit logmass rather than thru CUTWIN
  //  Mar 02 2022: read zPRIOR[ERR]
  //  Jul 11 2023: modify to work with BAYESN instead of SALT2 fit pars
  //
  //  May 08 2024:
  //    + accept MU_LCFIT and MUERR_LCFIT (from BayeSN)
  //    + minor refac to use OPTMASK_VBOSE and OPTMASK_WARN, and to abort
  //      if rewquired variables are missing.
  //
  //
  int  EVENT_TYPE   = TABLEVAR->EVENT_TYPE;
  bool IS_DATA      = ( EVENT_TYPE == EVENT_TYPE_DATA);
  bool IS_BIASCOR   = ( EVENT_TYPE == EVENT_TYPE_BIASCOR);
  //  bool IS_CCPRIOR   = ( EVENT_TYPE == EVENT_TYPE_CCPRIOR);
  bool REQUIRE_pIa  = TABLEVAR->REQUIRE_pIa ;
  char *varname_pIa = INPUTS.varname_pIa ;

  int OPTMASK_VBOSE = 1;   // 1=verbose
  int OPTMASK_WARN  = 1+4; // 1=verbose; 4=give warning if missing
  
  bool FIRSTFILE = ( ISTART == 0 ) ;
  bool USE_FIELD = true;
  bool IDEAL          = ( INPUTS.opt_biasCor & MASK_BIASCOR_COVINT ) ;
  int  icut, ivar, ivar2, irow, id, NVAR_REQ_MISS=0, NCUTWIN=0, NPARSHIFT=0 ;
  bool L_RDFLAG, L_BCORONLY, L_CCONLY ;
  bool L_SURVEY, L_IDSAMPLE, REQUIRE;
  char vartmp[2*MXCHAR_VARNAME], *cutname, str_z[MXCHAR_VARNAME]; 
  char str_zerr[MXCHAR_VARNAME]; 

  char fnam[] = "SNTABLE_READPREP_TABLEVAR" ;

  // ----------- BEGIN -------------

  NCUTWIN   = INPUTS.SELECT_CUTWIN.NVAR;
  NPARSHIFT = INPUTS.SELECT_PARSHIFT.NVAR; 
  
  // init flags on first file
  if ( FIRSTFILE ) {
    TABLEVAR->NSN_ALL           = 0;
    TABLEVAR->NSN_REJECT        = 0;
    TABLEVAR->NSN_PASSCUTS      = 0;
    TABLEVAR->NCONTAM_PASSCUTS  = 0;
    TABLEVAR->NSN_SPECIA        = 0;
    TABLEVAR->NSN_REJECT        = 0;
    TABLEVAR->IS_SIM            = false ;
    TABLEVAR->IS_DATA           = false ;
    TABLEVAR->IVAR_VPEC         = -9 ;
    TABLEVAR->IVAR_SIM_VPEC     = -9 ;
    TABLEVAR->IVAR_OPT_PHOTOZ   = -9 ;
    TABLEVAR->IVAR_SNTYPE       = -9 ;
    TABLEVAR->IVAR_SIM_GAMMADM  = -9 ;
    TABLEVAR->IVAR_ZPRIOR       = -9 ;

    for(icut=0; icut < MXCUTBIT; icut++ ) 
      { TABLEVAR->NSN_CUTBIT[icut] = 0 ; }    

    for(icut=0; icut < NCUTWIN; icut++ ) 
      { TABLEVAR->DOFLAG_CUTWIN[icut]   = 0 ; }

    for(ivar=0; ivar < NPARSHIFT; ivar++ ) 
      { TABLEVAR->DOFLAG_PARSHIFT[ivar] = 0 ; }
      
    for(id=0; id<MXIDSURVEY; id++ ) {
      TABLEVAR->NSN_PER_SURVEY[id]  = 0 ; 
      TABLEVAR->zMIN_PER_SURVEY[id] = +999.0 ; 
      TABLEVAR->zMAX_PER_SURVEY[id] = -999.0 ; 
    }    

  }

  // initialize a few arrays
  for(irow=ISTART; irow < ISTART+LEN; irow++ ) {
    if ( USE_FIELD ) { TABLEVAR->field[irow][0] = 0 ; }
    TABLEVAR->IDSURVEY[irow]   = -9 ;
    TABLEVAR->IDFIELD[irow]    = -9 ;
    TABLEVAR->IDSAMPLE[irow]   = -9 ;
    TABLEVAR->NUPD_SORT_IDSAMPLE[irow] = 0 ;
    TABLEVAR->CUTMASK[irow]    =  0 ;
    TABLEVAR->OPT_PHOTOZ[irow] =  0 ;
    TABLEVAR->IS_PHOTOZ[irow]          =  false ;
    TABLEVAR->SNTYPE[irow]     = -9 ;

    TABLEVAR->vpec[irow]       =  0.0 ;
    TABLEVAR->vpecerr[irow]    =  0.0 ;
    TABLEVAR->zhd[irow]        = -9.0 ;
    TABLEVAR->zhderr[irow]     = -9.0 ;
    TABLEVAR->zmuerr[irow]     = -9.0 ;
    TABLEVAR->zcmb[irow]       = -9.0 ;
    TABLEVAR->zcmberr[irow]    = -9.0 ;
    TABLEVAR->zhel[irow]       = -9.0 ;
    TABLEVAR->zhelerr[irow]    = -9.0 ;
    TABLEVAR->host_logmass[irow] = -9.0 ;
    TABLEVAR->snrmax[irow]     =  0.0 ;
    
    if ( INPUTS.zspec_errmax_idsample > 0.0 ) 
      { TABLEVAR->zprior[irow]  = TABLEVAR->zpriorerr[irow]  = -9.0 ; }

    TABLEVAR->SIM_WGT_POPULATION[irow]  =  1.0 ;
    TABLEVAR->SIM_TEMPLATE_INDEX[irow]  = -9 ;
    TABLEVAR->SIM_AV[irow]           =  0.0 ;
    TABLEVAR->SIM_GAMMADM[irow]      =  0.0 ; // allow missing gammadm
    TABLEVAR->SIM_MU[irow]           = -9.0 ;
    TABLEVAR->SIM_MUz[irow]          = -9.0 ;
    TABLEVAR->SIM_ZCMB[irow]         = -9.0 ;
    TABLEVAR->SIM_VPEC[irow]         =  0.0 ;

    TABLEVAR->SIM_FITPAR[0][irow]    = -9.0 ;
    TABLEVAR->SIM_FITPAR[1][irow]    = -9.0 ;
    TABLEVAR->SIM_FITPAR[2][irow]    = -9.0 ;  
      
    if ( INPUTS.ISMODEL_LCFIT_SALT2 ) {
      TABLEVAR->warnCov[irow]          =  false ;
      TABLEVAR->SIM_X0[irow]           = -9.0 ;
      TABLEVAR->SIM_ALPHA[irow]        = -9.0 ;
      TABLEVAR->SIM_BETA[irow]         = -9.0 ;
    }
    else if ( INPUTS.ISMODEL_LCFIT_BAYESN ) {
      // ??
    }

  } // end irow loop


  // - - - - - - - - prep strings - - - - - - - 
  sprintf(vartmp, "CID:C*%d  CCID:C*%d  GALID:C*%d", 
	  MXCHAR_CCID, MXCHAR_CCID, MXCHAR_CCID);
 
  ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->name[ISTART], 
				 LEN, OPTMASK_WARN) ;
  if ( ivar < 0 ) { NVAR_REQ_MISS++; } 

  if ( USE_FIELD ) {
    // need better check on whether field is required (Nov 2024)
    sprintf(vartmp, "FIELD:C*%d", MXCHAR_CCID ); 
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->field[ISTART], 
				   LEN, OPTMASK_WARN ) ;
  }

  sprintf(vartmp,"IDSURVEY:S" ); // S -> short int
  ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->IDSURVEY[ISTART], 
				 LEN, OPTMASK_WARN );

  sprintf(vartmp,"OPT_PHOTOZ:S" );
  ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->OPT_PHOTOZ[ISTART],
				 LEN, OPTMASK_VBOSE);
  TABLEVAR->IVAR_OPT_PHOTOZ = ivar;

  sprintf(vartmp,"TYPE:S" );
  ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->SNTYPE[ISTART],
				 LEN, OPTMASK_VBOSE );
  TABLEVAR->IVAR_SNTYPE = ivar;


  // readshift and peculiar velocity
  str_z[0] = str_zerr[0] = 0 ;
  get_zString(str_z,str_zerr,"F");
  ivar = SNTABLE_READPREP_VARDEF(str_z, &TABLEVAR->zhd[ISTART], 
			  LEN, OPTMASK_WARN );
  if ( ivar < 0 ) { NVAR_REQ_MISS++; }
  
  ivar = SNTABLE_READPREP_VARDEF(str_zerr, &TABLEVAR->zhderr[ISTART], 
			  LEN, OPTMASK_WARN );
  if ( ivar < 0 ) { NVAR_REQ_MISS++; }
  
  sprintf(vartmp,"zCMB:F"); 
  SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->zcmb[ISTART], 
			  LEN, OPTMASK_VBOSE);
  sprintf(vartmp,"zCMBERR:F"); 
  SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->zcmberr[ISTART], 
			  LEN, OPTMASK_VBOSE);

  sprintf(vartmp,"zHEL:F");   // Dec 11 2020
  SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->zhel[ISTART], 
			  LEN, OPTMASK_VBOSE);
  sprintf(vartmp,"zHELERR:F"); 
  SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->zhelerr[ISTART], 
			  LEN, OPTMASK_VBOSE);

  if ( INPUTS.zspec_errmax_idsample > 0.0 ) {
    sprintf(vartmp,"zPRIOR:F"); 
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->zprior[ISTART], 
				   LEN, OPTMASK_VBOSE);
    sprintf(vartmp,"zPRIORERR:F"); 
    ivar2 = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->zpriorerr[ISTART], 
				    LEN, OPTMASK_VBOSE);
    if ( ivar > 0 && ivar2>0 ) { TABLEVAR->IVAR_ZPRIOR = ivar; }
  }

  sprintf(vartmp,"VPEC:F" );
  ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->vpec[ISTART], 
				 LEN, OPTMASK_VBOSE);
  sprintf(vartmp,"VPEC_ERR:F VPECERR:F" );
  ivar2 = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->vpecerr[ISTART], 
				  LEN, OPTMASK_VBOSE);
  if ( ivar>0 && ivar2 > 0 ) { TABLEVAR->IVAR_VPEC = ivar; }

  sprintf(vartmp,"SNRMAX:F  SNRMAX1:F" );
  SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->snrmax[ISTART],  
			  LEN, OPTMASK_VBOSE );


  // - - - - - - - - - - LC fit params - - - - - - - - - - 


  if ( INPUTS.ISMODEL_LCFIT_SALT2 ) {
    sprintf(vartmp,"x0:F" );
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->x0[ISTART], 
				   LEN, OPTMASK_WARN );
    if ( ivar < 0 ) { NVAR_REQ_MISS++; }
    
    sprintf(vartmp,"x0ERR:F" );
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->x0err[ISTART], 
				   LEN, OPTMASK_WARN );
    if ( ivar < 0 ) { NVAR_REQ_MISS++; }
    
    sprintf(vartmp,"x1:F" );
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->fitpar[INDEX_s][ISTART], 
				   LEN, OPTMASK_WARN );
    if ( ivar < 0 ) { NVAR_REQ_MISS++; }
    
    sprintf(vartmp,"x1ERR:F" );
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->fitpar_err[INDEX_s][ISTART], 
				   LEN, OPTMASK_WARN );
    if ( ivar < 0 ) { NVAR_REQ_MISS++; }
    
    sprintf(vartmp,"c:F" );
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->fitpar[INDEX_c][ISTART], 
				   LEN, OPTMASK_WARN );
    if ( ivar < 0 ) { NVAR_REQ_MISS++; }
    
    sprintf(vartmp,"cERR:F" );
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->fitpar_err[INDEX_c][ISTART], 
				   LEN, OPTMASK_WARN );
    if ( ivar < 0 ) { NVAR_REQ_MISS++; }
    
    sprintf(vartmp,"COVx0x1:F COV_x1_x0:F");
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->COV_x0x1[ISTART],  
				   LEN, OPTMASK_VBOSE);

    sprintf(vartmp,"COVx0c:F COV_c_x0:F");
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->COV_x0c[ISTART],
				   LEN, OPTMASK_VBOSE);

    sprintf(vartmp,"COVx1c:F COV_x1_c:F");
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->COV_x1c[ISTART], 
				   LEN, OPTMASK_VBOSE );

  }
  else if ( INPUTS.ISMODEL_LCFIT_BAYESN ) {
    
    sprintf(vartmp,"DLMAG:F  MU_LCFIT:F");
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->fitpar[INDEX_d][ISTART], 
				   LEN, OPTMASK_WARN );
    if ( ivar < 0 ) { NVAR_REQ_MISS++ ; }    
    
    sprintf(vartmp,"DLMAGERR:F  MUERR_LCFIT:F");
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->fitpar_err[INDEX_d][ISTART], 
				   LEN, OPTMASK_WARN );
    if ( ivar < 0 ) { NVAR_REQ_MISS++ ; }    
    
    sprintf(vartmp,"THETA:F THETA1:F" ); 
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->fitpar[INDEX_s][ISTART],
                                   LEN, OPTMASK_WARN);
    if ( ivar < 0 ) { NVAR_REQ_MISS++ ; }
    
    sprintf(vartmp,"THETAERR:F THETA1ERR:F" );
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->fitpar_err[INDEX_s][ISTART],
                                   LEN, OPTMASK_WARN);
    if ( ivar < 0 ) { NVAR_REQ_MISS++ ; }
    
    sprintf(vartmp,"AV:F " );
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->fitpar[INDEX_c][ISTART],
                                   LEN, OPTMASK_WARN);
    if ( ivar < 0 ) { NVAR_REQ_MISS++ ; }    
    
    sprintf(vartmp,"AVERR:F" );
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->fitpar_err[INDEX_c][ISTART],
                                   LEN, OPTMASK_VBOSE);
    if ( ivar < 0 ) { NVAR_REQ_MISS++ ; }    
    
  }

  // - - - - - - 
  // read pIa variable only if needed.
  if ( REQUIRE_pIa ) {
    sprintf(vartmp,"%s:F", varname_pIa);
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->pIa[ISTART], 
				   LEN, OPTMASK_WARN );
    if ( ivar < 0 && !IS_BIASCOR ) { NVAR_REQ_MISS++ ; }
    
    TABLEVAR->IVAR_pIa[IFILE] = ivar; // map valid ivar with each file
  }
  else {
    TABLEVAR->IVAR_pIa[IFILE] = -9; // flag that pIa is not read
  }

  char *varname_gamma = INPUTS.varname_gamma ;
  if ( strlen(varname_gamma) > 0 ) {
    sprintf(vartmp,"%s:F", varname_gamma);
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->host_logmass[ISTART],
                                   LEN, OPTMASK_VBOSE );
  }
  
  if ( IS_DATA ) { // Jan 28 2021
      sprintf(vartmp,"PKMJD:F  PEAKMJD:F" ) ;
      ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->peakmjd[ISTART], 
				     LEN, OPTMASK_WARN );
  }

  // - - - - - - -
  //read CUTWIN variables 
  for(icut=0; icut < NCUTWIN; icut++ ) {

    cutname    = INPUTS.SELECT_CUTWIN.NAME_LIST[icut];
    L_RDFLAG   = INPUTS.SELECT_CUTWIN.L_RDFLAG_LIST[icut] ;     // read column (not already read)
    L_BCORONLY = INPUTS.SELECT_CUTWIN.L_BIASCORONLY_LIST[icut] ;
    L_CCONLY   = INPUTS.SELECT_CUTWIN.L_CCPRIORONLY_LIST[icut] ;

    L_SURVEY   = INPUTS.SELECT_CUTWIN.NIDSURVEY[icut] > 0; // survey-dependent cut
    L_IDSAMPLE = INPUTS.SELECT_CUTWIN.NIDSAMPLE[icut] > 0; // idsample-dependent cut

    // June 2 2025: if reading SIM_XXX variable for biasCor cut (e.g. SIM_ZFLAG), skip for data
    if ( IS_DATA && L_BCORONLY && strstr(cutname,"SIM_")!= NULL )  {  
      printf("\t Skip reading %s for DATA ; this CUTWIN variable is for BiasCor only\n", cutname);
      fflush(stdout);  
      continue; 
    }

    // Sep 04 2025: if reading SIM_XXX variable for CCprior cut (e.g. SIM_ZFLAG), skip for data
    if ( IS_DATA && L_CCONLY && strstr(cutname,"SIM_")!= NULL )  {  
      printf("\t Skip reading %s for DATA ; this CUTWIN variable is for CCprior only\n", cutname);
      fflush(stdout);  
      continue; 
    }

    sprintf(vartmp, "%s:F", cutname );
    if ( strcmp(cutname,"IDSURVEY")==0 ) {sprintf(vartmp,"%s:S",cutname );}

    // skip SIM_XXX variables
    if ( !usesim_CUTWIN(vartmp)  ) { continue ; }

    if ( L_RDFLAG ) {
      ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->CUTVAL[icut][ISTART], 
				     LEN, OPTMASK_WARN );

      REQUIRE = !(L_SURVEY || L_IDSAMPLE);          // Jan 12 2026
      if ( REQUIRE && ivar < 0 ) { NVAR_REQ_MISS++ ; }
    }
    else {
      ivar = IVAR_READTABLE_POINTER(cutname) ;   // May 8 2020 
    }


    TABLEVAR->DOFLAG_CUTWIN[icut] =
      set_DOFLAG_SELECT_VAR(ivar, icut, IS_DATA,
			    &INPUTS.SELECT_CUTWIN) ;

  } // end icut


  
  // - - - - - - - - SIM_XXX - - - - - - - - - -
  sprintf(vartmp,"SIM_NONIA_INDEX:S SIM_TEMPLATE_INDEX:S" );
  ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->SIM_TEMPLATE_INDEX[ISTART], 
				 LEN, OPTMASK_VBOSE );
  if ( IS_DATA && INPUTS.force_realdata ) { ivar = -9; } // Jun 17 2021

  FOUNDKEY_SIM=0;

  if ( ivar >=0 ) 
    { TABLEVAR->IS_SIM = true ;   FOUNDKEY_SIM=1; }
  else
    { TABLEVAR->IS_DATA = true;   goto CHECK_SUBPROCESS ; }


  // --------------------------------------
  // here and below is for simulated data 
  // ---------------------------------------

  // note that IS_DATA refers to datafile= argument, and can be
  // real data or simulated data. ISDATA_REAL is false for sim data.
  if ( IS_DATA ) { 
    ISDATA_REAL = 0 ;   // not real data -> sim data
    // if the 64 blind-sim bit isn't set by xuser, set blindFlag=0
    if ( (INPUTS.blindFlag & BLINDMASK_SIM)==0 ) { INPUTS.blindFlag=0; }
  }
 
  sprintf(vartmp,"SIM_WGT_POP:F" );
  SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->SIM_WGT_POPULATION[ISTART], 
			  LEN, OPTMASK_VBOSE);

  if ( INPUTS.ISMODEL_LCFIT_SALT2 ) {
      
    sprintf(vartmp,"SIMx0:F SIM_x0:F" );
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->SIM_X0[ISTART], 
				   LEN, OPTMASK_WARN );
    if ( IS_BIASCOR && ivar < 0 ) { NVAR_REQ_MISS++ ; }
    
    sprintf(vartmp,"SIMmB:F SIM_mB:F" );
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->SIM_FITPAR[INDEX_d][ISTART], 
			    LEN, OPTMASK_WARN );
    if ( IS_BIASCOR && ivar < 0 ) { NVAR_REQ_MISS++ ; }
    
    sprintf(vartmp,"SIMx1:F SIM_x1:F SIM_SALT2x1:F" );
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->SIM_FITPAR[INDEX_s][ISTART], 
			    LEN, OPTMASK_WARN );
    if ( IS_BIASCOR && ivar < 0 ) { NVAR_REQ_MISS++ ; }
    
    sprintf(vartmp,"SIMc:F SIM_c:F SIM_SALT2c:F" );
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->SIM_FITPAR[INDEX_c][ISTART], 
				   LEN, OPTMASK_WARN );
    if ( IS_BIASCOR && ivar < 0 ) { NVAR_REQ_MISS++ ; }
    
    /// Read SIM_AV as an optional/additional c parameter
    sprintf(vartmp,"SIM_AV:F" );
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->SIM_AV[ISTART],
                          LEN, OPTMASK_VBOSE);
    
    sprintf(vartmp,"SIM_alpha:F SIMalpha:F" ) ;
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->SIM_ALPHA[ISTART],
				 LEN, OPTMASK_WARN );
    if ( IS_BIASCOR && ivar < 0 ) { NVAR_REQ_MISS++ ; }
    
    sprintf(vartmp,"SIM_beta:F  SIMbeta:F" ) ;
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->SIM_BETA[ISTART],
				 LEN, OPTMASK_WARN );
    if ( IS_BIASCOR && ivar < 0 ) { NVAR_REQ_MISS++ ; }
    
  }
  else if ( INPUTS.ISMODEL_LCFIT_BAYESN ) {
    
    sprintf(vartmp,"SIM_THETA:F SIM_THETA1:F " );
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->SIM_FITPAR[INDEX_s][ISTART],
                            LEN, OPTMASK_WARN );
    if ( IS_BIASCOR && ivar < 0 ) { NVAR_REQ_MISS++ ; }
    
    // Read SIM_AV as a color parameter analogous to SALT2 c
    sprintf(vartmp,"SIM_AV:F" );
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->SIM_FITPAR[INDEX_c][ISTART],
                          LEN, OPTMASK_WARN);
    if ( IS_BIASCOR && ivar < 0 ) { NVAR_REQ_MISS++ ; }

    // Read true distance modulus
    sprintf(vartmp,"SIM_DLMAG:F" );
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->SIM_FITPAR[INDEX_d][ISTART],
                          LEN, OPTMASK_WARN);
    if ( IS_BIASCOR && ivar < 0 ) { NVAR_REQ_MISS++ ; } 
    
  }   
  
  sprintf(vartmp,"SIM_gammaDM:F" ) ; 
  ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->SIM_GAMMADM[ISTART],
				 LEN, OPTMASK_VBOSE );
  TABLEVAR->IVAR_SIM_GAMMADM = ivar;
  
  // - - - - - - - - - - - - - - - - - - - 

  // true z & MU
  sprintf(vartmp,"SIM_ZCMB:F" ) ;
  ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->SIM_ZCMB[ISTART],
			  LEN, OPTMASK_WARN );
  if ( ivar < 0 ) { NVAR_REQ_MISS++ ; }
    
  sprintf(vartmp,"SIM_DLMAG:F" ) ;
  ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->SIM_MU[ISTART],
			  LEN, OPTMASK_WARN );
  if ( ivar < 0 ) { NVAR_REQ_MISS++ ; }
  
  // true VPEC (Aug 2017)
  sprintf(vartmp,"SIM_VPEC:F" ) ;
  ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->SIM_VPEC[ISTART], 
				 LEN, OPTMASK_VBOSE);
  if ( ivar > 0 ) { TABLEVAR->IVAR_SIM_VPEC = ivar ; }

  if ( IS_BIASCOR && IDEAL ) {
    sprintf(vartmp,"x0_ideal:F" );
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->x0_ideal[ISTART], 
				   LEN, OPTMASK_WARN );
    sprintf(vartmp,"x1_ideal:F" );
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->fitpar_ideal[INDEX_s][ISTART], 
				   LEN, OPTMASK_WARN );
    sprintf(vartmp,"c_ideal:F" );
    ivar = SNTABLE_READPREP_VARDEF(vartmp, &TABLEVAR->fitpar_ideal[INDEX_c][ISTART], 
				   LEN, OPTMASK_WARN );
  }

 CHECK_SUBPROCESS:
#ifdef USE_SUBPROCESS  
  if ( SUBPROCESS.USE ) { 
    SUBPROCESS_READPREP_TABLEVAR(IFILE, ISTART, LEN, TABLEVAR); 
  }
#endif


  if ( NVAR_REQ_MISS > 0 && !INPUTS.cat_only ) {
    sprintf(c1err,"%d required variables missing.", NVAR_REQ_MISS);
    sprintf(c2err,"Scroll back to see SNTABLE_READPREP_VARDEF  warnings.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }
      
  return ;

} // end  SNTABLE_READPREP_TABLEVAR


// ***********************************************
void compute_more_TABLEVAR(int ISN, TABLEVAR_DEF *TABLEVAR ) {

  // Created Jun 2019
  // After reading table and loading TABLEVAR arrays, 
  // this function defines 'more' TABLEVAR quantities;
  //  * mB, mBerr
  //  * mumodel
  //  * cov matrices
  //  * fix cov matries
  //  * set_CUTMASK
  //
  // Inputs:
  //   ISN        : SN index for TABLEVAR arrays
  //   TABLEVAR   : structure of arrays
  //
  //  Beware that TABLEVAR are float to save memory,
  //  particularly for large BIASCOR samples. But local variables
  //  and calculations are done with double.
  //
  // Aug 22 2019: set logmass to table value, or to p7
  //
  // Feb 24 2020: load TABLEVAR->fitpar[INDEX_mu][ISN]
  // Jun 27 2020: local float -> double
  // Dec 11 2020: if zhel<0, set zhel = zhd. Pass zhel to cosmodl().
  //
  // Jul 8 2023: refactor to isolate SALT2-dependent code; lots of reshuffling.
  // Nov 17 2024: store list of FIELDS for data only
  // Dec 01 2024: set IS_SPEC_CONFIRMED
  
  int EVENT_TYPE   = TABLEVAR->EVENT_TYPE;
  bool IS_DATA     = (EVENT_TYPE == EVENT_TYPE_DATA);
  bool IS_BIASCOR  = (EVENT_TYPE == EVENT_TYPE_BIASCOR);
  bool IS_SIM      = TABLEVAR->IS_SIM ; // data are sim
  bool REQUIRE_pIa = TABLEVAR->REQUIRE_pIa;

  bool IDEAL       = (INPUTS.opt_biasCor & MASK_BIASCOR_COVINT ) ;
  bool FIRST_EVENT = (ISN == 0) ;
  char *STRTYPE   = STRING_EVENT_TYPE[EVENT_TYPE];  

  bool  DO_BIASCOR_SAMPLE = (INPUTS.opt_biasCor & MASK_BIASCOR_SAMPLE);
  bool  DO_BIASCOR_MU     = (INPUTS.opt_biasCor & MASK_BIASCOR_MU );
  bool  USE_FIELDGROUP    = (INPUTS.use_fieldGroup_biasCor > 0) ;
  bool  USE_FIELDLIST     = (INPUTS.use_fieldList_biasCor  > 0) ;
  bool  ISMODEL_LCFIT_SALT2  = INPUTS.ISMODEL_LCFIT_SALT2;
  bool  ISMODEL_LCFIT_BAYESN = INPUTS.ISMODEL_LCFIT_BAYESN;

  double vpecerr_orig   = (double)TABLEVAR->vpecerr[ISN];
  if ( INPUTS.zpecerr > 1.0E-9 ) 
    { TABLEVAR->vpecerr[ISN] = INPUTS.zpecerr * LIGHT_km; } // 6.30.2020

  int  IDSURVEY    = (int)TABLEVAR->IDSURVEY[ISN];
  int  SNTYPE      = (int)TABLEVAR->SNTYPE[ISN] ; 
  char *name       =      TABLEVAR->name[ISN];
  char *field      =      TABLEVAR->field[ISN];  
  double zhd       = (double)TABLEVAR->zhd[ISN];
  double zhderr    = (double)TABLEVAR->zhderr[ISN];
  double vpec      = (double)TABLEVAR->vpec[ISN];
  double zhel      = (double)TABLEVAR->zhel[ISN];   
  double vpecerr   = (double)TABLEVAR->vpecerr[ISN];

  double SIM_X0, SIM_ZCMB,  SIM_MU, SIM_MUz=-9.0 ;
  int    SIM_TEMPLATE_INDEX = -9 ;

  double x0, x0err, x1, x1err, c, cerr, COV_x0x1, COV_x0c, COV_x1c;
  double mB, mBerr, sf, x0_ideal, mB_ideal ;
  double zpec, zpecerr, zcmb, zMIN, zMAX, zhderr_tmp ;
  double dl_hd, dl_sim, dl, dl_ratio, dmu ;
  double covmat8_fit[NLCPAR][NLCPAR], covmat8_int[NLCPAR][NLCPAR];
  double covtmp8 ;
  int   OPTMASK_COV, ISTAT_COV, i, i2, IDSAMPLE, NF;
  bool  IS_SPECZ, IS_PHOTOZ, FOUND_FIELD ;
  char  SURVEYGROUP[100], FIELDGROUP[100], STRINGOPT[40];
  char NONE[] = "NONE";
  char fnam[] =  "compute_more_TABLEVAR";

  // ----------------- BEGIN ------------------

  if ( INPUTS.cat_only ) { return; }

  if ( FIRST_EVENT ) { TABLEVAR->NCOVFIX  =  0 ;  }

  // check z-cheat option 
  if ( INPUTS.uzsim && IS_SIM == true ) { 
    TABLEVAR->zhd[ISN]     = TABLEVAR->SIM_ZCMB[ISN];
    TABLEVAR->zhderr[ISN]  = 1.0E-7;
    zhd = TABLEVAR->zhd[ISN] ;
  }

  // - - - - - -
  // Compute SIM_MUz from zHD (SIM_MU is from true SIM_zCMB)
  TABLEVAR->SIM_MUz[ISN] = -9.0 ;
  if ( !IS_DATA ) {

    SIM_ZCMB  = (double)TABLEVAR->SIM_ZCMB[ISN];
    SIM_MU    = (double)TABLEVAR->SIM_MU[ISN] ; 
    SIM_MUz   = -9.0 ;   // SIM_MU at zHD, computed below
    SIM_TEMPLATE_INDEX = TABLEVAR->SIM_TEMPLATE_INDEX[ISN];

    // beware that INPUTS.COSPAR are not always the same as SIM-COSPAR,
    // so be careful computing SIM_MU at zHD
    // zhel -> zHD ok here because cosmodl error mostly drops out in dl-ratio

    dl_hd    = cosmodl(zhd,      zhd,      INPUTS.COSPAR); // zhel not needed here
    dl_sim   = cosmodl(SIM_ZCMB, SIM_ZCMB, INPUTS.COSPAR); // idem 
    dl_ratio = dl_hd/dl_sim ;
    dmu = 5.0*log10(dl_ratio);
    SIM_MUz = SIM_MU + dmu ;
    TABLEVAR->SIM_MUz[ISN] = (float)SIM_MUz ;
  }

  // - - - - - 
  if ( ISMODEL_LCFIT_SALT2 ) {

    x0        = (double)TABLEVAR->x0[ISN];
    x0err     = (double)TABLEVAR->x0err[ISN];
    x1err     = (double)TABLEVAR->fitpar_err[INDEX_s][ISN];
    cerr      = (double)TABLEVAR->fitpar_err[INDEX_c][ISN];
    COV_x0x1  = (double)TABLEVAR->COV_x0x1[ISN];
    COV_x0c   = (double)TABLEVAR->COV_x0c[ISN];
    COV_x1c   = (double)TABLEVAR->COV_x1c[ISN];

    // convert x0 and error to mB[err]
    x0 = TABLEVAR->x0[ISN];  x0err=TABLEVAR->x0err[ISN]; 
    mB = mBerr = -9.0; sf = 0.0 ;
    if ( x0 > 0.0 ) { 
      mB = -2.5*log10f(x0); 
      sf = -2.5/(x0*LOGTEN) ;
      mBerr = fabs(x0err * sf);
    }
    TABLEVAR->fitpar[INDEX_d][ISN]     = (float)mB ;  // this mB has no offset
    TABLEVAR->fitpar_err[INDEX_d][ISN] = (float)mBerr ;

    // - - - - covariance matrix - - - - - - - -  
  
    covmat8_fit[INDEX_d][INDEX_d]  = (x0err*x0err*sf*sf) ;
    covmat8_fit[INDEX_d][INDEX_s]  = (COV_x0x1 * sf);
    covmat8_fit[INDEX_d][INDEX_c]  = (COV_x0c  * sf) ;
    covmat8_fit[INDEX_s][INDEX_s]  = (x1err * x1err) ;
    covmat8_fit[INDEX_s][INDEX_c]  = (COV_x1c) ;
    covmat8_fit[INDEX_c][INDEX_c]  = (cerr * cerr) ;

    // symmetric part of off-diagonals
    covmat8_fit[INDEX_s][INDEX_d]  = (COV_x0x1 * sf) ;
    covmat8_fit[INDEX_c][INDEX_d]  = (COV_x0c  * sf) ;
    covmat8_fit[INDEX_c][INDEX_s]  = (COV_x1c);

    OPTMASK_COV=0;
    if ( strcmp(name,INPUTS.SNID_MUCOVDUMP)==0 ) { OPTMASK_COV=4; } //dump COV
    update_covMatrix(name, OPTMASK_COV, NLCPAR, covmat8_fit, 
		     EIGMIN_COV, &ISTAT_COV ); 
    if ( ISTAT_COV != 0 ) 
      { TABLEVAR->warnCov[ISN]=true;        TABLEVAR->NCOVFIX++; }

  // transfer local covmat8 to TABLEVAR float-storage

    for(i=0; i < NLCPAR; i++ ) {
      for(i2=0; i2 < NLCPAR; i2++ ) {
	TABLEVAR->covmat_fit[ISN][i][i2] = (float)covmat8_fit[i][i2];
      }
    }

    // estimate covmat_tot = covmat_fit + covmat_intrinsic
    get_COVINT_model(-1, 0.0, covmat8_int); // just adds COV00 = sigmb^2
    for (i=0; i<NLCPAR; i++) {
      for (i2=0; i2<NLCPAR; i2++) {
	covtmp8 = covmat8_fit[i][i2] + covmat8_int[i][i2];
	TABLEVAR->covmat_tot[ISN][i][i2] = (float)covtmp8 ;
      }
    }

    if ( !IS_DATA) {  // biascor or CC prior
      SIM_X0    = (double)TABLEVAR->SIM_X0[ISN];
      mB = -9.0;
      if ( SIM_X0 > 0.0 ) { mB = -2.5*log10(SIM_X0); }
      TABLEVAR->SIM_FITPAR[INDEX_d][ISN] = (float)mB;  // no offset
    }

    
    if ( !IS_DATA  && DO_BIASCOR_MU ) { 

      // Mainly for BS21 model:
      // Prepare option to bias-correct MU instead of correcting mB,x1,c 
      // Note that true Alpha,Beta,GammaDM are used for mu_obs.
      // Beware that M0_DEFAULT may be fragile.
      double Alpha, Beta, GammaDM, mu_obs ; 
      mB      = (double)TABLEVAR->fitpar[INDEX_d][ISN] ;
      x1      = (double)TABLEVAR->fitpar[INDEX_s][ISN] ;
      c       = (double)TABLEVAR->fitpar[INDEX_c][ISN] ;
      
      Alpha   = TABLEVAR->SIM_ALPHA[ISN] ;
      Beta    = TABLEVAR->SIM_BETA[ISN] ;
      GammaDM = TABLEVAR->SIM_GAMMADM[ISN] ;
      
      mu_obs  = mB - M0_DEFAULT + Alpha*x1 - Beta*c - GammaDM ;
      TABLEVAR->fitpar[INDEX_mu][ISN]      = (float)mu_obs ; 
      TABLEVAR->SIM_FITPAR[INDEX_mu][ISN]  = (float)SIM_MUz ;      
      
    } // end DO_BIASCOR_MU if block

  } // end ISMODEL_LCFIT_SALT2

  else if ( ISMODEL_LCFIT_BAYESN ) {

    TABLEVAR->fitpar[INDEX_mu][ISN]      = (float)TABLEVAR->fitpar[INDEX_d][ISN] ;
    TABLEVAR->SIM_FITPAR[INDEX_mu][ISN]  = (float)SIM_MUz ;
      
    // zero out entire cov matrix, then set only 0,0 element
    for(i=0; i < NLCPAR; i++ ) {
      for(i2=0; i2 < NLCPAR; i2++ ) {
	TABLEVAR->covmat_fit[ISN][i][i2] = 0.0 ;
	TABLEVAR->covmat_tot[ISN][i][i2] = 0.0 ;
      }
    }

    double muerr = TABLEVAR->fitpar_err[INDEX_d][ISN];
    double sigmB = INPUTS.sigmB;
    double sqmuerr_fit = muerr*muerr; 
    TABLEVAR->covmat_fit[ISN][0][0] = sqmuerr_fit ;
    TABLEVAR->covmat_tot[ISN][0][0] = (sqmuerr_fit + sigmB*sigmB);
   
  } // end ISMODEL_LCFIT_BAYESN


  if ( IDSURVEY < 0 || IDSURVEY > MXIDSURVEY ) {
    sprintf(c1err,"Invalid IDSURVEY=%d (unsigned short) for %s SNID=%s", 
	    IDSURVEY, STRTYPE, name );
    sprintf(c2err,"Check $SNDATA_ROOT/SURVEY.DEF" );
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }


  // - - - - - - - - - - - - - - - - - -   
  // 6.29.2020: load zmuerr used for muerr += dmu/dz x zerr
  if ( INPUTS.restore_sigz ) 
    { TABLEVAR->zmuerr[ISN] = zhderr; } // legacy: full zerr
  else
    { TABLEVAR->zmuerr[ISN] = vpecerr/LIGHT_km; } // only vpec component

  // increment IDSURVEY-dependent stuff
  TABLEVAR->NSN_PER_SURVEY[IDSURVEY]++ ;
  zMIN = TABLEVAR->zMIN_PER_SURVEY[IDSURVEY] ;
  zMAX = TABLEVAR->zMAX_PER_SURVEY[IDSURVEY] ;
  if ( zhd > 0.0 ) {
    if ( zhd < zMIN ) { TABLEVAR->zMIN_PER_SURVEY[IDSURVEY] = (float)zhd; }
    if ( zhd > zMAX ) { TABLEVAR->zMAX_PER_SURVEY[IDSURVEY] = (float)zhd; }
  }

  // - - - - - - - - - - - - - 
  // make sure that zHD is positive. Skip test for user-input zVARNAME.
  if ( zhd < 0 && strlen(INPUTS.varname_z)==0 ) { 
    sprintf(c1err,"Invalid %s redshift = %f ", STRTYPE, zhd );
    sprintf(c2err,"for ISN=%d, SNID='%s' ", ISN, name );
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 	
  }

  // - - - - - - - 
  // Stuff for data only,
  if ( IS_DATA && zhd > 0 ) {

    // if user-input zpecerr > 0, subtract out original zpecerr and 
    // add user input zpecerr:
    // zhd = (1+zcmb)*(1+zpec) -1 = zcmb + zpec + zcmb*zpec
    // zcmb(1+zpec) = zhd - zpec     
    zpec       =  vpec/LIGHT_km ;
    zcmb       =  (zhd - zpec)/(1.0+zpec) ;
    zhderr_tmp = (float)zerr_adjust(zcmb, zhderr, vpecerr_orig, name);
    TABLEVAR->zhderr[ISN] = zhderr_tmp ;
    
    // xxxxxxxxxxxxx
    if ( ISN < -10 ) {
      double dmuz  = fcn_muerrz(1, zhd, zhderr );
      printf(" xxx %s: ISN=%2d z = %.3f +_ (%.3f->%.3f)  dmuz=%.3f \n",
	     fnam, ISN, zhd, zhderr, TABLEVAR->zhderr[ISN], dmuz);
    }
    // xxxxxxxxxxxxx

    if ( zhel < 0.0 ) {  // Dec 11 2020
      zhel = zhd;     // approx fix since we don't have RA,DEC to transform 
      TABLEVAR->zhel[ISN] = (float)zhel ;
    }

    // if cosmo params are fixed, then store mumodel for each event.
    if ( INPUTS.FLOAT_COSPAR == 0 ) { 
      if ( INPUTS.restore_bug_mumodel_zhel ) 
	{ dl = cosmodl_forFit(zhd,zhd,INPUTS.COSPAR); }   // orig approx zhd  = zhel
      else
	{ dl = cosmodl_forFit(zhel,zhd,INPUTS.COSPAR); }  // zhel fix, Dec 1 2023

      TABLEVAR->mumodel[ISN] = (float)(5.0*log10(dl) + 25.0);
    }



    if ( INPUTS.force_pIa >= 0.0 && REQUIRE_pIa ) 
      { TABLEVAR->pIa[ISN] = INPUTS.force_pIa; } 

    if ( INPUTS.perfect_pIa )  {
      if ( !IS_SIM ) {
	sprintf(c1err,"Cannot force_pIa=perfect for real data.");
	sprintf(c2err,"This option works only for sim data.") ;
	errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
      }
      if ( SIM_TEMPLATE_INDEX == 0 )
	{ TABLEVAR->pIa[ISN] = 1.0; } // it's a true SNIa
      else
	{ TABLEVAR->pIa[ISN] = 0.0; } // it's not SNIa
    } // end perfect_pIa


    // check option for z-dependent intrinsic COVMAT
    load_ZPOLY_COVMAT(IDSURVEY,zhd);

    // increment sparse list of fields (Nov 2024)
    // Beware of few caveats:
    //  - overlaps (e.g., X1+X2) count as distinct field.
    //  - internal IDFIELD depends on order of events, so don't
    //    compare or match IDFIELD among differnt BBC jobs.
    // This list is intended to expand nmax feature to work for fields
    // as well as survey names.
    FOUND_FIELD = false;
    NF=INFO_DATA.NFIELD_TOT;
    for (i = 0;  i < NF; i++ ) {   
      if ( strcmp(field, INFO_DATA.FIELD_LIST[i]) == 0 ) { FOUND_FIELD=true; }
    }
    if ( !FOUND_FIELD ) {
      sprintf(INFO_DATA.FIELD_LIST[NF],"%s", field);
      //printf(" xxx %s: increment idfield=%d for field=%s \n",
      //     fnam, NF, field); fflush(stdout);
      INFO_DATA.NFIELD_TOT++; 
    }
    
  } // end IS_DATA  

  // check option to force pIa = 1 for spec confirmed SNIa
  TABLEVAR->IS_SPEC_CONFIRMED[ISN] = false;
  if ( force_probcc0(SNTYPE,IDSURVEY) && REQUIRE_pIa )   {
    TABLEVAR->pIa[ISN] = 1.0 ;
    TABLEVAR->IS_SPEC_CONFIRMED[ISN] = true; // Dec 1 1024
  }
  
  // Apr 7 2026: protect against undefined logmass
  if ( TABLEVAR->host_logmass[ISN] < -990.0 ) { TABLEVAR->host_logmass[ISN] = -9.0; }

  TABLEVAR->IDFIELD[ISN] = get_IDFIELD(field); // Nov 2024
  
  IS_SPECZ  = IS_SPECZ_TABLEVAR(ISN,TABLEVAR); 
  IS_PHOTOZ = !IS_SPECZ ;
  TABLEVAR->IS_PHOTOZ[ISN] = IS_PHOTOZ;

  // Aug 16 2022: systematic zphot shift
  if ( IS_DATA && IS_PHOTOZ && INPUTS.zphot_shift != 0.0 ) 
    { TABLEVAR->zhd[ISN] += INPUTS.zphot_shift ;  }

  // - - - - - - - - - - - - - - - - - - - - - - 
  // IDSAMPLE is not ready for data yet,
  // but get it for BIASCOR and/or CCPRIOR

  if ( !IS_DATA ) {

    char *field_tmp;
    if ( USE_FIELDGROUP || USE_FIELDLIST ) 
      { field_tmp = field; }
    else
      { field_tmp = NONE ; }

    if ( DO_BIASCOR_SAMPLE) {
      match_fieldGroup (name, field_tmp,   
			FIELDGROUP, STRINGOPT);  // (O)
      match_surveyGroup(name, IDSURVEY, 
			SURVEYGROUP, STRINGOPT); // (O)

      int DUMPFLAG = 0 ; // (ISN < 10);
      IDSAMPLE = get_IDSAMPLE(IDSURVEY,IS_PHOTOZ,FIELDGROUP,SURVEYGROUP, DUMPFLAG) ;

    }
    else {
      IDSAMPLE = 0 ;   FIELDGROUP[0] = 0 ;
    }
    TABLEVAR->IDSAMPLE[ISN] = IDSAMPLE;

    // misc stuff for BIASCOR & CCPRIOR
    // increment number of events per IDSAMPLE (for biasCor)
    if ( IDSAMPLE >= 0 ) 
      { SAMPLE_BIASCOR[IDSAMPLE].NSN[EVENT_TYPE]++ ; }


    // legacy check on user zpecerr 
    if ( INPUTS.zpecerr > 1.0E-9 ) {
      zpecerr = INPUTS.zpecerr * ( 1.0 + zhd ) ;
      TABLEVAR->zhderr[ISN]= (float)sqrt(zhderr*zhderr + zpecerr*zpecerr);
    }

  }  // end not-DATA


  // - - - - - -
  if ( IS_DATA && ISN < -10 ) {
    double zmuerr = TABLEVAR->zmuerr[ISN] ;
    printf(" xxx %s: DATA ISN=%d(%s)  z=%5.3f  zmuerr=%.4f  (vpecerr=%.1f)\n",
           fnam, ISN, name, zhd, zmuerr, vpecerr );
    fflush(stdout);
  }
 
  // - - - - -

  if ( IS_BIASCOR && IDEAL ) {
    x0_ideal = (double)TABLEVAR->x0_ideal[ISN];
    mB_ideal = -2.5*log10f(x0_ideal); 
    TABLEVAR->fitpar_ideal[INDEX_d][ISN] = (float)mB_ideal;
  }


  return ;

} // end compute_more_TABLEVAR


// ***********************************************
bool IS_SPECZ_TABLEVAR(int ISN, TABLEVAR_DEF *TABLEVAR) {

  // Created Mar 2 2022 by R.Kessler
  // Function returns True if this event (ISN index) has a
  // spectroscopic redshift base on either
  //  + is not a photo-z fit (OPT_PHOTOZ=0) or
  //  + has accurate zpriorerr < INPUTS.zspec_errmax_idsample
  //

  int  OPT_PHOTOZ  = (int)TABLEVAR->OPT_PHOTOZ[ISN];
  bool IS_SPECZ = false;
  double zerr;
  char fnam[] = "IS_SPECZ_TABLEVAR" ; (void)fnam;

  // ------------ BEGIN ------------

  if ( TABLEVAR->IVAR_ZPRIOR > 0 ) {
    // use original zhelio uncertainty for redshift prior in LC fit
    zerr = (double)TABLEVAR->zpriorerr[ISN];   
  }
  else {
    // try using zhelio uncertainty, but it might be inflated
    // from photo-z fit
    zerr = (double)TABLEVAR->zhelerr[ISN];   
  }

  IS_SPECZ  = ( OPT_PHOTOZ == 0 || zerr < INPUTS.zspec_errmax_idsample);

  return IS_SPECZ;

} // end IS_SPECZ_TABLEVAR

// ***********************************************
void compute_CUTMASK(int ISN, TABLEVAR_DEF *TABLEVAR ) {

  // Created May 12 2021
  // Call set_CUTMASK and set some counters.
  // Was part of compute_more_TABLEVAR, but seperated here
  // so that read_data_override can take effect before cuts.

  if ( INPUTS.cat_only ) { return; }
  set_CUTMASK(ISN, TABLEVAR);
  return;
} // end compute_CUTMASK

// ==================================================
void compute_more_INFO_DATA(void) {

  // Created Jun 2019
  // set initial muerr so that optional log(1/sigma) term in fcn-chi2
  // can be fixed on first iteration
  // 
  // Jan 2021: init set_fitwgt0[isn] = false

  int NSN_DATA      = INFO_DATA.TABLEVAR.NSN_ALL ;
  int nfile_biasCor = INPUTS.nfile_biasCor ;
  double *ptr_sigCC = &INPUTS.parval[IPAR_H11+3];
  double muerrsq, sigCC, zhd, zmuerr, cov, covmat_tot[NLCPAR][NLCPAR] ;
  int    isn, CUTMASK, i, i2 ;
  char *name;
  char fnam[] = "compute_more_INFO_DATA";  (void)fnam;

  // ----------- BEGIN ------------

  if ( INPUTS.cat_only) { return; }

  for(isn=0; isn < NSN_DATA; isn++ ) {

    muerrsq = 9.0;
    CUTMASK = INFO_DATA.TABLEVAR.CUTMASK[isn];
    name    = INFO_DATA.TABLEVAR.name[isn];
    if ( CUTMASK ) 
      { muerrsq = 9.0; sigCC = 9.0; }
    else {
      zhd    = (double)INFO_DATA.TABLEVAR.zhd[isn];
      zmuerr = (double)INFO_DATA.TABLEVAR.zmuerr[isn];
      for(i=0; i < NLCPAR; i++ ) {
	for(i2=0; i2 < NLCPAR; i2++ ) {
	  cov = (double)INFO_DATA.TABLEVAR.covmat_tot[isn][i][i2];
	  covmat_tot[i][i2] = cov;
	}
      }

      // strip INPUTS.parval here to avoid crash with cat_only option
      double alpha      = INPUTS.parval[IPAR_ALPHA0] ;
      double beta       = INPUTS.parval[IPAR_BETA0] ;
      double gamma      = INPUTS.parval[IPAR_GAMMA0] ;
      muerrsq = fcn_muerrsq(name,alpha,beta,gamma, covmat_tot,zhd,zmuerr, 0);
      sigCC   = ptr_sigCC[0] + zhd*ptr_sigCC[1] + zhd*zhd*ptr_sigCC[2];
    }

    INFO_DATA.muerrsq_last[isn]  = muerrsq ;
    INFO_DATA.muerr_last[isn]    = sqrt(muerrsq);
    INFO_DATA.sigCC_last[isn]    = sigCC ;
    INFO_DATA.sqsigCC_last[isn]  = sigCC * sigCC ;

    if ( nfile_biasCor > 0 ) {
      INFO_DATA.set_fitwgt0[isn]        = false; // Jan 2021
      INFO_DATA.set_fitwgt0_cutwin[isn] = false; // Aug 2026
    }
  }

  return;

} // end compute_more_INFO_DATA


// ==================================================
void  store_input_varnames(int ifile, TABLEVAR_DEF *TABLEVAR) {

  // Created May 8 2020 by R.Kessler
  // Check for missing columns and decide whether or not to abort.
  // Main goal is to allow missing classifier PROB columns for 
  // spec-confirmed samples like LOWZ. However, can also be used
  // if a subset of samples have extra columns from APPEND_FITRES.
  //
  // Oct 20 2020:
  //   Clarify error message for undefined pIa; 
  //   give explicit idsurvey and names.
  //
  // Nov 16 2022: check REQUIRE_pIa

  char *INPFILE     = TABLEVAR->INPUT_FILE[ifile];
  int   FIRST_EVENT = TABLEVAR->EVENT_RANGE[ifile][0];
  int   LAST_EVENT  = TABLEVAR->EVENT_RANGE[ifile][1];
  int   IVAR_pIa    = TABLEVAR->IVAR_pIa[ifile];
  bool  REQUIRE_pIa = TABLEVAR->REQUIRE_pIa ;
  char *varname_pIa = INPUTS.varname_pIa ;
  bool USE_PROBCC_ZERO = (INPUTS_PROBCC_ZERO.nidsurvey > 0 );
  int debug_malloc  = INPUTS.debug_malloc ;

  char *survey, survey_missing_list[200];
  int evt, sntype, idsurvey, NFORCE, NOTFORCE ;
  int NIDSURVEY_NOTFORCE[MXIDSURVEY];
  char fnam[] = "store_input_varnames" ;

  // ------------ BEGIN --------------

  /*
  printf(" xxx %s hello, IVAR_pIa=%d  N_PCC_ZERO=%d\n",
	 fnam, IVAR_pIa, INPUTS_PROBCC_ZERO.nidsurvey );
  */

  survey_missing_list[0] = 0 ;
  for(idsurvey=0; idsurvey < MXIDSURVEY; idsurvey++ ) 
    { NIDSURVEY_NOTFORCE[idsurvey] = 0 ; }

  if ( REQUIRE_pIa ) {

    // variable for probIa is defined.
    // default is that no events have forced pIa
    NFORCE = 0;
    NOTFORCE = (LAST_EVENT - FIRST_EVENT + 1);

    // if force_probcc is set, explicitly set pIa=1 in this file
    // regardless of whether this column was read from the input file.
    // Thus the varname_pIa column need not exist in a file as long 
    // as all events in the file have forced pIa=1.
    if ( USE_PROBCC_ZERO ) {
      NFORCE = NOTFORCE = 0;
      for(evt=FIRST_EVENT; evt < LAST_EVENT; evt++ ) {
	sntype      = (int)TABLEVAR->SNTYPE[evt] ; 
	idsurvey    = (int)TABLEVAR->IDSURVEY[evt];
	if ( force_probcc0(sntype,idsurvey) ) 
	  { NFORCE++; }
	else
	  { NOTFORCE++ ; NIDSURVEY_NOTFORCE[idsurvey]++; }
      }
      fprintf(FP_STDOUT,"\t Force pIa=1.0 for %d events from %s\n",
	     NFORCE, INPFILE); fflush(FP_STDOUT);
    }

    // abort if varname_pIa column is missing and there are events
    // which don't have forced pIa=1.
    if (  IVAR_pIa < 0 && NOTFORCE > 0 ) {
      print_preAbort_banner(fnam);
      printf("   input file: %s \n", INPFILE);
      printf("   has %d events with forced pIa=1\n", NFORCE);
      printf("   and %d undefined-pIa events.\n", NOTFORCE);
      printf("   Breakdown : \n");

      for(idsurvey=0; idsurvey < MXIDSURVEY; idsurvey++ ) {
	int NID = NIDSURVEY_NOTFORCE[idsurvey];
	if ( NID > 0 ) {
	  survey = SURVEY_INFO.SURVEYDEF_LIST[idsurvey] ;
	  printf("\t %d undefined-pIa have IDSURVEY=%d (%s) \n",
		 NID, idsurvey, survey );
	  catVarList_with_comma(survey_missing_list,survey);
	}
      }

      sprintf(c1err,"Missing column varname_pIa='%s' .",  varname_pIa);
      sprintf(c2err,"Try adding %s to check type_list_probcc0",
	      survey_missing_list) ;
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 	
    }

    
  } // end varname_pIa


  // - - - - - - - - - - -
  // store varnames for each input file; used later to
  // prepare/align output table columns.
  int NVAR =  READTABLE_POINTERS.NVAR_TOT ;
  int MEMC1 =  NVAR * sizeof(char*) ;
  int MEMC0 =  MXCHAR_VARNAME * sizeof(char);
  int ivar ;

  print_debug_malloc(+1*debug_malloc,fnam);
  TABLEVAR->VARNAMES_LIST[ifile] = (char**) malloc(MEMC1);
  TABLEVAR->NVAR[ifile]          = NVAR;
  for(ivar=0; ivar < NVAR; ivar++ ) {
    TABLEVAR->VARNAMES_LIST[ifile][ivar] = (char*) malloc(MEMC0);
    sprintf(TABLEVAR->VARNAMES_LIST[ifile][ivar], "%s", 
	    READTABLE_POINTERS.VARNAME[ivar] );
  }

  return ;

} // end  store_input_varnames


// ==================================================
void store_output_varnames(void) {

  // Created May 2020
  // Analyze columns for each input data file and prepare
  // final varnames list for output fitres file, and also
  // a map from final column (ivar) location back to original
  // column (ivar) in each input data file.
  // 
  // Here is the logic for keeping output variables:
  //  + keep all variables appearing in every data file
  //  + for variables in subset of data files, keep if
  //    on the append_missing_varnames list, or varname_pIa;
  //    otherwise drop from output.
  //
  // Notes: 
  // + SALT2mu/BBC info is NOT included here; this function works 
  //    only with the input VARNAMES.
  // + works on data only since only data are written out.
  // + Computed info stored in OUTPUT_VARNAMES struct.
  //
  // Dec 4 2020: allow recylcing output fitres to input by chopping
  //             out variables from CUTMASK to end of list.

  int debug_malloc = INPUTS.debug_malloc ;
  int  NFILE = INPUTS.nfile_data;
  //  int  MEMC  = MXCHAR_VARNAME * sizeof(char);
  int  ifile, ifile2, NVAR, NVAR2, MXVAR, NVAR_TOT; 
  int  ivar_match, ivar, ivar2, NMATCH, i, NVAR_KEEP ;
  char *varName, *varName2 ;
  bool wildcard, MATCH, CHOP_VAR ;
  int LDMP = 0 ;

  char FIRST_VARNAME_APPEND[] = "CUTMASK" ;
  char fnam[] = "store_output_varnames" ;
  // ------------- BEGIN ------------

  // alloate VARNAMES memory for x2 number of variables in first file ...
  // should be enough
  MXVAR = 2*INFO_DATA.TABLEVAR.NVAR[0];
  print_debug_malloc(+1*debug_malloc,fnam);
  for(ivar=0; ivar < MXVAR; ivar++ ) {
    OUTPUT_VARNAMES.LIST[ivar] = (char*) malloc(MXVAR*sizeof(char) ) ;
    for(ifile=0; ifile < NFILE; ifile++ )  {
      OUTPUT_VARNAMES.IVARMAP[ifile][ivar] = -888 ;
      OUTPUT_VARNAMES.IVARMAP_INV[ifile][ivar] = -888 ;
    }
  }

 
  // check trivial case with just one input file
  if ( NFILE == 1 ) {
    ifile = 0 ;    NVAR_KEEP=0;    CHOP_VAR = false;  
    NVAR = INFO_DATA.TABLEVAR.NVAR[ifile];
    for(ivar=0; ivar < NVAR; ivar++ ) { 
      varName = INFO_DATA.TABLEVAR.VARNAMES_LIST[ifile][ivar];

      if ( IS_APPEND_VARNAME(varName) )  { CHOP_VAR=true; }
      
      if ( CHOP_VAR ) { break; }
      sprintf(OUTPUT_VARNAMES.LIST[ivar],"%s", varName);
      OUTPUT_VARNAMES.IVARMAP[ifile][ivar] = ivar ;
      OUTPUT_VARNAMES.IVARMAP_INV[ifile][ivar] = ivar ; 
      NVAR_KEEP++ ;
    }

    OUTPUT_VARNAMES.NVAR_TOT = NVAR_KEEP;
    return ;
  }

  // - - - - - - 
  // here we have multiple input data files, so check them all.
  NVAR_TOT = 0 ;

  // start by collecting columns that appear in every data file.
  // Loop over variables in first file and check if var exists
  // in the other files
  NVAR = INFO_DATA.TABLEVAR.NVAR[0];
  for(ivar=0; ivar < NVAR; ivar++ ) { 
    varName = INFO_DATA.TABLEVAR.VARNAMES_LIST[0][ivar];
    if (strcmp(varName,FIRST_VARNAME_APPEND) == 0 ) { continue; }

    NMATCH  = 0 ; 
    for(ifile=0; ifile < NFILE; ifile++ ) {
      NVAR2 = INFO_DATA.TABLEVAR.NVAR[ifile] ;
      ivar2 = ivar_matchList(varName, NVAR2, 
			     INFO_DATA.TABLEVAR.VARNAMES_LIST[ifile]);
      OUTPUT_VARNAMES.IVARMAP[ifile][NVAR_TOT] = ivar2 ;
      OUTPUT_VARNAMES.IVARMAP_INV[ifile][ivar2] = NVAR_TOT ;
      
      if ( ivar2 >= 0 ) { NMATCH++ ; }
      /*
      printf(" xxx %s: ivar0=%2d(%s) ->  ivar[ifile=%d]=%d \n",
	     fnam, ivar, varName,  ifile, ivar2); fflush(stdout);
      */
    }

    // if this varName is in all files, add it to final list
    if( NMATCH == NFILE ) {
      if ( LDMP ) {
	printf(" xxx %s: all files VAR[%2d] = %s \n",
	       fnam, NVAR_TOT, varName); fflush(stdout);
      }
      sprintf(OUTPUT_VARNAMES.LIST[NVAR_TOT],"%s", varName);
      NVAR_TOT++;
    }
  }  // end ivar loop
  

  // - - - - - -
  // next, check for variables in a subset of files
  for(i=0; i < INPUTS_VARNAME_MISSING.ndef; i++ ) {
    wildcard = INPUTS_VARNAME_MISSING.wildcard[i] ;
    varName  = INPUTS_VARNAME_MISSING.varname_list[i] ;
    
    if ( LDMP ) {
      printf(" xxx ----------------------------------- \n");
      printf(" xxx check for varName = %s  (wildcard=%d) \n",
	     varName, wildcard );
    }
    // skip if already included
    for(ifile=0; ifile < NFILE; ifile++ ) {
      NVAR = INFO_DATA.TABLEVAR.NVAR[ifile];
      for(ivar2=0; ivar2 < NVAR; ivar2++ ) {
	varName2 = INFO_DATA.TABLEVAR.VARNAMES_LIST[ifile][ivar2] ;
	if (strcmp(varName2,FIRST_VARNAME_APPEND) == 0 ) { continue; }

	ivar_match = ivar_matchList(varName2, NVAR_TOT, 
				    OUTPUT_VARNAMES.LIST );
	if ( ivar_match >= 0 ) { continue; }
	if ( wildcard ) 
	  { MATCH = (strstr(varName2,varName) != NULL ); }
	else
	  { MATCH = (strcmp(varName,varName2) == 0 ); }

	if ( MATCH ) {
	  sprintf(OUTPUT_VARNAMES.LIST[NVAR_TOT],"%s", varName2);
	  for(ifile2=0; ifile2 < NFILE; ifile2++ ) {
	    NVAR2 = INFO_DATA.TABLEVAR.NVAR[ifile2];
	    OUTPUT_VARNAMES.IVARMAP[ifile2][NVAR_TOT] = 
	      ivar_matchList(varName2, NVAR2, 
			     INFO_DATA.TABLEVAR.VARNAMES_LIST[ifile2] );
	  }
	  if ( LDMP ) {
	    printf(" xxx %s: append VAR[%2d] = %s \n", 
		   fnam, NVAR_TOT, varName2  );
	  }
	  NVAR_TOT++ ;
	}
	/*
	printf(" xxx ifile=%d  ivar2=%2d  check varName2 = '%s'  MATCH=%d \n", 
	       ifile, ivar, varName2, MATCH );
	*/
      }
    }
			  
  } // end i loop over append_missing
  
  OUTPUT_VARNAMES.NVAR_TOT = NVAR_TOT ;

  // build list of dropped variables, for comment use only
  if ( LDMP ) {
    printf(" xxx ----------------------------------- \n");
    printf(" xxx check for dropped table columns: \n");
  }

  int NDROP=0 ;
  OUTPUT_VARNAMES.DROPLIST[0] = 0;
  for(ifile=0; ifile < NFILE; ifile++ ) {
    NVAR = INFO_DATA.TABLEVAR.NVAR[ifile];
    for(ivar=0; ivar < NVAR; ivar++ ) {
      varName = INFO_DATA.TABLEVAR.VARNAMES_LIST[ifile][ivar] ;
      ivar_match = ivar_matchList(varName, NVAR_TOT, 
				  OUTPUT_VARNAMES.LIST );
      if ( ivar_match < 0  ) {
	NDROP++ ;
	if ( strlen(OUTPUT_VARNAMES.DROPLIST) < MXCHAR_VARLIST-100 ) 
	  { catVarList_with_comma(OUTPUT_VARNAMES.DROPLIST,varName); }
	if ( LDMP) {
	  printf(" xxx %s: DROP varName='%s'  match=%d (ifile=%d,ivar=%d)\n",
		 fnam,  varName, ivar_match, ifile, ivar );
	}
      }
    }
  }
  OUTPUT_VARNAMES.NVAR_DROP = NDROP ;

  if ( LDMP )     { printf(" xxx %s DONE. \n", fnam); }

  //  debugexit(fnam);

  return ;

} // end store_output_varnames

// ============
bool exist_varname(int ifile, char *varName, TABLEVAR_DEF *TABLEVAR) {
  int NVAR = TABLEVAR->NVAR[ifile];
  int ivar;
  for(ivar=0; ivar < NVAR; ivar++ ) {
    if ( strcmp(varName,TABLEVAR->VARNAMES_LIST[ifile][ivar]) == 0 )
      { return true; }
  }
  return false;
} // end exist_varname

// ==================================================
void get_zString(char *str_z, char *str_zerr, char *cast) {

  // Created Jan 2016
  // Return redshift strings to pass to SNTABLE_READPREP_VARDEF .
  // These strings contain default names, or a specific name
  // specified in the input.
  //
  // May 30 2016: fix bug and use zHD,zHDERR instead of z,zERR= zHELIO.
  // Sep 05 2017: pass cast as input argument

  if ( strlen(INPUTS.varname_z) == 0 ) {
    sprintf(str_z,    "zHD:%s zSPEC:%s", cast, cast);
    sprintf(str_zerr, "zHDERR:%s zSPECERR:%s", cast, cast);
  }
  else {
    sprintf(str_z,    "%s:%s",    INPUTS.varname_z, cast);
    sprintf(str_zerr, "%sERR:%s", INPUTS.varname_z, cast);
  }

  return ;

} // end get_zString


// =========================================================
void prepare_IDSAMPLE_biasCor(void) {

  // Created July 18 2016
  // Examine real data to determine IDSAMPLE for each data event.
  // Set internal map index for each SURVEYGROUP & FIELDGROUP.
  // Called after reading data, but before reading biasCor and CCprior.
  // Used later to determine biasCor and CCprior for sub-samples.
  //
  // Example 1:  
  //    IDSURVEY list in data file = 54(CFA4), 1(SDSS), 10(DES)
  //  --> MAPINDEX_SURVEYFIELD = 0,1,2  for CFA4,SDSS,DES
  //
  // Example 2: 
  //   IDSURVEY list = 54(CFA4) and 1(SDSS)
  //   fieldGroup_biasCor = '82N,82S'
  // --> MAPINDEX_SURVEYFIELD = 0 [CFA4]
  //                          = 1 [SDSS-82N]
  //                          = 2 [SDSS-82S]
  //  
  // If fieldGroup_biasCor='A+B+C,X+Y+Z', then there are
  // two groups: first group as A and B and C, and the 
  // second groupd has X and Y and Z.
  // Also note that fieldGroup requires only a partial match.
  // Thus, suppose there are fields MEDIUM-01, MEDIUM-02, ... MEDIDUM-50,
  // DEEP-01 ... DEEP-10. ;
  //    fieldGroup_biasCor='MEDIUM,DEEP' 
  // is sufficient to split the biasCor sample into two groups.
  //
  // Apr 4 2017: few fixes for "ALL" option (set redshifts)
  //
  // Mar 20 2018: if OPT_PHOTOZ exists, split by zSPEC and zPHOT 
  //
  // Jun 6 2019: refactor to use INFO_DATA struct.
  //
  // May 29 2020: 
  //   + fix bug for ALL surveys lumped together; set all IDSAMPLE=0
  //
  // Dec 16 2022:
  //   A week ago, prepare_IDSMAPLE_biasCor was moved to befoe
  //   applying cuts and therefore FIELD cut is not applied.
  //   Below, select_FIELD is used to apply field cut for 
  //   determining IDSAMPLE.
  //
  // Apr 2 2023: check IDSURVEY_SELECT
  // Nov 13 2024: load SURVEYGROUP = SURVEYDEF for FIELDGROUP;
  //   only impacts stdout for IDSAMPLE summary.
  //
  // Jun 9 2026: check INPUTS.use_fieldList_biasCor for exact FIELD matches

  int USE_FIELDGROUP  = INPUTS.use_fieldGroup_biasCor ;
  int USE_FIELDLIST   = INPUTS.use_fieldList_biasCor ;  // Jun 2026
  int IVAR_OPT_PHOTOZ = INFO_DATA.TABLEVAR.IVAR_OPT_PHOTOZ ;

  int   opt_biasCor   = INPUTS.opt_biasCor ;
  bool  cutwin_only   = INPUTS.cutwin_only ;

  int isn, IDSURVEY, N, IDSAMPLE, i, NIDSURVEY[MXIDSURVEY] ;
  int  DUMPFLAG=0, NDMP = 0, NSN_DATA, CUTMASK  ; 
  bool IS_SPECZ, IS_PHOTOZ, SELECT_FIELD, SELECT_SURVEY ;
  double zhd ;
  char FIELD_TMP[MXCHAR_CCID],  FIELDGROUP[100],  *FIELDDEF=NULL;
  char SURVEYGROUP[100], SURVEYDEF[MXCHAR_CCID], zGROUP[20];
  char *NAME_SN,  *NAME_SAMPLE, STRINGOPT[40]  ;
  char fnam[] = "prepare_IDSAMPLE_biasCor" ;

  // --------------- BEGIN -----------------

  NSN_DATA      = INFO_DATA.TABLEVAR.NSN_ALL; 

  NSAMPLE_BIASCOR        = 0 ;
  NSAMPLE_BIASCOR_NOZBIN = 0 ;
  ONE_SAMPLE_BIASCOR     = 0 ;
  INPUTS_SAMPLE_BIASCOR.NFIELDGROUP_USR  = 0 ;
  INPUTS_SAMPLE_BIASCOR.NSURVEYGROUP_USR = 0 ;
  INPUTS_SAMPLE_BIASCOR.NSURVEYGROUP_TOT = 0 ;

  SURVEYGROUP[0] = 0; // initalize blank string

  bool DO_IDSAMPLE = ( cutwin_only || opt_biasCor > 0 );
  if ( cutwin_only ) { opt_biasCor = MASK_BIASCOR_SAMPLE ; }
  if ( !DO_IDSAMPLE ) { return ; }

  sprintf(BANNER,"Begin %s", fnam);
  fprint_banner(FP_STDOUT,BANNER);

  for(i=0; i < MXNUM_SAMPLE; i++ ) { 
    SAMPLE_BIASCOR[i].NSN[EVENT_TYPE_DATA]     = 0 ; 
    SAMPLE_BIASCOR[i].NSN[EVENT_TYPE_BIASCOR]  = 0 ; 
    SAMPLE_BIASCOR[i].NSN[EVENT_TYPE_CCPRIOR]  = 0 ; 
    SAMPLE_BIASCOR[i].DOFLAG_SELECT  = 1 ; // default -> select all samples
    SAMPLE_BIASCOR[i].DOFLAG_BIASCOR = 1 ; // default -> do all Bias cor
    SAMPLE_BIASCOR[i].IFLAG_ORIGIN   = 0 ;
    SAMPLE_BIASCOR[i].zMIN_DATA = +999. ;
    SAMPLE_BIASCOR[i].zMAX_DATA = -999. ;
    SAMPLE_BIASCOR[i].NAME_SURVEYGROUP[0] = 0 ;
    SAMPLE_BIASCOR[i].NAME_FIELDGROUP[0]  = 0 ;
    SAMPLE_BIASCOR[i].STRINGOPT[0]        = 0 ;
    SAMPLE_BIASCOR[i].IS_PHOTOZ           = false ; // zSPEC is default
    SAMPLE_BIASCOR[i].NAME[0]             = 0 ;
    SAMPLE_BIASCOR[i].IDSURVEY            = -9 ;

  } // end i loop 


  for(i=0; i<MXIDSURVEY; i++ ) { 
    SURVEY_INFO.SURVEYFLAG[i] = 0 ; 
    NIDSURVEY[i]=0;  // to set DUMPFLAG
  }

  // --------------------------------------
  // check option to compute global biasCor for surveys lumped together
  if ( ( opt_biasCor & MASK_BIASCOR_SAMPLE ) == 0 )  {
    NSAMPLE_BIASCOR     = 1 ;
    ONE_SAMPLE_BIASCOR  = 1;
    IDSAMPLE            = 0 ;

    SAMPLE_BIASCOR[IDSAMPLE].NSN[EVENT_TYPE_DATA] = NSN_DATA;
    sprintf(SAMPLE_BIASCOR[IDSAMPLE].NAME_FIELDGROUP,  "NONE" );
    sprintf(SAMPLE_BIASCOR[IDSAMPLE].NAME_SURVEYGROUP, "ALL"  );
    sprintf(SAMPLE_BIASCOR[IDSAMPLE].NAME,        "ALL" );
    SAMPLE_BIASCOR[IDSAMPLE].IS_PHOTOZ   = false ; // zSPEC is default

    // set redshift info (Apr 4 2017)
    SAMPLE_BIASCOR[IDSAMPLE].zMIN_DATA = INPUTS.zmin ;
    SAMPLE_BIASCOR[IDSAMPLE].zMAX_DATA = INPUTS.zmax ;
    set_BINSIZE_SAMPLE_biasCor(IDSAMPLE);

    for(isn=0; isn < NSN_DATA; isn++ )
      { INFO_DATA.TABLEVAR.IDSAMPLE[isn] = IDSAMPLE ;} // May 29 2020

    dump_SAMPLE_INFO(EVENT_TYPE_DATA);
    return ;  
  }


  // -----------------------------------
  set_FIELDGROUP_biasCor();  // optional
  set_SURVEYGROUP_biasCor(); // user-option, but always set internally

  // --------- start loop over data ---------------
  if ( NDMP ) 
    { printf(" xxx    NAME         FIELD        SURVEY  "
	     "IDSAMP  FIELDGROUP \n" );
    }

  sprintf(FIELD_TMP, "NONE"); 
  sprintf(FIELDGROUP,"NONE");  

  // loop over data events and figure out IDSAMPLE for each event

  for(isn=0; isn < NSN_DATA; isn++ ) {

    CUTMASK    = INFO_DATA.TABLEVAR.CUTMASK[isn];
    IDSURVEY   = INFO_DATA.TABLEVAR.IDSURVEY[isn];
    NAME_SN    = INFO_DATA.TABLEVAR.name[isn];
    zhd        = INFO_DATA.TABLEVAR.zhd[isn];

    SELECT_FIELD = SELECT_SURVEY = true ;

    if( USE_FIELDGROUP || USE_FIELDLIST ) { 
      FIELDDEF     = INFO_DATA.TABLEVAR.field[isn]; 
      SELECT_FIELD = select_FIELD(FIELDDEF);    

      // xxxxxxxxxx
      if ( strcmp(NAME_SN,"234490") == 0 ) {
	printf(" xxx %s: SNID=%s  FIELDDEF = '%s' SELECT=%d \n", 
	       fnam, NAME_SN, FIELDDEF, SELECT_FIELD);
      }
      // xxxxxxxxxx
    }


    SELECT_SURVEY = select_IDLIST(IDSURVEY, &INPUTS.IDSURVEY_SELECT) ;

    if ( !SELECT_FIELD  ) { continue ; } 
    if ( !SELECT_SURVEY ) { continue ; } 
    if ( CUTMASK )        { continue ; } // obsolete since cuts are later

    if ( IDSURVEY < 0 || IDSURVEY > MXIDSURVEY ) {
      sprintf(c1err,"Invalid IDSURVEY=%d for SNID=%s", IDSURVEY, NAME_SN);
      sprintf(c2err,"Check $SNDATA_ROOT/SURVEY.DEF" );
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }

    // strip off stuff into local var

    sprintf(SURVEYDEF,"%s", SURVEY_INFO.SURVEYDEF_LIST[IDSURVEY] );
    NIDSURVEY[IDSURVEY]++ ;

    // check which FIELDGROUP group this event is in 
    if ( USE_FIELDGROUP || USE_FIELDLIST )  { sprintf(FIELD_TMP,"%s",  FIELDDEF ); }

    // check if this IDSURVEY and FIELDGROUP have been defined.
    // Note that only one of the match_xxx functions can return STRINGOPT
    STRINGOPT[0] = 0 ;
    match_fieldGroup (NAME_SN, FIELD_TMP,       // (I)
		      FIELDGROUP, STRINGOPT  ); // (O)

    if ( strlen(STRINGOPT) == 0 ) {
      match_surveyGroup(NAME_SN, IDSURVEY,        // (I)
			SURVEYGROUP, STRINGOPT ); // (O)
    }
    else {
      // Nov 13 2024: set SURVEYGROUP to survey for this event;
      //   used for printing IDSAMPLE-summary info to stdout
      sprintf(SURVEYGROUP, "%s", SURVEYDEF);
    }

    IS_SPECZ  = IS_SPECZ_TABLEVAR(isn,&INFO_DATA.TABLEVAR);
    IS_PHOTOZ = !IS_SPECZ ;

    zGROUP[0] = 0 ;
    if ( IVAR_OPT_PHOTOZ > 0 )  {
      if ( IS_SPECZ ) 	{ sprintf(zGROUP,"-zSPEC"); }
      else              { sprintf(zGROUP,"-zPHOT"); }
    }

    DUMPFLAG = 0 ;
    IDSAMPLE = get_IDSAMPLE(IDSURVEY, IS_PHOTOZ, 
			    FIELDGROUP, SURVEYGROUP, DUMPFLAG);

    if ( IDSAMPLE < 0 ) {
      // store new SURVEY/FIELDGROUP entry
      N = NSAMPLE_BIASCOR ;  
      sprintf(SAMPLE_BIASCOR[N].NAME_FIELDGROUP,  "%s", FIELDGROUP  );
      sprintf(SAMPLE_BIASCOR[N].NAME_SURVEYGROUP, "%s", SURVEYGROUP ); 
      sprintf(SAMPLE_BIASCOR[N].STRINGOPT,        "%s", STRINGOPT   ); 
      SAMPLE_BIASCOR[N].IS_PHOTOZ = IS_PHOTOZ ;
      SAMPLE_BIASCOR[N].IDSURVEY = IDSURVEY ; // Jun 2020

      NAME_SAMPLE = SAMPLE_BIASCOR[N].NAME ;
      if ( IGNOREFILE(FIELDGROUP) ) { 
	sprintf(NAME_SAMPLE,"%s%s", SURVEYGROUP, zGROUP ); 
	SAMPLE_BIASCOR[N].IFLAG_ORIGIN = USERFLAG_SURVEYGROUP_SAMPLE ;
	// warning: this IFLAG_ORIGIN does not distinguish USER and AUTO
      }
      else { 
	sprintf(NAME_SAMPLE,"%s%s(%s)", SURVEYGROUP, zGROUP, FIELDGROUP ); 
	SAMPLE_BIASCOR[N].IFLAG_ORIGIN = USERFLAG_FIELDGROUP_SAMPLE ;
      }

      NSAMPLE_BIASCOR++ ;

      N = NSAMPLE_BIASCOR ;
      if ( N >= MXNUM_SAMPLE ) {
	print_preAbort_banner(fnam);
	dump_SAMPLE_INFO(EVENT_TYPE_DATA);
	sprintf(c1err,"NSAMPLE_BIASCOR=%d exceeds bound.", N);
	sprintf(c2err,"Check IDSURVEY and FIELDGROUP ");
	errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
      }
    }
   
    // execute mapindex function again to get final IDSAMPLE
    DUMPFLAG = NIDSURVEY[IDSURVEY] < 0 ; // for debug only
    IDSAMPLE = get_IDSAMPLE(IDSURVEY, IS_PHOTOZ,
			    FIELDGROUP, SURVEYGROUP, DUMPFLAG );

    if ( IDSAMPLE < 0 ) {
      print_preAbort_banner(fnam);
      printf("   Current SURVEYGROUP = '%s' \n", SURVEYGROUP );
      printf("   Current FIELDGROUP  = '%s' \n", FIELDGROUP  );
      dump_SAMPLE_INFO(EVENT_TYPE_DATA);
      sprintf(c1err,"Final IDSAMPLE=%d for CID=%s(isn=%d)", 
	      IDSAMPLE, NAME_SN, isn );
      sprintf(c2err,"SURVEY=%s(%d)  FIELD=%s", 
	      SURVEYDEF, IDSURVEY, FIELDDEF );
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }

    INFO_DATA.TABLEVAR.IDSAMPLE[isn] = IDSAMPLE ; 

    SAMPLE_BIASCOR[IDSAMPLE].NSN[EVENT_TYPE_DATA]++ ;

    // keep track of min/max redshift for each sample

    if( zhd < SAMPLE_BIASCOR[IDSAMPLE].zMIN_DATA ) 
      { SAMPLE_BIASCOR[IDSAMPLE].zMIN_DATA = zhd; }
    if( zhd > SAMPLE_BIASCOR[IDSAMPLE].zMAX_DATA ) 
      { SAMPLE_BIASCOR[IDSAMPLE].zMAX_DATA = zhd; }

    // check user option to skip biasCor for this sample
    if ( strstr(INPUTS.surveyList_noBiasCor,SURVEYDEF) != NULL ) 
      { SAMPLE_BIASCOR[IDSAMPLE].DOFLAG_BIASCOR = 0 ; }
    
  } // end isn loop

  // resort IDSAMPLE list to always have the same order
  // regardless of the data order.
  sort_IDSAMPLE_biasCor_driver();
 

  // check for user-specified IDSAMPLEs to select ...AFTER sorting.
  prep_IDSAMPLE_SELECT(&INPUTS.IDSAMPLE_SELECT);
  prep_IDSURVEY_SELECT(&INPUTS.IDSURVEY_SELECT);

  // ------- prepare z-bins for each sample -------------
  // default for each sample is user-input z-bins (zmin,zmax,nzbin)
  int NSAMPLE = NSAMPLE_BIASCOR ;
  for(IDSAMPLE=0; IDSAMPLE < NSAMPLE; IDSAMPLE++ ) 
    { set_BINSIZE_SAMPLE_biasCor(IDSAMPLE);  }
 
  if ( NSAMPLE_BIASCOR_NOZBIN > 0 && INPUTS.debug_flag==601  ) {
    sprintf(c1err,"Missing biasCor z-binning for %d IDSAMPLEs", NSAMPLE_BIASCOR_NOZBIN );
    sprintf(c2err,"Check input keys fieldGroup_biascor & surveygroup_biascor");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }

  // ---------------
  dump_SAMPLE_INFO(EVENT_TYPE_DATA);

  // check option to fix sigint for each IDSAMPLE
  parse_sigint_fix(INPUTS.sigint_fix);

  return ;

} // end prepare_IDSAMPLE_biasCor



// ======================================================
void  set_BINSIZE_SAMPLE_biasCor(int IDSAMPLE) {

  // Created Aug 2016
  // Decode STRINGOPT and set biasCor binSize for z,x1,c
  //
  //

  int ipar, nb;
  int debug_malloc = INPUTS.debug_malloc ;
  double dif;
  char fnam[] = "set_BINSIZE_SAMPLE_biasCor" ;

  // ------------- BEGIN -----------  

  // first set defaults
  dif = INPUTS.zmax - INPUTS.zmin; nb=INPUTS.nzbin;
  SAMPLE_BIASCOR[IDSAMPLE].RANGE_REDSHIFT[0] = INPUTS.zmin ;
  SAMPLE_BIASCOR[IDSAMPLE].RANGE_REDSHIFT[1] = INPUTS.zmax ;
  SAMPLE_BIASCOR[IDSAMPLE].BINSIZE_REDSHIFT  = dif / (double)nb ;

  // logmass 
  dif = INPUTS.logmass_max - INPUTS.logmass_min; nb=INPUTS.nbin_logmass ;  
  SAMPLE_BIASCOR[IDSAMPLE].RANGE_LOGMASS[0] =  INPUTS.logmass_min ;
  SAMPLE_BIASCOR[IDSAMPLE].RANGE_LOGMASS[1] =  INPUTS.logmass_max ;
  SAMPLE_BIASCOR[IDSAMPLE].BINSIZE_LOGMASS  =  dif / (double)nb ;

  // sanity check, Apr 17 2025
  if ( nb > 1 && INPUTS.logmass_min == -40.0 && INPUTS.logmass_max == 40.0 ) {
    sprintf(c1err,"nbin_logmass=%d but did not specify log mass range;", nb);
    sprintf(c2err,"Must provide inputs logmass_min and logmass_max");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }

  for(ipar=0; ipar<NLCPAR; ipar++ ) {
    SAMPLE_BIASCOR[IDSAMPLE].BINSIZE_FITPAR[ipar] = BIASCOR_BINSIZE_LCFIT[ipar] ;
  }


  // check STRINGOPT in () on surveygroup_biascor input.
  // STRINGOPT must be of the form:
  //   zbin=[value] 
  //   x1bin=[value] 
  //   cbin=[value] 
  // and multiple bin-specifiers can be separated by colons,
  //  STRINGOPT = 'zbin=[zbin]:x1bin=[x1bin]:cbin=[cbin]'
  //
  // Split STRING opt in two steps: first split by colon 
  // and then split each by equal sign.

#define MXBINSTRING 10
  char *ptr_binVar[MXBINSTRING], *ptr_binString[MXBINSTRING];
  char equal[] = "=", colon[] = ":"; 
  char *STRINGOPT = SAMPLE_BIASCOR[IDSAMPLE].STRINGOPT;
  int  NSPLIT_STRING, NSPLIT_TMP, isplit, LZBIN=0 ;
  int  MEMC = 40*sizeof(char);
  int  LDMP=0 ;
  double value ;     

  if ( LDMP ) {
    printf(" xxx ---------------------------------- \n");
    printf(" xxx %s : split STRINGOPT = '%s' for %s \n", 
	   fnam, STRINGOPT, SAMPLE_BIASCOR[IDSAMPLE].NAME );
  }

  if ( strlen(STRINGOPT) == 0 ) { 
    NSAMPLE_BIASCOR_NOZBIN++ ;
    printf(" WARNING: biasCor zbins NOT specified for IDSAMPLE=%d (%s) \n",
	   IDSAMPLE, SAMPLE_BIASCOR[IDSAMPLE].NAME );   
    return ; 
  }
    
  print_debug_malloc(+1*debug_malloc,fnam);
  for(isplit=0; isplit < MXBINSTRING; isplit++ ) {
    ptr_binString[isplit] = (char*) malloc( MEMC ); // varName
    ptr_binVar[isplit]    = (char*) malloc( MEMC ); // varName
  }

  // split by colon
  splitString(STRINGOPT, colon, fnam, MXBINSTRING,            // inputs
	      &NSPLIT_STRING, ptr_binString );           // outputs
  
  // split each binString by equal sing
  for(isplit=0; isplit < NSPLIT_STRING; isplit++ ) {
    splitString(ptr_binString[isplit], equal, fnam, MXBINSTRING,   // inputs
		&NSPLIT_TMP, ptr_binVar );           // outputs
    if ( NSPLIT_TMP != 2 ) {
      sprintf(c1err,"Invalid NSPLIT_TMP=%d for '%s' (expect 2)", 
	      NSPLIT_TMP, ptr_binString[isplit] );
      sprintf(c2err,"check surveygroup_biascor key in input file." ); 
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }
    sscanf(ptr_binVar[1],"%le", &value); // strip off value

    // B.P - take a look-see at x1bin

    // check which variable
    if ( strcmp(ptr_binVar[0],"zbin") == 0 ) 
      { SAMPLE_BIASCOR[IDSAMPLE].BINSIZE_REDSHIFT = value ; LZBIN=1; }
    else if ( strcmp(ptr_binVar[0],"x1bin") == 0 )
      { SAMPLE_BIASCOR[IDSAMPLE].BINSIZE_FITPAR[INDEX_s] = value ; }
    else if ( strcmp(ptr_binVar[0],"cbin") == 0 ) 
      { SAMPLE_BIASCOR[IDSAMPLE].BINSIZE_FITPAR[INDEX_c]  = value ; }
    else {
      sprintf(c1err,"Invalid varName '%s' in '%s' ", 
	      ptr_binVar[0], STRINGOPT );
      sprintf(c2err,"check surveygroup_biascor key in input file." );
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }
    
    if ( LDMP ) 
      { printf(" xxx %s = %f \n", ptr_binVar[0], value); fflush(stdout); }


  } // end isplit

  // if zbin is specified, update the biasCor ZRANGE so that 
  // if zbin is small (for low-z), we do not have too many z-bins.

  if ( LZBIN ) {
    double zBIN = SAMPLE_BIASCOR[IDSAMPLE].BINSIZE_REDSHIFT ;
    double zMIN, zMAX, RANGE[2];
    int    NBz ;
    zMIN = SAMPLE_BIASCOR[IDSAMPLE].zMIN_DATA ; // true zMIN,zMAX
    zMAX = SAMPLE_BIASCOR[IDSAMPLE].zMAX_DATA ; // in data sample

    // round biasCor zmin to nearest 0.01
    RANGE[0] = .01 * (int)(100.*zMIN);
    NBz      = (int)((zMAX - RANGE[0])/zBIN) + 1 ;
    RANGE[1] = RANGE[0] + zBIN * (double)NBz ; 
    
    SAMPLE_BIASCOR[IDSAMPLE].RANGE_REDSHIFT[0] = RANGE[0] ;
    SAMPLE_BIASCOR[IDSAMPLE].RANGE_REDSHIFT[1] = RANGE[1] ;
  
    /*  
    printf(" zzz zRANGE(true)=%.3f,%.3f   "
	   "zRANGE(biasCor)=%.3f,%.3f  zBIN=%.2f  (NBZ=%d) \n",
	   zMIN, zMAX, RANGE[0], RANGE[1], zBIN, NBz );  */

  } // end LZBIN 
  else {
    NSAMPLE_BIASCOR_NOZBIN++ ;
    printf(" WARNING: biasCor zbins NOT specified for IDSAMPLE=%d (%s) \n",
	   IDSAMPLE, SAMPLE_BIASCOR[IDSAMPLE].NAME );   
  }

  // - - - - - -

  // free local malloc
  print_debug_malloc(-1*debug_malloc,fnam);
  for(isplit=0; isplit < MXBINSTRING; isplit++ ) {
    free( ptr_binString[isplit] );
    free( ptr_binVar[isplit] );
  }

  return ;

} // end set_BINSIZE_SAMPLE_biasCor
 

// =============================================
void set_FIELDGROUP_biasCor(void) {

  // extract FIELDGROUP sub strings from user-input keyed by
  // fieldgroup_biascor='xxx+yyy,zzz'
  //
  // Jun 2026: update to work with
  //      + fieldlist_biascor (exact matches)
  //      + exact fieldgroup match defined by vertical bars; e.g., |DEEP+WIDE|
  // 
  int i, NGRP;
  int USE_FIELDGROUP  = INPUTS.use_fieldGroup_biasCor ;
  int USE_FIELDLIST   = INPUTS.use_fieldList_biasCor ;  // Jun 2026

  bool MATCH_EXACT;
  char *ptr_FIELD[MXNUM_SAMPLE], *ptr_OPTLIST[MXNUM_SAMPLE], *input_fields ;
  char fnam[] = "set_FIELDGROUP_biasCor"; 
  int LDMP = (INPUTS.debug_flag==609) ;

  // ---------- BEGIN ----------

  if ( LDMP ) { 
    printf(" xxx %s ---------------------------------------------- \n", fnam );
    printf(" xxx %s: USE_FIELDGROUP = %d   USE_FIELDLIST = %d \n", fnam, USE_FIELDGROUP, USE_FIELDLIST); 
    fflush(stdout); 
  }

  if ( USE_FIELDGROUP & USE_FIELDLIST ) {
    sprintf(c1err,"BBC input error: cannot specify both fieldgroup_biascor & fieldlist_biascor");
    sprintf(c2err,"Remove one of these keys from BBC input file");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  if ( USE_FIELDGROUP ) 
    { input_fields = INPUTS.fieldGroup_biasCor; }
  else if ( USE_FIELDLIST ) 
    { input_fields = INPUTS.fieldList_biasCor; }
  else
    { return; }

  INPUTS_SAMPLE_BIASCOR.NFIELDGROUP_USR = 0 ;

  for(i=0; i < MXNUM_SAMPLE; i++ ) {
    INPUTS_SAMPLE_BIASCOR.FIELDGROUP_LIST[i][0]       = 0;
    INPUTS_SAMPLE_BIASCOR.FIELDGROUP_OPTLIST[i][0]    = 0;
    INPUTS_SAMPLE_BIASCOR.FIELDGROUP_MATCH_EXACT[i]   = false ;
    ptr_FIELD[i]   = INPUTS_SAMPLE_BIASCOR.FIELDGROUP_LIST[i] ;
    ptr_OPTLIST[i] = INPUTS_SAMPLE_BIASCOR.FIELDGROUP_OPTLIST[i] ;
  }

  // June 2026: below we keep FIELDGROUP variable names for either fieldgroup or fieldlist.

  /* xxx mark delete Jun 9 2026 xxxxxxx
  splitString(INPUTS.fieldGroup_biasCor, COMMA, fnam, MXNUM_SAMPLE, // inputs
	      &NGRP, ptrFIELD );   // outputs
  xxxxxxxxx end mark xxxxxxx */

  splitString(input_fields, COMMA, fnam, MXNUM_SAMPLE, // inputs
	      &NGRP, ptr_FIELD );   // outputs

  if ( LDMP ) 
    { printf(" xxx %s: NGRP = %d \n", fnam, NGRP); fflush(stdout); }

  INPUTS_SAMPLE_BIASCOR.NFIELDGROUP_USR = NGRP;
  for(i=0; i < NGRP; i++ ) {

    // e.g., LSST(zbin=.05) -> return OPTLIST = 'zbin=.05'
    extractStringOpt(ptr_FIELD[i], ptr_OPTLIST[i] );  
 

    // check for exact-match requirement with vertical bars; e.g. |DEEP+WIDE|
    MATCH_EXACT = false ;
    if ( strstr(ptr_FIELD[i],VERT_BAR) != NULL ) 
      { MATCH_EXACT = true;  remove_char(ptr_FIELD[i],VERT_BAR);  }
    

    INPUTS_SAMPLE_BIASCOR.FIELDGROUP_MATCH_EXACT[i] = MATCH_EXACT ;

    if ( LDMP ) {
      printf(" xxx %s: FIELDGROUP=%-20.20s -> OPTLIST = %s   MATCH_EXACT=%d\n", 
	     fnam, ptr_FIELD[i], ptr_OPTLIST[i], MATCH_EXACT );
      fflush(stdout);
    }
  } // end i loop over NGRP

  // if ( LDMP )  {  debugexit(fnam); } 

  // To do:
  // Determine which survey(s) correspond to the fieldgroups, 
  // and mark them so that these surveys are excluded from SURVEYGROUP.
  //  SAMPLE_INFO.SURVEYFLAG[ID] = IFLAG_FIELDGROUP ;

  return ;

} // end set_FIELDGROUP_biasCor

// ==========================================
void  set_SURVEYGROUP_biasCor(void) {

  // Created Aug 22 2016
  // parse user-input surveygroup_biascor, and set SAMPLE_BIASCOR arrays.
  // If any surveys are missing from user input, append then as new
  // groups so that all surveys are included in a surveyGroup.
  //
  // May 29 2020: 
  //  + abort if NO data exists for survey in user-input surveygroup_biascor
  //

  int  LDMP   = 0 ;
  int  USE_SURVEYGROUP = INPUTS.use_surveyGroup_biasCor ;
  int debug_malloc = INPUTS.debug_malloc ;
  int  i, i2, NGRP, ID, NEVT ;
  char *ptrSURVEY[MXNUM_SAMPLE], *S ;
  char fnam[] = "set_SURVEYGROUP_biasCor" ;

  // ------------- BEGIN -------------

  // extract SURVEYGROUP sub strings (aug 18 2016)

  if ( USE_SURVEYGROUP ) {
    for(i=0; i < MXNUM_SAMPLE; i++ ) 
      { ptrSURVEY[i] = INPUTS_SAMPLE_BIASCOR.SURVEYGROUP_LIST[i] ; }

    splitString(INPUTS.surveyGroup_biasCor, COMMA, fnam, MXNUM_SAMPLE, // inputs
		&NGRP, ptrSURVEY ); // outputs
    INPUTS_SAMPLE_BIASCOR.NSURVEYGROUP_USR = NGRP ;
  }

  // convert each SURGROUP_LIST (string) into a list of IDSURVEYs

  // define temp string space for plus-separated strings.
  print_debug_malloc(+1*debug_malloc,fnam);
  char *ptrTmp[MXNUM_SAMPLE] ;
  for(i=0; i < MXNUM_SAMPLE; i++ ) 
    { ptrTmp[i] = (char*) malloc ( MXCHAR_CCID * sizeof(char) ) ;  }


  NGRP = INPUTS_SAMPLE_BIASCOR.NSURVEYGROUP_USR ;

  for(i=0; i < NGRP; i++ ) {

    // strip out OPTLIST option-string from () in SURVEYGROUP_LIST
    extractStringOpt(INPUTS_SAMPLE_BIASCOR.SURVEYGROUP_LIST[i],
		     INPUTS_SAMPLE_BIASCOR.SURVEYGROUP_OPTLIST[i] ); 

    splitString(INPUTS_SAMPLE_BIASCOR.SURVEYGROUP_LIST[i], 
		PLUS, fnam, MXNUM_SAMPLE, // (I) 
		&INPUTS_SAMPLE_BIASCOR.NSURVEY_PER_GROUP[i], ptrTmp ); // (O)

    // store integer IDSURVEY for each plus-separated SURVEY 
    for(i2=0; i2 < INPUTS_SAMPLE_BIASCOR.NSURVEY_PER_GROUP[i]; i2++ ) {
      ID = get_IDSURVEY(ptrTmp[i2]);
      if( ID < 0 ) {
	sprintf(c1err,"Undefined SURVEY = '%s'", ptrTmp[i2] );
	sprintf(c2err,"check SURVEYGROUP = '%s' ", 
		INPUTS_SAMPLE_BIASCOR.SURVEYGROUP_LIST[i] );
	errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
      }

      // May 29 2020: abort if there is no data in this requested sample
      NEVT = INFO_DATA.TABLEVAR.NSN_PER_SURVEY[ID];
      if ( NEVT == 0 && INPUTS.surveyGroup_biasCor_abortFlag ) {
        sprintf(c1err,"No data for requested SURVEY = %s(%d)", ptrTmp[i2],ID);
        sprintf(c2err,"Check input key surveygroup_biascor");
        errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
      }

  
      if ( LDMP ) {
	printf(" xxx %s: IGRP=%d i2=%d  IDSRVY=%3d  SURVEY=%s \n",
	       fnam, i, i2, ID, ptrTmp[i2] ); fflush(stdout);
      }

      INPUTS_SAMPLE_BIASCOR.IDSURVEYGROUP_LIST[i][i2] = ID ;
      SURVEY_INFO.SURVEYFLAG[ID] = USERFLAG_SURVEYGROUP_SAMPLE ;
    }

  } // end i loop over user-defined survey groups

  // -------------------------------------------
  // for each UN-USED survey, add a new SURVEYGROUP so that
  // every survey is in a group. Make sure to ignore survey 
  // that is already part of a FIELDGROUP.

  INPUTS_SAMPLE_BIASCOR.NSURVEYGROUP_TOT = 
    INPUTS_SAMPLE_BIASCOR.NSURVEYGROUP_USR ;

  for(ID=0; ID < MXIDSURVEY; ID++ ) {
    S = SURVEY_INFO.SURVEYDEF_LIST[ID] ;

    NEVT = INFO_DATA.TABLEVAR.NSN_PER_SURVEY[ID];

    if ( NEVT == 0 )
      { continue;  }
    if ( SURVEY_INFO.SURVEYFLAG[ID] == USERFLAG_SURVEYGROUP_SAMPLE ) 
      { continue ; }
    if ( SURVEY_INFO.SURVEYFLAG[ID] == AUTOFLAG_SURVEYGROUP_SAMPLE ) 
      { continue ; }     

    // add another survey group with only this one survey
    NGRP = INPUTS_SAMPLE_BIASCOR.NSURVEYGROUP_TOT ;
    if ( NGRP < MXNUM_SAMPLE ) {
      INPUTS_SAMPLE_BIASCOR.NSURVEY_PER_GROUP[NGRP] = 1 ;
      INPUTS_SAMPLE_BIASCOR.IDSURVEYGROUP_LIST[NGRP][0] = ID ;
      sprintf(INPUTS_SAMPLE_BIASCOR.SURVEYGROUP_LIST[NGRP],"%s", S);

      SURVEY_INFO.SURVEYFLAG[ID] = AUTOFLAG_SURVEYGROUP_SAMPLE ; 
      if ( NGRP==0 ) 
	{ sprintf(INPUTS.surveyGroup_biasCor, "%s",S); }
      else  { 
	strcat(INPUTS.surveyGroup_biasCor,",") ;
	strcat(INPUTS.surveyGroup_biasCor,S) ;
      }
    }
    INPUTS_SAMPLE_BIASCOR.NSURVEYGROUP_TOT++ ;

  } // end loop over IDSURVEY

  NGRP = INPUTS_SAMPLE_BIASCOR.NSURVEYGROUP_TOT ;
  if ( NGRP >= MXNUM_SAMPLE ) {
    sprintf(c1err,"NSURVEYGRPOUP=%d exceeds bound of MXNUM_SAMPLE=%d",
	    NGRP, MXNUM_SAMPLE );
    sprintf(c2err,"check samples." );
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  print_debug_malloc(-1*debug_malloc,fnam);
  for(i=0; i < MXNUM_SAMPLE; i++ )     { free(ptrTmp[i]); }

  return ;

} // end set_SURVEYGROUP_biasCor


// ====================================================
void sort_IDSAMPLE_biasCor_driver(void) {

  // Created Feb 2026
  //
  // Sort IDSAMPLE list in the following order:
  // * user-defined surveygroup_biascor
  // * user-defined fieldgroup_biascor
  // * zSPEC/zPHOT
  // * auto-defined surveys groups, in same order as in SURVEY.DEF
  //
  //  This sorting ensures that IDSAMPLE has the same meaning
  //  for any random simulation and any random subset of data.
  //  Reason is that order of data determines order of IDSAMPLE,
  //  and it is thus random.

  int IVAR_OPT_PHOTOZ = INFO_DATA.TABLEVAR.IVAR_OPT_PHOTOZ ;
  int NSORT;
  char fnam[] = "sort_IDSAMPLE_biasCor_driver" ; (void)fnam;

  // ------------ BEGIN ----------------

  sort_IDSAMPLE_biasCor_init();

  if ( IVAR_OPT_PHOTOZ < 0 ) {
      //  sort ignoring zSPEC/zPHOT 
      NSORT = sort_IDSAMPLE_biasCor_exec(0, "");
  }
  else  {
    // sort including zSPEC/zPHOT
    NSORT = sort_IDSAMPLE_biasCor_exec(0,     "zSPEC"); // zSPEC subsets first
    NSORT = sort_IDSAMPLE_biasCor_exec(NSORT, "zPHOT"); // ... then zPHOT
  }

  sort_IDSAMPLE_biasCor_check();
  return ;

} // end sort_IDSAMPLE_biasCor_driver


void sort_IDSAMPLE_biasCor_init(void) {

  // Created Feb 2026: prepare for sorting IDSAMPLEs

  int NSN_ALL = INFO_DATA.TABLEVAR.NSN_ALL;
  int ID=0, ID2=0, isn;
  bool ISGRP0, ISGRP2, SMATCH ;
  char *s0, *s2, *f0, *f2 ;
  char fnam[] = "sort_IDSAMPLE_biasCor_init" ;

  // ---------- BEGIN -----------

  // load SAMPLE_BIASCOR_TEMP that will be stable during 'exec' process of sorting SAMPLE_BIASCOR

  for(ID=0; ID < NSAMPLE_BIASCOR; ID++ ) {
    if ( SAMPLE_BIASCOR[ID].IFLAG_ORIGIN == USERFLAG_IGNORE_SAMPLE ) { continue; }  
    copy_IDSAMPLE_biasCor(&SAMPLE_BIASCOR[ID], &SAMPLE_BIASCOR_TEMP[ID2]);
    ID2++ ;
  }
  NSAMPLE_BIASCOR      = ID2; // udpate to account for user exclusion
    

  // store pre-sorted IDSAMPLE per SN in temp list to avoid confusion
  // during sorting
  int MEMS = NSN_ALL * sizeof(short int);
  INFO_DATA.TABLEVAR.IDSAMPLE_TEMP      = (short int *) malloc(MEMS);
  for ( isn=0; isn < NSN_ALL; isn++ )
    { INFO_DATA.TABLEVAR.IDSAMPLE_TEMP[isn] = INFO_DATA.TABLEVAR.IDSAMPLE[isn] ; }


  // Jan 2020: abort if some SURVEY events are part of a FIELDGROUP,
  //           and some events are not.
  //   e..g, if DES and DES(C3+X3) are defined, ABORT.
  // Thus this double for-loop is just a sanity check.
  for(ID=0; ID < NSAMPLE_BIASCOR; ID++ ) {
    for(ID2=0; ID2<NSAMPLE_BIASCOR; ID2++ ) {
      if ( ID == ID2 ) { continue ; } 
      f0     = SAMPLE_BIASCOR[ID].NAME_FIELDGROUP ;
      f2     = SAMPLE_BIASCOR[ID2].NAME_FIELDGROUP ;
      s0     = SAMPLE_BIASCOR[ID].NAME_SURVEYGROUP ;  
      s2     = SAMPLE_BIASCOR[ID2].NAME_SURVEYGROUP ;  
      SMATCH = strcmp(s0,s2) == 0 ;
      ISGRP0 = !IGNOREFILE(f0);      ISGRP2 = !IGNOREFILE(f2);

      if ( !ISGRP0 && ISGRP2 && SMATCH ) {
	print_preAbort_banner(fnam);
	printf("  ID[0,2] = %d %d \n", ID, ID2);
	printf("  NAME_FIELDGROUP[0,2]  = %s  %s \n", f0, f2);
	printf("  NAME_SURVEYGROUP[0,2] = %s  %s \n", s0, s2);
	printf("  ISGRP0=%d  ISGRP2=%d SMATCH=%d \n",
	       ISGRP0, ISGRP2, SMATCH);

	sprintf(c1err,"Found %s events NOT in FIELDGROUP", s0);
        sprintf(c2err,"Define all fields in fieldgroup_biascor key.");
        errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);

      }
    }
  }

  return;
} // end sort_IDSAMPLE_biasCor_init 


void sort_IDSAMPLE_biasCor_check(void) {

  // Created Feb 2026: called after sorting to check for problems and free memory

  int NSN_ALL = INFO_DATA.TABLEVAR.NSN_ALL;
  int isn, ID, NERR=0, NUPD_SORT, NERR_PER_IDSAMPLE[MXNUM_SAMPLE] ;
  int NPRINT_MAX = 50 ;
  char fnam[] = "sort_IDSAMPLE_biasCor_check" ;

  // ---------- BEGIN -----------

  for(ID=0; ID < MXNUM_SAMPLE; ID++ ) { NERR_PER_IDSAMPLE[ID] = 0; }

  for(isn=0; isn < NSN_ALL ; isn++ ) {
    ID = INFO_DATA.TABLEVAR.IDSAMPLE[isn] ;    
    NUPD_SORT = INFO_DATA.TABLEVAR.NUPD_SORT_IDSAMPLE[isn] ;
    if ( ID >= 0 && NUPD_SORT !=1 )  { 
      NERR++ ; 
      NERR_PER_IDSAMPLE[ID]++ ;
      if ( NERR < NPRINT_MAX ) {
	printf(" xxx %s: NUPD_SORT=%d for SNID=%s  IDSAMPLE=%d  \n",
	       fnam, NUPD_SORT, INFO_DATA.TABLEVAR.name[isn], ID);
	fflush(stdout);
      }
    }
  }

  if ( NERR > 0 ) {
    print_preAbort_banner(fnam);
    for(ID=0; ID < MXNUM_SAMPLE; ID++ ) {
      if ( NERR_PER_IDSAMPLE[ID] > 0 ) {
	printf("\t NERR[IDSAMPLE=%2d] = %d \n", ID, NERR_PER_IDSAMPLE[ID] );
      }
    }
    sprintf(c1err,"Found %d (of %d) events with sort_IDSAMPLE problem; ", NERR, NSN_ALL);
    sprintf(c2err,"Something is wrong with sort_IDSAMPLE code.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }

  // free temp allocation of IDSAMPLE vs. SN
  free(INFO_DATA.TABLEVAR.IDSAMPLE_TEMP);


  return;

} // end sort_IDSAMPLE_biasCor_check


// ======================================================
int sort_IDSAMPLE_biasCor_exec(int NSORT_START, char *SAMPLE_SUBSTR ) {

  // Aug 26 2016 [and refactored Feb 2026]
  // execute the sorting for IDSAMPLE names containing string *SAMPLE_SUBSTR
  //
  //

  int ID, ID2, IDSURVEY,  NSORT=NSORT_START  ;
  int NCOPY[MXNUM_SAMPLE], IDMAP_SORT[MXNUM_SAMPLE];
  int igrp, NGRP_USR,  FLAG ; 
  char *s1, *s2, *f0, *NAME ;
  bool SMATCH, NOGRP, DO_COPY, MATCH_SUBSTR ;
  int LDMP = 0 ;
  char fnam[] = "sort_IDSAMPLE_biasCor_exec" ;

  // ---------------- BEGIN ---------------

  fprintf(FP_STDOUT, "  %s with NSORT_START=%d and SAMPLE_SUBSTR='%s' \n", 
	 fnam, NSORT_START, SAMPLE_SUBSTR );

  for ( ID=0; ID < MXNUM_SAMPLE; ID++ ) { IDMAP_SORT[ID] = -9; }

  // copy pre-sorted struct into SAMPLE_BIASCOR_TEMP
  ID2 = 0;
  bool SELECT_SUBSTR = (strlen(SAMPLE_SUBSTR) > 0 ) ; // select IDSAMPLEs with this subtring

  for(ID=0; ID < NSAMPLE_BIASCOR; ID++ ) {

    NAME = SAMPLE_BIASCOR_TEMP[ID].NAME ;
    MATCH_SUBSTR = strstr(NAME,SAMPLE_SUBSTR) != NULL ; // substring match

    NCOPY[ID] = 0; // default is to use all IDsamples

    if ( SELECT_SUBSTR && !MATCH_SUBSTR ) { 
      NCOPY[ID] = -9;  // flag to ignore this ID because it does not match substring
    }
    ID2++ ;
  }


  if ( LDMP ) {
    printf("\n xxx ---------- Start DUMP for %s ---------------- \n", fnam);
    dump_SAMPLE_INFO(EVENT_TYPE_DATA);
  }


  // start with user-defined survey groups, in the order
  // given by the user

  NGRP_USR = INPUTS_SAMPLE_BIASCOR.NSURVEYGROUP_USR ;
  for(igrp=0; igrp < NGRP_USR; igrp++ ) {
    s1 = INPUTS_SAMPLE_BIASCOR.SURVEYGROUP_LIST[igrp];
    for(ID=0; ID < NSAMPLE_BIASCOR; ID++ ) {
      if ( NCOPY[ID] < 0 ) { continue; }
      s2      = SAMPLE_BIASCOR_TEMP[ID].NAME_SURVEYGROUP ;
      NAME    = SAMPLE_BIASCOR_TEMP[ID].NAME ;
      f0      = SAMPLE_BIASCOR_TEMP[ID].NAME_FIELDGROUP;  
      SMATCH  = strcmp(s1,s2)==0;  // matches survey group
      NOGRP   = IGNOREFILE(f0);    // not a field group
      DO_COPY = SMATCH && NOGRP;   
      if ( DO_COPY ) {
	copy_IDSAMPLE_biasCor(&SAMPLE_BIASCOR_TEMP[ID], 
			      &SAMPLE_BIASCOR[NSORT]);
	
	if ( LDMP ) {
	  printf(" 0. xxx copy USER-SURVEYGROUP ID=%d --> %d (%s)\n", 
		 ID, NSORT, NAME );
	}

	IDMAP_SORT[ID]=NSORT;  NSORT++ ;  NCOPY[ID]++ ;  
      }
    }
  }  // end i loop over user-define survey groups


  // check user-defined field groups
  NGRP_USR = INPUTS_SAMPLE_BIASCOR.NFIELDGROUP_USR ;
  for(igrp=0; igrp < NGRP_USR; igrp++ ) {
    s1 = INPUTS_SAMPLE_BIASCOR.FIELDGROUP_LIST[igrp];
    for(ID=0; ID < NSAMPLE_BIASCOR; ID++ ) {
      if ( NCOPY[ID] < 0 ) { continue; }
      s2   = SAMPLE_BIASCOR_TEMP[ID].NAME_FIELDGROUP ;
      NAME = SAMPLE_BIASCOR_TEMP[ID].NAME ;
      if ( strcmp(s1,s2)==0 ) {
	copy_IDSAMPLE_biasCor(&SAMPLE_BIASCOR_TEMP[ID], 
			      &SAMPLE_BIASCOR[NSORT]);

	if ( LDMP ) {
	  printf(" 1. xxx copy USER-FIELDGROUP  ID=%d --> %d (%s) \n", 
		 ID, NSORT, NAME);
	}
	IDMAP_SORT[ID]=NSORT;  NSORT++ ;  NCOPY[ID]++ ;
      }
    }
  }  // end i loop over user-define field groups


  // add auto-generated survey groups, 
  //  in order given in SURVEY.DEF file

  for(IDSURVEY=0; IDSURVEY < MXIDSURVEY; IDSURVEY++ ) {

    // check only those surveys which are auto-generated
    FLAG = SURVEY_INFO.SURVEYFLAG[IDSURVEY] ;
    if ( FLAG != AUTOFLAG_SURVEYGROUP_SAMPLE ) { continue ; }

    s1 = SURVEY_INFO.SURVEYDEF_LIST[IDSURVEY];
    for(ID=0; ID < NSAMPLE_BIASCOR; ID++ ) {

      if ( NCOPY[ID] < 0 ) { continue; }
      // skip surveys that are part of FIELDGROUP
      FLAG = SAMPLE_BIASCOR_TEMP[ID].IFLAG_ORIGIN ;
      if ( FLAG == USERFLAG_FIELDGROUP_SAMPLE)	{ continue ; }

      s2   = SAMPLE_BIASCOR_TEMP[ID].NAME_SURVEYGROUP ;
      NAME = SAMPLE_BIASCOR_TEMP[ID].NAME ;

      if ( strcmp(s1,s2) == 0 ) {
	copy_IDSAMPLE_biasCor(&SAMPLE_BIASCOR_TEMP[ID], 
			      &SAMPLE_BIASCOR[NSORT]);
	if ( LDMP ) {
	  printf(" 2. xxx copy AUTO-SURVEYGROUP ID=%d --> %d (%s) \n", 
		 ID, NSORT, NAME ); fflush(stdout);
	}
	IDMAP_SORT[ID]=NSORT;  NSORT++ ;  NCOPY[ID]++ ;
      }
    } // end IDSAMPLE loop

  }   // end IDSURVEY


  // ------- check that each sample was copied once and only once.
  for(ID=0; ID < NSAMPLE_BIASCOR; ID++ ) {
    if ( NCOPY[ID] < 0 ) { continue; }
    if ( NCOPY[ID] != 1 ) {
      sprintf(c1err,"IDSAMPLE=%d(%s) copied %d times.",
	      ID, SAMPLE_BIASCOR_TEMP[ID].NAME, NCOPY[ID] );
      sprintf(c2err,"but should be copied once (NSAMPLE_BIASCOR=%d, NSORT=%d)",
	      NSAMPLE_BIASCOR, NSORT );
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }
  }


  // ---------------------------------------------
  // remap all of the IDSAMPLE tags for the data
  int isn  ;

  for(isn=0; isn < INFO_DATA.TABLEVAR.NSN_ALL ; isn++ ) {
    ID = INFO_DATA.TABLEVAR.IDSAMPLE_TEMP[isn] ; // pre-sorted IDSAMPLE
    if ( ID             < 0 ) { continue ; }
    if ( NCOPY[ID]      < 0 ) { continue; }

    INFO_DATA.TABLEVAR.IDSAMPLE[isn] = IDMAP_SORT[ID]; // update with sorted sample
    INFO_DATA.TABLEVAR.NUPD_SORT_IDSAMPLE[isn]++ ;     // flag that this event is sorted
  }

  if ( LDMP  ) 
    { printf(" xxx ----- END DUMP for %s --------- \n\n", fnam); }


  return NSORT ;

} // end sort_IDSAMPLE_biasCor_exec


// ======================================================
void copy_IDSAMPLE_biasCor(SAMPLE_INFO_DEF *S1, SAMPLE_INFO_DEF *S2) {

  // Copy contents of struct S1 into struct S2.

  int  ipar ;
  char fnam[] = "copy_IDSAMPLE_biasCor" ;  (void)fnam;

  // -------------- BEGIN -------------
  
  sprintf(S2->NAME_FIELDGROUP,  "%s", S1->NAME_FIELDGROUP ) ;
  sprintf(S2->NAME_SURVEYGROUP, "%s", S1->NAME_SURVEYGROUP ) ;
  sprintf(S2->STRINGOPT,        "%s", S1->STRINGOPT ) ;
  sprintf(S2->NAME,             "%s", S1->NAME ) ;
  S2->IS_PHOTOZ = S1->IS_PHOTOZ ;


  S2->NSN[EVENT_TYPE_DATA]    = S1->NSN[EVENT_TYPE_DATA] ;
  S2->NSN[EVENT_TYPE_BIASCOR] = S1->NSN[EVENT_TYPE_BIASCOR] ;
  S2->NSN[EVENT_TYPE_CCPRIOR] = S1->NSN[EVENT_TYPE_CCPRIOR] ;

  S2->zMIN_DATA = S1->zMIN_DATA ;
  S2->zMAX_DATA = S1->zMAX_DATA ;

  S2->RANGE_REDSHIFT[0] = S1->RANGE_REDSHIFT[0] ;
  S2->RANGE_REDSHIFT[1] = S1->RANGE_REDSHIFT[1] ;
  S2->BINSIZE_REDSHIFT  = S1->BINSIZE_REDSHIFT ;

  for(ipar=0; ipar < NLCPAR; ipar++ ) 
    { S2->BINSIZE_FITPAR[ipar] = S1->BINSIZE_FITPAR[ipar] ; }

  //  S2->DOFLAG_SELECT  = S1->DOFLAG_SELECT  ;
  S2->DOFLAG_BIASCOR = S1->DOFLAG_BIASCOR ;
  S2->IFLAG_ORIGIN   = S1->IFLAG_ORIGIN ;

  return ;

} // end copy_IDSAMPLE_biasCor


// ==========================================
void dump_SAMPLE_INFO(int EVENT_TYPE) {

  // Dump SAMPLE_INFO structure.
  // Input EVENT_TYPE --> "DATA" or "BIASCOR"  or  "CCPRIOR"
  //
  // Mar 22 2018: 
  //  + for BIASCOR or CCPRIOR, abort if any sample has zero event.
  //  + allow some CCPRIOR samples to have NEVT=0 (e.g., spec subsets)
  //
  // Jun 6 2019: change argument from *what to integer event type

  char *STRTYPE    = STRING_EVENT_TYPE[EVENT_TYPE];
  int  IS_DATA     = (EVENT_TYPE == EVENT_TYPE_DATA);
  int  IS_BIASCOR  = (EVENT_TYPE == EVENT_TYPE_BIASCOR);
  int  N           = NSAMPLE_BIASCOR;

  int  NOBIASCOR, NEVT, i;
  int  NZERR=0, NSAMPLE_ZERO=0, ABORT_ON_NEVTZERO=0;
  char *NAME, Nstring[60], zString[60] ;
  char fnam[] = "dump_SAMPLE_INFO" ;

  // -------- BEGIN ----------
  
  fprintf(FP_STDOUT,"  SAMPLE_INFO DUMP for %s: \n", STRTYPE )    ;

  if ( IS_BIASCOR ) { ABORT_ON_NEVTZERO=1; }
  for(i=0; i < N; i++ )  { 

    NEVT = SAMPLE_BIASCOR[i].NSN[EVENT_TYPE] ; 

    NAME      = SAMPLE_BIASCOR[i].NAME ;
    NOBIASCOR = ( SAMPLE_BIASCOR[i].DOFLAG_BIASCOR == 0 );
    if ( NEVT == 0 ) { NSAMPLE_ZERO++; }

    sprintf(Nstring,"N%-7.7s=%6d", STRTYPE, NEVT);
    if ( NOBIASCOR && !IS_DATA ) { sprintf(Nstring,"No %s", STRTYPE); }

    sprintf(zString,"%.3f<z<%.3f", 
	    SAMPLE_BIASCOR[i].zMIN_DATA, SAMPLE_BIASCOR[i].zMAX_DATA );

    if( SAMPLE_BIASCOR[i].zMAX_DATA < SAMPLE_BIASCOR[i].zMIN_DATA ) { NZERR++; }
    // print one-line summary per SAMPLE
    fprintf(FP_STDOUT,"  IDSAMPLE=%2d --> %-40.40s  (%s, %s)\n",
	   i, NAME, Nstring, zString );  

    // printf(" xxx %s: IDSURVEY = %d \n", fnam, SAMPLE_BIASCOR[i].IDSURVEY);
  }

  if ( NZERR > 0 ) {
    sprintf(c1err,"zMAX < zMIN for %d IDSAMPLEs", NZERR);
    sprintf(c2err,"See IDSAMPLE dump above.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  if ( ABORT_ON_NEVTZERO && NSAMPLE_ZERO ) {
    sprintf(c1err,"%d of %d SAMPLES have zero events.", NSAMPLE_ZERO,N);
    sprintf(c2err,"Check %s sample.", STRTYPE );
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);     
  }

  fflush(FP_STDOUT);

  return ;

} // end dump_SAMPLE_INFO


// ====================================================================
void match_fieldGroup(char *SNID, char *FIELD, 
		      char *FIELDGROUP, char *STRINGOPT ) {

  // for input *FIELD, return *FIELDGROUP for which *FIELD matches.
  // *SNID is the SN name, and is used only for error messages.

  int  NFIELDGROUP         = INPUTS_SAMPLE_BIASCOR.NFIELDGROUP_USR ;
  int  USE_FIELDLIST       = INPUTS.use_fieldList_biasCor ;  // Jun 2026
  bool HAS_PLUS            = (strstr(FIELD,"+") != NULL) ;

  bool MATCH_FIELDNAME, MATCH_EXACT_GRP, REQUIRE_MATCH_EXACT=false;
  int  NMATCH_TOT, NMATCH_FIELD, igroup, NFIELD_OVP, ifield ;
  char *FTMP_GRP, *FTMP_EVT, fieldList[MXFIELD_OVERLAP][MXCHAR_CCID] ;

  int LDMP = 0; // ( strcmp(SNID,"234490") == 0 );
  char fnam[] = "match_fieldGroup" ;

  // ----------- BEGIN ------------

  NMATCH_TOT = 0 ;

  sprintf(FIELDGROUP, "NONE" );
  STRINGOPT[0] = 0 ;
  if ( strcmp(FIELD,"NONE") == 0 ) { return ; }

  if ( ONE_SAMPLE_BIASCOR ) { return ; }


  // - - - - - - - - - -
  // Jun 2026: check for exact match requirement
  if ( USE_FIELDLIST )  { REQUIRE_MATCH_EXACT = true ; }

  for(igroup=0; igroup < NFIELDGROUP; igroup++ ) {
    MATCH_EXACT_GRP = INPUTS_SAMPLE_BIASCOR.FIELDGROUP_MATCH_EXACT[igroup];
    FTMP_GRP        = INPUTS_SAMPLE_BIASCOR.FIELDGROUP_LIST[igroup] ;
    if ( MATCH_EXACT_GRP ) {
      if ( strcmp(FIELD,FTMP_GRP) == 0 ) { REQUIRE_MATCH_EXACT = true; }
    }
  }

  // - - - - - - -

  // get list of all overlapping fields (separated by '+')
  if ( HAS_PLUS && !REQUIRE_MATCH_EXACT ) {
    char *ptrFlist[MXFIELD_OVERLAP];

    for(ifield=0; ifield<MXFIELD_OVERLAP; ifield++ ) 
      { ptrFlist[ifield] = fieldList[ifield] ;  } 

    splitString(FIELD, PLUS, fnam, MXFIELD_OVERLAP, &NFIELD_OVP, ptrFlist ); 
  }
  else {
    // just one field; no overlaps
    NFIELD_OVP = 1 ;
    sprintf(fieldList[0],"%s", FIELD);
  }

  // if(NFIELD_OVP>1) {printf(" xxx ---------------- \n"); fflush(stdout);}

  for(igroup=0; igroup < NFIELDGROUP; igroup++ ) {
    FTMP_GRP        = INPUTS_SAMPLE_BIASCOR.FIELDGROUP_LIST[igroup] ;
    MATCH_EXACT_GRP = INPUTS_SAMPLE_BIASCOR.FIELDGROUP_MATCH_EXACT[igroup];

    // if this group requires exact match, don't allow other fields to match substrings
    if ( MATCH_EXACT_GRP && !REQUIRE_MATCH_EXACT ) { continue; }

    NMATCH_FIELD=0;

    // check if any overlap field matches FIELDGROUP
    for(ifield = 0; ifield < NFIELD_OVP; ifield++ ) {
            
      FTMP_EVT = fieldList[ifield];
      
      if ( REQUIRE_MATCH_EXACT ) 
	{ MATCH_FIELDNAME = ( strcmp(FTMP_GRP,FTMP_EVT) == 0 ) ; }      
      else 
	{ MATCH_FIELDNAME = ( strstr(FTMP_GRP,FTMP_EVT)!=NULL  || strstr(FTMP_EVT,FTMP_GRP)!=NULL ); }

      if ( LDMP ) {
	printf(" xxx %s: igroup=%d(%-20.20s) ifield=%d(%-20.20s)  MATCH_FIELDNAME=%d \n",
	       fnam,  igroup, FTMP_GRP,   ifield, FTMP_EVT, MATCH_FIELDNAME);
      }

      if ( MATCH_FIELDNAME ) {

	// for field-overlap, first fieldGroup match has priority.
	if( NMATCH_TOT==0 ) { 
	  sprintf(FIELDGROUP, "%s", FTMP_GRP);  
	  sprintf(STRINGOPT,  "%s", INPUTS_SAMPLE_BIASCOR.FIELDGROUP_OPTLIST[igroup]);
	}

	NMATCH_TOT++ ;
	NMATCH_FIELD++;   
      }

    } // end ifield
  } // end igroup
  

  // abort on ambiguous match
  if ( NMATCH_TOT > 1  && NFIELD_OVP==1 ) {
    print_preAbort_banner(fnam);
    fprintf(FP_STDOUT, "  fieldgroup_biasCor = '%s' \n", 
	    INPUTS.fieldGroup_biasCor);
    for(igroup=0; igroup < NFIELDGROUP ; igroup++ ) {
      FTMP_GRP = INPUTS_SAMPLE_BIASCOR.FIELDGROUP_LIST[igroup] ;
      fprintf(FP_STDOUT,"  FIELDGROUP(%d) = '%s' \n", igroup, FTMP_GRP);
    }
    sprintf(c1err,"Invalid NMATCH_TOT=%d for CID=%s",   NMATCH_TOT, SNID );
    sprintf(c2err,"FIELD='%s' and FIELDGROUP list", FIELD);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  return ;

} // end match_fieldGroup


void match_surveyGroup(char *SNID, int IDSURVEY, 
		       char *SURVEYGROUP, char *STRINGOPT ) {

  // Created Aug 19 2016
  // for input IDSURVEY, return *SURVEYGROUP for which IDSURVEY matches.
  // *SNID is the SN name, and is used only for error messages.

  int  NMATCH_TOT, igroup, i2, IDSURVEY_TMP ;
  int  NSURVEYGROUP = INPUTS_SAMPLE_BIASCOR.NSURVEYGROUP_TOT ;
  char *STMP ;
  char fnam[] = "match_surveyGroup" ;

  // ----------- BEGIN ------------

  NMATCH_TOT = 0 ;
  sprintf(SURVEYGROUP, "NONE" );
  STRINGOPT[0] = 0 ;

  if ( ONE_SAMPLE_BIASCOR ) { return ; }

  for(igroup=0; igroup < NSURVEYGROUP; igroup++ ) {

    for(i2=0; i2 < INPUTS_SAMPLE_BIASCOR.NSURVEY_PER_GROUP[igroup]; i2++ ) {
      IDSURVEY_TMP = INPUTS_SAMPLE_BIASCOR.IDSURVEYGROUP_LIST[igroup][i2] ;
      if ( IDSURVEY == IDSURVEY_TMP ) {
	NMATCH_TOT++ ; 
	sprintf(SURVEYGROUP, "%s", 
		INPUTS_SAMPLE_BIASCOR.SURVEYGROUP_LIST[igroup] ) ;
	sprintf(STRINGOPT,   "%s", 
		INPUTS_SAMPLE_BIASCOR.SURVEYGROUP_OPTLIST[igroup] );
      }
    }
  } // end igroup

  
  // abort on ambiguous match
  if ( NMATCH_TOT != 1 ) {
    print_preAbort_banner(fnam);
    printf("  NSURVEYGROUP = %d \n", NSURVEYGROUP );
    printf("  surveygroup_biasCor = '%s' \n", INPUTS.surveyGroup_biasCor);
    for(igroup=0; igroup < NSURVEYGROUP ; igroup++ ) {
      STMP = INPUTS_SAMPLE_BIASCOR.SURVEYGROUP_LIST[igroup] ;
      printf("  SURVEYGROUP(%d) = '%s' \n", igroup, STMP);
    }
    sprintf(c1err,"Invalid NMATCH_TOT=%d for CID=%s",   NMATCH_TOT, SNID );
    sprintf(c2err,"IDSURVEY=%d(%s)", 
	    IDSURVEY, SURVEY_INFO.SURVEYDEF_LIST[IDSURVEY] );
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  return ;

} // end match_surveyGroup


int get_IDSAMPLE(int IDSURVEY, bool IS_PHOTOZ, 
		 char *FIELDGROUP, char *SURVEYGROUP,
		 int DUMPFLAG ) {

  // Created July 2016
  // Utility to return IDSAMPLE for inputs
  //  IDSURVEY   : survey ID
  //  OPT_PHOTOZ : 0=>zSPEC  >0 ==> zPHOT  
  //  FIELDGROUP 
  //  SURVEYGROUP
  //
  // Used to label IDSAMPLE for data, biasCor and CCprior.

  int N = NSAMPLE_BIASCOR ;
  int  MATCH_FIELDGROUP, MATCH_SURVEYGROUP, MATCH_PHOTOZ, MATCH_OR, MATCH_FINAL,  i ;
  int  CHECK_FIELDGROUP  = ( IGNOREFILE(FIELDGROUP)  == 0 ) ;
  int  CHECK_SURVEYGROUP = ( IGNOREFILE(SURVEYGROUP) == 0 ) ;
  bool  IS_PHOTOZ_TMP ;
  char *FIELDGROUP_TMP, *SURVEYGROUP_TMP, *NAME ;
  char *SURVEYDEF = SURVEY_INFO.SURVEYDEF_LIST[IDSURVEY] ;
  char fnam[] = "get_IDSAMPLE" ;

  // ----------- BEGIN ------------

  // check option to lump all surveys & fields together
  if ( ONE_SAMPLE_BIASCOR ) { return 0; }

  /* xxx maybe add this back later if FIELDGROUP survey is identified
  // abort on invalid option to check both FIELDGROUP & SURVEYGROUP
  if ( CHECK_FIELDGROUP && CHECK_SURVEYGROUP ) { 
    print_preAbort_banner(fnam);
    printf("  Input IDSURVEY    = %d (%s) \n", IDSURVEY, SURVEYDEF );
    printf("  Input FIELDGROUP  = %s \n", FIELDGROUP );
    printf("  Input SURVEYGROUP = %s \n", SURVEYGROUP );
    sprintf(c1err,"Invalid check on FIELDGROUP & SURVEYGROUP");
    sprintf(c2err,"Check surveygroup_biascor and fieldgroup_biascor keys");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }
  xxxx */

  if ( DUMPFLAG ) { 
    printf(" xxx ----------- %s DUMP ---------------- \n", fnam );
    printf(" xxx Inputs: IDSURVEY=%d  FIELDGROUP=%s  SURVEYGROUP=%s\n",
	   IDSURVEY, FIELDGROUP, SURVEYGROUP ); fflush(stdout);
  }

  // -----------------------------
  // check for survey/fieldGroup
  for(i=0; i < N; i++ ) {

    NAME              = SAMPLE_BIASCOR[i].NAME ;
    FIELDGROUP_TMP    = SAMPLE_BIASCOR[i].NAME_FIELDGROUP ;
    SURVEYGROUP_TMP   = SAMPLE_BIASCOR[i].NAME_SURVEYGROUP ;
    IS_PHOTOZ_TMP     = SAMPLE_BIASCOR[i].IS_PHOTOZ ;

    // check matches
    MATCH_FIELDGROUP  = 0;
    MATCH_SURVEYGROUP = 0 ; 

    if ( CHECK_FIELDGROUP ) 
      { MATCH_FIELDGROUP  = (strcmp(FIELDGROUP_TMP,FIELDGROUP) == 0); }
    else if ( CHECK_SURVEYGROUP )
      { MATCH_SURVEYGROUP = (strcmp(SURVEYGROUP_TMP,SURVEYGROUP) == 0); }
   
    MATCH_PHOTOZ = (IS_PHOTOZ_TMP == IS_PHOTOZ ) ;


    // abort if both match
    if ( MATCH_FIELDGROUP && MATCH_SURVEYGROUP ) { 
      print_preAbort_banner(fnam);
      printf("  Input IDSURVEY    = %d (%s) \n",  IDSURVEY, SURVEYDEF );
      printf("  Input FIELDGROUP  = %s \n",  FIELDGROUP );
      printf("  Input SURVEYGROUP = %s \n",  SURVEYGROUP );
      printf("  Matches FIELDGROUP[%d]  = %s \n",  i, FIELDGROUP_TMP );
      printf("  Matches SURVEYGROUP[%d] = %s \n",  i, SURVEYGROUP_TMP );
      sprintf(c1err,"Invalid match to both FIELD & SURVEY group");
      sprintf(c2err,"Check surveygroup_biascor and fieldgroup_biascor keys");
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }

    MATCH_OR    = ( MATCH_FIELDGROUP || MATCH_SURVEYGROUP ) ;
    MATCH_FINAL = ( MATCH_OR && MATCH_PHOTOZ ) ;

    if ( DUMPFLAG ) { 
      printf(" xxx %s DUMP for IDSAMPLE=%d  %s  \n", fnam, i, NAME);
      printf(" xxx    GRP_TMP[FLD,SRV]=%s,%s  " 
	     "MATCH[FLD,SRV | OR&PHOTOZ=FINAL] = [ %d,%d | %d&%d -> %d ] \n",
	     FIELDGROUP_TMP, SURVEYGROUP_TMP, 
	     MATCH_FIELDGROUP, MATCH_SURVEYGROUP, MATCH_OR, MATCH_PHOTOZ, MATCH_FINAL ) ;
      printf(" xxx    IS_PHOTOZ(EVENT, BCOR -> MATCH) = %d , %d -> %d \n",
	     IS_PHOTOZ, IS_PHOTOZ_TMP, MATCH_PHOTOZ);

      fflush(stdout);
    }

    if ( MATCH_FINAL ) { return i; }
  }

  return(-9);

} // end get_IDSAMPLE

int get_IDFIELD(char *FIELD) {

  // Created Nov 17 2024
  // Return sparse index for input *FIELD.
  
  int i, ID = -9;
  char fnam[] = "get_IDFIELD" ;  (void)fnam;

  for(i=0; i < INFO_DATA.NFIELD_TOT; i++ ) {
    if ( strcmp(FIELD,INFO_DATA.FIELD_LIST[i]) == 0 ) { ID = i; }
  }

  return ID;
  
} // end get_IDFIELD

// =========================================================
void prepare_biasCor(void) {

  // Created Jan 2016
  // If simFile is not null, then prepare mB bias correction vs. z
  // for SNIa.
  //  -> read simFile
  //  -> make map of mB-SIM_mB vs redshift
  //
  // Jun 2 2016: call sigInt_biasCor BEFORE makeMape_fitPar
  // Jan 16 2018: force correct value for INPUTS.fitflag_sigmb = 2 
  //
  // Oct 24 2019: 
  //  + refactor to define NDIM_BIASCOR and global INFO_BIASCOR.NDIM.
  //    Print more sensible messages with appropriate 1D,5D,6D,7D.
  //
  // Dec 11 2019: fix to work with DOCOR_1D5DCUT
  //
  // Feb 5 2020: if > 5 SIM_gammaDM bins, do NOT add another dimension
  // Jun 25 2020: if INPUTS.fitflag_sigmb=0, leave it at zero
  // Dec 21 2020: check option to NOT require valid biasCor 

  int INDX, IDSAMPLE, SKIP, NSN_DATA, CUTMASK, ievt ;
  int  NBINm = INPUTS.nbin_logmass;
  int  NBINg = 0; // is set below 
  int  OPTMASK        = INPUTS.opt_biasCor ;

  int  EVENT_TYPE         = EVENT_TYPE_BIASCOR;
  int  nfile_biasCor      = INPUTS.nfile_biasCor ;
  bool  DOCOR_1DZAVG      = ( OPTMASK & MASK_BIASCOR_1DZAVG  );
  bool  DOCOR_1DZWGT      = ( OPTMASK & MASK_BIASCOR_1DZWGT  );
  bool  DOCOR_1D5DCUT     = ( OPTMASK & MASK_BIASCOR_1D5DCUT );
  bool  DOCOR_MUCOVSCALE  = ( OPTMASK & MASK_BIASCOR_MUCOVSCALE);
  bool  DOCOR_MUCOVADD    = ( OPTMASK & MASK_BIASCOR_MUCOVADD);
  bool  DOCOR_5D          = ( OPTMASK & MASK_BIASCOR_5D      );
  bool  DOCOR_1D          = ( DOCOR_1DZAVG || DOCOR_1DZWGT || DOCOR_1D5DCUT);
  bool  IDEAL             = ( OPTMASK & MASK_BIASCOR_COVINT ) ;
  bool  DOCOR_MU          = ( OPTMASK & MASK_BIASCOR_MU ) ;
  bool  REQUIRE_VALID_BIASCOR = (OPTMASK & MASK_BIASCOR_noCUT) == 0 ;
  char *STRING_PARLIST    = INFO_BIASCOR.STRING_PARLIST;
  char txt_biasCor[40], *name  ;
  
  bool USEDIM_GAMMADM, USEDIM_LOGMASS;
  int NDIM_BIASCOR=0, ILCPAR_MIN, ILCPAR_MAX ;
  char fnam[] = "prepare_biasCor" ;

  // ------------- BEGIN -------------
  
  INFO_BIASCOR.NDIM = 0;
  INFO_BIASCOR.TABLEVAR.NSN_ALL       = 0 ;
  INFO_BIASCOR.TABLEVAR.NSN_PASSCUTS  = 0 ;
  INFO_BIASCOR.TABLEVAR.NSN_REJECT    = 0 ;
  INFO_BIASCOR.GAMMADM_OFFSET         = 0.0 ;
  INFO_BIASCOR.DUST_FLAG          = false ;

  NSN_DATA = INFO_DATA.TABLEVAR.NSN_ALL ;

  if (DOCOR_MUCOVADD) { // link MAD with MUCOVADD; doesnt work without MAD 
    INPUTS.opt_biasCor |= MASK_BIASCOR_MAD;
    if (INPUTS.ISMODEL_LCFIT_BAYESN){
      sprintf(c1err,"MUCOVADD not allowed for BAYESN");
      sprintf(c2err,"remove %d bit from opt_biascor",MASK_BIASCOR_MUCOVADD);
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
    }
  }


  if ( DOCOR_MU ) 
    { INFO_BIASCOR.ILCPAR_MIN = INDEX_mu; INFO_BIASCOR.ILCPAR_MAX = INDEX_mu;}
  else
    { INFO_BIASCOR.ILCPAR_MIN = 0; INFO_BIASCOR.ILCPAR_MAX = NLCPAR-1; }
  ILCPAR_MIN = INFO_BIASCOR.ILCPAR_MIN ;
  ILCPAR_MAX = INFO_BIASCOR.ILCPAR_MAX ;

  if ( nfile_biasCor == 0 ) { return ; }

  USE_EVENT_TYPE[EVENT_TYPE_BIASCOR] = true;
  SNTABLE_VERSION_PHOTOMETRY[0] = 0; // reset list of phot versions

  print_banner(fnam);

  print_biascor_options(); // print info for each bit, July 2022

  // read biasCor file
  read_simFile_biasCor();

  // check for BS21 model which has AV > 0
  set_DUST_FLAG_biasCor();

  // setup 5D bins 
  if ( DOCOR_5D || DOCOR_1D5DCUT ) {
    for(IDSAMPLE=0; IDSAMPLE < NSAMPLE_BIASCOR ; IDSAMPLE++ ) 
      { setup_CELLINFO_biasCor(IDSAMPLE); }
  }

  // B.P - will have to set alphabins = betabins = 1 when doing BAYESN
  // B.P Come back! 

  // - - - - - - - - - -
  if ( DOCOR_5D ) {  
    NDIM_BIASCOR = 5;  
    sprintf(STRING_PARLIST,"z,s,c,a,b");

    // if there are 2 gammaDM bins, automatically add this dimension
    // to biasCor; if more than 5 bins, assume it's a continuous 
    // distribution and do NOT add dimension to biasCor.
    // If >= 2 logMass bins, add this dimension to biasCor.

    NBINg = INFO_BIASCOR.BININFO_SIM_GAMMADM.nbin;
    USEDIM_GAMMADM = (NBINg > 1 && NBINg < 5);
    USEDIM_LOGMASS = (NBINm > 1 ) ;
    if ( USEDIM_GAMMADM ) { NDIM_BIASCOR++ ; }
    if ( USEDIM_LOGMASS ) { NDIM_BIASCOR++ ; }

    if ( USEDIM_GAMMADM && !USEDIM_LOGMASS ) 
      { sprintf(STRING_PARLIST,"z,s,c,a,b,g");  }
    if ( !USEDIM_GAMMADM && USEDIM_LOGMASS ) 
      { sprintf(STRING_PARLIST,"z,m,s,c,a,b"); }
    if ( USEDIM_GAMMADM && USEDIM_LOGMASS ) 
      { sprintf(STRING_PARLIST,"z,m,s,c,a,b,g"); }

    if ( DOCOR_MUCOVSCALE ) 
      { sprintf(txt_biasCor,"%dD+MUCOV", NDIM_BIASCOR); }
    else
      { sprintf(txt_biasCor,"%dD", NDIM_BIASCOR); }
  }
  else {
    NDIM_BIASCOR = 1; 
    sprintf(STRING_PARLIST,"z");
    if ( DOCOR_1DZAVG )   
      { sprintf(txt_biasCor,"1D (WGT=1)") ; }
    else if ( DOCOR_1DZWGT ) 
      { sprintf(txt_biasCor,"1D (WGT=1/COV)"); }
    else if ( DOCOR_1D5DCUT ) 
      { sprintf(txt_biasCor,"1D (WGT=1/COV,5DCUT)"); }
    else {
      sprintf(c1err,"Invalid opt_biascor=%d", OPTMASK );
      sprintf(c2err,"grep MASK_BIASCOR  SALT2mu.c | grep define ");
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }
  }

  if ( DOCOR_1D && DOCOR_5D ) {
    print_preAbort_banner(fnam);
    printf("  opt_biascor = %d \n", OPTMASK);
    printf("  DOCOR_1DZAVG=%d   DOCOR_1DZWGT=%d  DOCOR_1D5DCUT=%d \n",
	   DOCOR_1DZAVG, DOCOR_1DZWGT, DOCOR_1D5DCUT);

    sprintf(c1err,"Cannot do 1D and 5D biasCor (opt_biascor=%d).", OPTMASK);
    sprintf(c2err,"opt_biascor logic is messed up.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }
  
  fprintf(FP_STDOUT, "\n\t Use simulaton to interpolate %s biasCor\n", 
	 txt_biasCor);
  fprintf(FP_STDOUT, "\t\t (opt_biascor=%d, sigma_cell=%.2f)\n", 
	 OPTMASK, INPUTS.sigma_cell_biasCor);

  if ( !REQUIRE_VALID_BIASCOR ) {
    fprintf(FP_STDOUT,"\t Keep events without valid biasCor. \n");
  }

  fflush(FP_STDOUT);

  // -------------------------------------------
  int PS0 = INPUTS.prescale_biasCor[0];
  int PS1 = INPUTS.prescale_biasCor[1];
  if ( PS1 > 1 ) {
    fprintf(FP_STDOUT, "\t Apply pre-scale: select subset %d of %d \n", 
	    PS0, PS1);  
  }

  // Jan 16 2018: force correct option for log(sigma) term in chi2
  if ( INPUTS.fitflag_sigmb > 0 ) {
    if ( NDIM_BIASCOR >=5  ) 
      { INPUTS.fitflag_sigmb = 2 ; } // include log(sigma) term
    else
      { INPUTS.fitflag_sigmb = 1 ; } // ignore log(sigma) term
    fprintf(FP_STDOUT, "\t Force fitflag_sigmb = %d \n", INPUTS.fitflag_sigmb);
  }

  // check which cov parameter in fit
  if ( IDEAL )  { 
    fprintf(FP_STDOUT, "\t Compute COVINT(z) using IDEAL fit params.\n");
    sprintf(FITPARNAMES_DEFAULT[IPAR_COVINT_PARAM], "scale_covint"); 
    FITINP.COVINT_PARAM_FIX    = 1.0 ; 
    FITINP.COVINT_PARAM_LAST   = 1.0 ;
    INPUTS.covint_param_step1  = INPUTS.scale_covint_step1 ;
  }
  

  // count number of biasCor events passing cuts (after setup_BININFO calls)
  for(ievt=0; ievt < INFO_BIASCOR.TABLEVAR.NSN_ALL; ievt++ )  { 
    compute_more_TABLEVAR(ievt, &INFO_BIASCOR.TABLEVAR ); // from prepare_biasCor
    compute_CUTMASK(ievt, &INFO_BIASCOR.TABLEVAR );
  }
  if ( NDIM_BIASCOR >=5 ) { store_index_abg_biasCor(); }

  print_eventStats(EVENT_TYPE, fnam ); 

  //  if ( NDIM_BIASCOR == 1 ) { goto CHECK_1DCOR ; }
  if ( NDIM_BIASCOR == 1 && !DOCOR_1D5DCUT ) { goto CHECK_1DCOR ; }

  // make sparse list for each IDSAMPLE: for faster looping below
  makeSparseList_biasCor();

  // determine sigInt for biasCor sample BEFORE makeMap since
  // sigInt is needed for 1/muerr^2 weight
  for(IDSAMPLE=0; IDSAMPLE < NSAMPLE_BIASCOR ; IDSAMPLE++ )  {  
    init_sigInt_biasCor_SNRCUT(IDSAMPLE);
  } 


  // determine intrinsic scatter matrix on grid of
  // idsample, redshift, alpha, beta
  init_COVINT_biasCor();

  
  // get wgted-average z in each user redshift bin for M0-vs-z output
  calc_zM0_biasCor();

  // ----------------------------------------------------------------
  // -------- START LOOP OVER SURVEY/FIELDGROUP SUB-SAMPLES ---------
  // ----------------------------------------------------------------

  char *NAME_SAMPLE;
  char borderLine[] = 
    "@=@=@=@=@=@=@=@=@=@=@=@=@=@=@=@=@=@=@=@=@=@=@=@=@=@=@=@=@" ;

  for( IDSAMPLE=0; IDSAMPLE < NSAMPLE_BIASCOR ; IDSAMPLE++ ) {

    fprintf(FP_STDOUT, "\n %s\n", borderLine);   

    // print ISAMPLE info to screen
    NAME_SAMPLE  = SAMPLE_BIASCOR[IDSAMPLE].NAME ; 

    SKIP = 0 ;
    if ( SAMPLE_BIASCOR[IDSAMPLE].DOFLAG_SELECT  == 0 ) { SKIP = 1; }
    if ( SAMPLE_BIASCOR[IDSAMPLE].DOFLAG_BIASCOR == 0 ) { SKIP = 1; }

    if ( SKIP ) {
      fprintf(FP_STDOUT, "\t SKIP BIASCOR PREP for %s\n", NAME_SAMPLE);
      continue ;
    }
    else  {
      fprintf(FP_STDOUT, "\t START BIASCOR PREP for SAMPLE = %s\n", 
	      NAME_SAMPLE);
    }
    fflush(FP_STDOUT);

    // get wgted avg in each bin to use for interpolation 
    makeMap_binavg_biasCor(IDSAMPLE);

    // prepare 3D bias maps need to interpolate bias
    for(INDX = ILCPAR_MIN; INDX <= ILCPAR_MAX ; INDX++ ) 
      { makeMap_fitPar_biasCor(IDSAMPLE,INDX); }

    fprintf(FP_STDOUT,"\n");  fflush(FP_STDOUT);   

    // make map of sigma_mu bias
    if ( DOCOR_MUCOVSCALE )  
      { makeMap_sigmu_biasCor(IDSAMPLE); }  // REFAC, Jun 2026
    

    fprintf(FP_STDOUT, "\n\t END BIASCOR PREP for %s\n", NAME_SAMPLE);
    fprintf(FP_STDOUT, " %s\n", borderLine);       
    fflush(FP_STDOUT);
  }


  // -------------------------------------------------------------
  // -------- END LOOP OVER SURVEY/FIELDGROUP SUB-SAMPLES --------
  // -------------------------------------------------------------

  // compute and store bias(mB,x1,c) for each data event.
  // If data event lies in undefined biasBin(z,x1,c) then reject event.
  int n, istore ;
  int NSKIP_TOT=0, NUSE_TOT=0;
  int NSKIP[MXNUM_SAMPLE] ;
  int NUSE[MXNUM_SAMPLE];

  for(IDSAMPLE=0; IDSAMPLE<MXNUM_SAMPLE; IDSAMPLE++ ) {
    NSKIP[IDSAMPLE] = 0 ;
    NUSE[IDSAMPLE]  = 0 ;
  }

  fprintf(FP_STDOUT, "\n");
  fprintf(FP_STDOUT, " For each DATA event before fit, store \n");
  fprintf(FP_STDOUT, "   * mb,x1,c-bias at each alpha,beta,gammaDM \n");
  if ( DOCOR_MUCOVSCALE) 
    { fprintf(FP_STDOUT, "   * muCOVscale   at each alpha,beta,gammaDM \n"); }


  int  DUMPFLAG = 0 ;
  char *cidlist_debug  = INPUTS.cidlist_debug_biascor;
  bool CHECK_DUMPFLAG  = ( strlen(cidlist_debug) > 0 ) ;
  int ndump_nobiasCor = INPUTS.ndump_nobiasCor;

  for (n=0; n < NSN_DATA; ++n) {

    CUTMASK  = INFO_DATA.TABLEVAR.CUTMASK[n]; 
    IDSAMPLE = INFO_DATA.TABLEVAR.IDSAMPLE[n]; 
    if ( CUTMASK ) { continue ; }

    if ( CHECK_DUMPFLAG ) {
      name     = INFO_DATA.TABLEVAR.name[n];
      DUMPFLAG = ( strstr(cidlist_debug,name) != NULL ); 
    }

    istore = storeBias_data(n,DUMPFLAG);
    
    NUSE[IDSAMPLE]++ ; NUSE_TOT++ ;
    if ( istore == 0 && REQUIRE_VALID_BIASCOR )  { 
      NSKIP_TOT++; NSKIP[IDSAMPLE]++ ;  
      setbit_CUTMASK(n, CUTBIT_BIASCOR, &INFO_DATA.TABLEVAR); 
      if( NSKIP_TOT < ndump_nobiasCor ) 
	{ storeBias_data(n,1); } 
    }    
  }


  for(IDSAMPLE=0; IDSAMPLE < NSAMPLE_BIASCOR; IDSAMPLE++ ) {

    // store NSKIP and NUSE for later to print warning about excess loss
    NREJECT_BIASCOR_BYSAMPLE[IDSAMPLE] = NSKIP[IDSAMPLE];

    if ( SAMPLE_BIASCOR[IDSAMPLE].DOFLAG_SELECT == 0 ) { continue; }
    fprintf(FP_STDOUT,
	    "  Rejected %d (of %d) DATA events with no %dD biasCor (%s).\n",
	   NSKIP[IDSAMPLE], NUSE[IDSAMPLE], 
	   NDIM_BIASCOR, SAMPLE_BIASCOR[IDSAMPLE].NAME );
  }
  fprintf(FP_STDOUT, "\n");
  fflush(FP_STDOUT);


  // ------------
  // free memory used to hold each simBias event;
  // we only need to keep the small map made in makeMap_fitPar_biasCor.

  if ( NSKIP_TOT == NUSE_TOT ) {
    sprintf(c1err,"Could not compute biasCor");
    sprintf(c2err,"Something is messed up.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  // check option for JLA-like correction
 CHECK_1DCOR:
  
  if ( NDIM_BIASCOR == 1 ) {
    INPUTS.opt_biasCor |= MASK_BIASCOR_1DZ ; // set OR-bit (AVG or WGT)
    prepare_biasCor_zinterp();  
  }

  INFO_BIASCOR.NDIM = NDIM_BIASCOR ;


  // print prep time AFTER reading biasCor
  char str_cputime[60];
  sprintf(str_cputime,"%s(prep_BIASCOR)", STRING_CPUTIME_INIT);
  print_cputime(t_read_biasCor[1], str_cputime, UNIT_TIME_MINUTE, 0);


  return ;

} // end prepare_biasCor


// =====================================
void print_biascor_options(void) {

  int opt_biasCor = INPUTS.opt_biasCor;
  char fnam[] = "print_biascor_options" ;  (void)fnam;

  // -------- BEGIN ------
  
  print_mask_comment(FP_STDOUT, opt_biasCor, 0, "opt_biascor");

  print_mask_comment(FP_STDOUT, opt_biasCor, MASK_BIASCOR_1DZAVG,
		     "Interp MUBIAS vs. z (1D), WGT=1"); 

  print_mask_comment(FP_STDOUT, opt_biasCor, MASK_BIASCOR_1DZWGT,
		     "Interp MUBIAS vs. z (1D), WGT=1/muerr^2"); 

  print_mask_comment(FP_STDOUT, opt_biasCor, MASK_BIASCOR_1DZ,
		     "Interp MUBIAS vs. z (1D)"); 


  print_mask_comment(FP_STDOUT, opt_biasCor, MASK_BIASCOR_1D5DCUT, 
		     "1DZWGT, but apply 5D cut (test)"); 

  print_mask_comment(FP_STDOUT, opt_biasCor, MASK_BIASCOR_5D,
		     "5D biasCor map"); 

  print_mask_comment(FP_STDOUT, opt_biasCor, MASK_BIASCOR_MUCOVSCALE,
		     "MUCOVSCALE vs {z,c,m} "); 

  print_mask_comment(FP_STDOUT, opt_biasCor, MASK_BIASCOR_SAMPLE,
		     "biasCor vs. IDSAMPLE"); 

  print_mask_comment(FP_STDOUT, opt_biasCor, MASK_BIASCOR_MU,
		     "Bias on MU instead of mB,x1,c"); 

  print_mask_comment(FP_STDOUT, opt_biasCor, MASK_BIASCOR_COVINT,
		     "biasCor-covint(3x3) x SCALE");

  print_mask_comment(FP_STDOUT, opt_biasCor, MASK_BIASCOR_SIGINT_SAMPLE,
		     "sigint(biasCor) vs. IDSAMPLE"); 

  print_mask_comment(FP_STDOUT, opt_biasCor, MASK_BIASCOR_noCUT,
		     "do NOT reject event if no biasCor"); 

  print_mask_comment(FP_STDOUT, opt_biasCor, MASK_BIASCOR_MAD,
		     "median instead of rms in COV scale"); 

  print_mask_comment(FP_STDOUT, opt_biasCor, MASK_BIASCOR_MUCOVADD,
		     "add COVINT in z,c,m bins (expect sigint=0)"); 

  fprintf(FP_STDOUT,"\n");
  return;

} // end print_biascor_options

// =====================================
void print_ccprior_options(void) {

  int opt_ccprior = INPUTS.opt_ccprior;
  char fnam[] = "print_ccprior_options" ; (void)fnam;

  // -------- BEGIN ------
  
  print_mask_comment(FP_STDOUT, opt_ccprior, 0, "opt_ccprior");

  print_mask_comment(FP_STDOUT, opt_ccprior, MASK_CCPRIOR_FUNDMU_GAUSS,
		     "Gauss approx to PDF(DMU) prior"); 

  print_mask_comment(FP_STDOUT, opt_ccprior, MASK_CCPRIOR_FUNDMU_INTERP,
		     "Interpolate PDF(DMU) prior"); 

  print_mask_comment(FP_STDOUT, opt_ccprior, MASK_CCPRIOR_FUNDMU_UPDATE,
		     "Update PDF(DMU) prior each fit-iter"); 

  fprintf(FP_STDOUT,"\t nbin_ccprior[c x1] = %d %d     restore_des5yr=%d \n",
	  INPUTS.ncbin_ccprior, INPUTS.nsbin_ccprior, INPUTS.restore_des5yr);

  fprintf(FP_STDOUT,"\n");
  return;

} // end print_ccprior_options


void print_biascor_comment(int MASK, char *COMMENT) {
  fprintf(FP_STDOUT, "\t MASK=%6d -> %s \n", MASK, COMMENT); fflush(FP_STDOUT);
} // end print_biascor_comment

// =============================================
void  read_simFile_biasCor(void) {

  // Created June 2019
  // Read simFile and load simdata_bias struct.

  int NFILE      = INPUTS.nfile_biasCor;
  int NROW, ISTART, IFILETYPE, ifile, LEN_MALLOC ;   
  int NEVT[MXFILE_BIASCOR], NEVT_TOT, NVAR_ORIG ;

  TABLEVAR_DEF *TABLEVAR = &INFO_BIASCOR.TABLEVAR;
  char *simFile ;
  char fnam[] = "read_simFile_biasCor" ; (void)fnam;

  
  // --------------- BEGIN ---------------

  t_read_biasCor[0] = time(NULL); 

  if ( strcmp(INPUTS.simFile_biasCor[0],"datafile") == 0 ) 
    { set_simFile_biasCor_to_dataFile();  }

  // read each file quickly to get total size of arrays to malloc
  NEVT_TOT = 0 ;
  for(ifile=0; ifile < NFILE; ifile++ ) {
    simFile     = INPUTS.simFile_biasCor[ifile];
    NEVT[ifile] = SNTABLE_NEVT(simFile,TABLENAME_FITRES);  
    NEVT_TOT   += NEVT[ifile];
    fprintf(FP_STDOUT, "\t Found %d events in %s. \n", NEVT[ifile], simFile);
    fflush(FP_STDOUT);
  }

  // malloc arrays for all sim files
  LEN_MALLOC = NEVT_TOT + 10 ;
  TABLEVAR->LEN_MALLOC = LEN_MALLOC ;
  malloc_INFO_BIASCOR(+1,LEN_MALLOC);
  
  // loop again over each data file: read and append arrays
  for(ifile=0; ifile < NFILE; ifile++ ) {
    simFile     = INPUTS.simFile_biasCor[ifile];
    IFILETYPE   = TABLEFILE_OPEN(simFile,"read", fnam);
    NVAR_ORIG   = SNTABLE_READPREP(IFILETYPE,"FITRES");  (void)NVAR_ORIG;

    ISTART      = TABLEVAR->NSN_ALL ;
    SNTABLE_READPREP_TABLEVAR(ifile, ISTART, NEVT[ifile], 
			      TABLEVAR);

    NROW = SNTABLE_READ_EXEC(0); // read entire file; load arrays
    TABLEVAR->NSN_ALL += NROW ;

    TABLEVAR->EVENT_RANGE[ifile][0] = ISTART ;
    TABLEVAR->EVENT_RANGE[ifile][1] = ISTART + NROW - 1;
    sprintf(TABLEVAR->INPUT_FILE[ifile],"%s", simFile);
    store_input_varnames(ifile, TABLEVAR) ;
  }

  sprintf(VERSION_PHOTOMETRY_EVENT_TYPE[EVENT_TYPE_BIASCOR],"%s",
	  SNTABLE_VERSION_PHOTOMETRY);

  t_read_biasCor[1] = time(NULL); 

  apply_data_parshift(TABLEVAR, &INPUTS.SELECT_PARSHIFT) ; 
  
  char str_cputime[60];
  sprintf(str_cputime,"%s(read_BIASCOR)", STRING_CPUTIME_INIT);
  print_cputime(t_read_biasCor[0], str_cputime, UNIT_TIME_MINUTE, 0);

  
  if ( INPUTS.check_duplicates_biasCor )
    { check_duplicates_util(EVENT_TYPE_BIASCOR); }

  check_valid_biasCor(TABLEVAR);

  // Jan 2025: store subset with SNRMAX > snrmin_sigint
  store_hiSNRMAX_biasCor(TABLEVAR);
  
  return ;
} // end read_simFile_biasCor


// =================================================
void store_hiSNRMAX_biasCor(TABLEVAR_DEF *TABLEVAR) {

  // Created Jan 22 2025
  // Store sparse list of biasCor events with SNRMAX > INPUTS.snrmin_sigint

  int    NROW_ALL    = INFO_BIASCOR.TABLEVAR.NSN_ALL ;
  double SNRMAX_MIN  = INPUTS.snrmin_sigint_biasCor  ;
  float *ptr_SNRMAX  = INFO_BIASCOR.TABLEVAR.snrmax  ;
  
  int i, NROW_malloc ;
  double SNRMAX;
  char fnam[] = "store_hiSNRMAX_biasCor" ;  (void)fnam;

  // ------------- BEGIN -------------

  // quick pass with SNR cut to determin size for malloc  
  NROW_malloc = 0 ;
  for(i=0; i < NROW_ALL; i++ ) {
    SNRMAX = (double)(ptr_SNRMAX[i]) ;
    if ( SNRMAX < SNRMAX_MIN ) { continue ; }
    NROW_malloc++ ;
  }

  INFO_BIASCOR.NCUT_SNRMIN_SIGINT = NROW_malloc;  
  INFO_BIASCOR.IROW_SNRMIN_SIGINT = (int*)malloc(NROW_malloc * sizeof(int) );

  // loop again to make sparse list of rows
  NROW_malloc = 0 ;
  for(i=0; i < NROW_ALL; i++ ) {
    SNRMAX = (double)(ptr_SNRMAX[i]) ;
    if ( SNRMAX < SNRMAX_MIN ) { continue ; }
    INFO_BIASCOR.IROW_SNRMIN_SIGINT[NROW_malloc] = i ;
    NROW_malloc++ ;
  }

  fprintf(FP_STDOUT, "\t Stored list of %d biasCor events with SNRMAX > %.1f\n",
	  INFO_BIASCOR.NCUT_SNRMIN_SIGINT, SNRMAX_MIN );
  fflush(FP_STDOUT);
  
  return;
  
} // end store_hiSNRMAX_biasCor

// ====================================================
void check_valid_biasCor(TABLEVAR_DEF *TABLEVAR) {

  // May 1 2024
  // Check that biasCor has some true SNIa, and a few required variables.
  // This is not an exhaustive check, but will catch glaring mistakes
  // such as leaving out the SIM_xxx quantities.

  int NIa=0, i, index, evt_Ia = -9 ;
  char fnam[] = "check_valid_biasCor";

  // ------------- BEGIN --------------

  for(i=0; i < TABLEVAR->NSN_ALL; i++ ) {
    index = TABLEVAR->SIM_TEMPLATE_INDEX[i];
    if ( index == 0 ) { NIa++ ; evt_Ia=i ; }  // true SNIa
  }

  if ( NIa < 10 ) {
    sprintf(c1err,"Found %d true SNIa for BiasCor", NIa);
    sprintf(c2err,"Either generate more or check SIM_TEMPALTE_INDEX in FITRES file");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }
      
  int ivar, NVAR_CHECK = 4;
  char SIM_VARNAMES[4][20] = { "SIM_ZCMB", "SIM_DLMAG", "", "" }; 
  sprintf(SIM_VARNAMES[2],"SIM_%s", BIASCOR_NAME_LCFIT[INDEX_s] );
  sprintf(SIM_VARNAMES[3],"SIM_%s", BIASCOR_NAME_LCFIT[INDEX_c] );
  double SIM_VALUES[4] = {
    TABLEVAR->SIM_ZCMB[evt_Ia], TABLEVAR->SIM_MU[evt_Ia],
    TABLEVAR->SIM_FITPAR[INDEX_s][evt_Ia],  TABLEVAR->SIM_FITPAR[INDEX_c][evt_Ia]
  } ; 

  int NERR = 0;
  double VAL;
  for (ivar = 0; ivar < NVAR_CHECK; ivar++ ) {
    VAL = SIM_VALUES[ivar];
    if ( VAL == -9.0 ) {
      NERR++ ;
      printf(" %s WARNING: undefined %s in biasCor\n", fnam, SIM_VARNAMES[ivar]);
      fflush(stdout);
    }
  }
  if ( NERR > 0 ) {
    sprintf(c1err,"Missing SIM_[XXX] variables. ");
    sprintf(c2err,"Check simfile_biascor FITRES file (created by LCFIT program)");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }
  
  return ;
  
} // end check_valid_biasCor

// ==========================================
void set_simFile_biasCor_to_dataFile(void) {

  // Set simFile_biasCor array(s) to that of dataFile.
  // Free simFile_biasCor, and redo malloc using input NFILE to
  // override previous malloc. Note that this is NOT using realloc.

  int NFILE_DATA         = INPUTS.nfile_data;
  int ifile;
  char fnam[] = "set_simFile_biasCor_to_dataFile" ;

  // ------------ BEGIN --------------

  print_banner(fnam);
  free(INPUTS.simFile_biasCor[0]); free(INPUTS.simFile_biasCor);

  INPUTS.simFile_biasCor = (char**) malloc( NFILE_DATA * sizeof(char*) );
  for ( ifile = 0; ifile < NFILE_DATA; ifile++ ) {
    INPUTS.simFile_biasCor[ifile] = (char*) malloc( MXPATHLEN * sizeof(char) );
    sprintf(INPUTS.simFile_biasCor[ifile], "%s", INPUTS.dataFile[ifile] );
  }

  return;
} // end remalloc_simFile_Biascor

// =======================================
void set_DUST_FLAG_biasCor(void) {

  // Created May 25 2023 by R.Kessler
  // Set DUST_FLAG=True if any SIM_AV > 0;
  // if dust flag is set, overwrite SIM_BETA(intrinsic) 
  // with p2 value which is the approximated fitted beta. 
  // Beware that BS21 model does not predict a true SIM_BETA.

  int SIM_TEMPLATE_INDEX, isn, NSN_CHECK = 20, nav=0, nia=0 ;
  double SIM_AV, Alpha, Beta ;
  char fnam[] = "set_DUST_FLAG_biasCor" ;

  // ------------ BEGIN -----------
  
  if ( !INPUTS.ISMODEL_LCFIT_SALT2 ) { return; }

  for ( isn=0; isn < NSN_CHECK; isn++ ) {

    // ensure SNIa     
    SIM_TEMPLATE_INDEX = INFO_BIASCOR.TABLEVAR.SIM_TEMPLATE_INDEX[isn];
    if ( SIM_TEMPLATE_INDEX != 0 ) { continue; }

    nia++ ;
    SIM_AV = INFO_BIASCOR.TABLEVAR.SIM_AV[isn];
    if ( SIM_AV > 0 ) { nav++ ; }
  }

  if ( nia == 0 ) {
    sprintf(c1err,"Found no SNIa in first %d BiasCor events", NSN_CHECK);
    sprintf(c2err,"Unable to check for BS21 dust model.") ;
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }

  if ( nav > 0 ) {
    fprintf(FP_STDOUT,"\n Detected BS21 Dust model for BiasCor\n");

    bool KEEP_ALPHA = ( INPUTS.dustflag_keep_sim_alpha > 0  || INPUTS.USE_ALPHA1 ) ;
    // Aug 11 2026: perhaps set KEEP_ALPHA permanent  by setting FORCE_ALPHA=False and removing KEEP_ALPHA

    bool FORCE_ALPHA = !KEEP_ALPHA ;
    bool FORCE_BETA  = true;

    INFO_BIASCOR.DUST_FLAG = true;
    Alpha       = INPUTS.parval[IPAR_ALPHA0];
    Beta        = INPUTS.parval[IPAR_BETA0];
    if ( FORCE_ALPHA )
      { fprintf(FP_STDOUT,"\t --> Force all SIM_ALPHA = p1 = %f \n", Alpha); }
    else
      { fprintf(FP_STDOUT,"\t --> Keep per-event SIM_ALPHA \n"); }

    if ( FORCE_BETA )
      { fprintf(FP_STDOUT,"\t --> Force all SIM_BETA = p2 = %f \n", Beta); }
    else
      { fprintf(FP_STDOUT,"\t --> Keep per-event SIM_BETA  \n"); }

    fprintf(FP_STDOUT,"\n");
    fflush(FP_STDOUT);
    int NSN_ALL = INFO_BIASCOR.TABLEVAR.NSN_ALL;
    for ( isn=0; isn < NSN_ALL; isn++ ) {
      if ( FORCE_ALPHA )
	{ INFO_BIASCOR.TABLEVAR.SIM_ALPHA[isn]  = Alpha ; } // overwrite !!!

      if ( FORCE_BETA ) 
	{ INFO_BIASCOR.TABLEVAR.SIM_BETA[isn]   = Beta ; }  // overwrite !!!
    }
  }
 
  return ;

} // end set_DUST_FLAG_biasCor

// ================================================================
void  prepare_biasCor_zinterp(void) {

  // Jun 28 2016 
  // Special biasCor option to correct vs. redshift only.
  // Evaluate mubias(sample,z) from biasCor sample.
  //
  // Jun 25 2020: fix determination of mu_true based on DO_BIASCOR_MU
  // Jul 02 2020: fix mu_true = SIM_MUz, regardless of DO_BIASCOR_MU
  // Jul 10 2023: refactor to work for BAYESN fit par
  // Apr 17 2024: protect against SUMWGT_HISNR=0
  
  int   NSAMPLE  = NSAMPLE_BIASCOR ;
  bool  ISMODEL_LCFIT_SALT2  = INPUTS.ISMODEL_LCFIT_SALT2;
  bool  ISMODEL_LCFIT_BAYESN = INPUTS.ISMODEL_LCFIT_BAYESN;

  int    NSN_DATA, NSN_BIASCOR, ievt, NCUTS, iz, izusr, idsample, cutmask ;
  int    optmask_muerrsq = 0, j, j2;
  double alpha, beta, gamma ;
  double mu_fit, mB_fit, x1_fit, c_fit ;
  double mu_sim, mB_sim, x1_sim, c_sim ;
  double covmat_tot[NLCPAR][NLCPAR] ;
  double mu_true, WGT, z, zmuerr, zMIN[MXNUM_SAMPLE], zMAX[MXNUM_SAMPLE] ;
  double zlo[MXNUM_SAMPLE][MXz], zhi[MXNUM_SAMPLE][MXz];
  double zavg[MXNUM_SAMPLE][MAXBIN_z], zbinSize[MXNUM_SAMPLE], zbin;
  double USR_SUMz[MXz], USR_SUMWGT[MXz];
  double MUBIAS_FIT[MXNUM_SAMPLE][MXz];
  double MUBIAS_SIM[MXNUM_SAMPLE][MXz];
  double SUMWGT[MXNUM_SAMPLE][MXz];
  int    NSUM[MXNUM_SAMPLE][MXz];
  double SUMWGT_HISNR, MUBIAS_SIM_HISNR ;
  double muerrsq, SNRMAX, *ptr_zM0 ;
  char  *name ;

  int ndata[MXNUM_SAMPLE], ndata_reject[MXNUM_SAMPLE];
  int NDATA_REJECT=0;
  char fnam[] = "prepare_biasCor_zinterp" ;
  
  // ---------------- BEGIN --------------


  INFO_BIASCOR.SIGINT_AVG = INPUTS.sigmB;
  NSN_DATA     = INFO_DATA.TABLEVAR.NSN_ALL ;
  NSN_BIASCOR  = INFO_BIASCOR.TABLEVAR.NSN_ALL ;
  ptr_zM0      = INFO_BIASCOR.zM0;

  fprintf(FP_STDOUT, "\n   Compute muBias vs. z with: \n" );

  if ( ISMODEL_LCFIT_SALT2 ) {
    alpha    = INPUTS.parval[IPAR_ALPHA0] ;
    beta     = INPUTS.parval[IPAR_BETA0] ;
    gamma    = INPUTS.parval[IPAR_GAMMA0] ;
    fprintf(FP_STDOUT, "\t    alpha=%.3f(p1) beta=%.3f(p2) \n", alpha, beta);
  }
  else if ( ISMODEL_LCFIT_BAYESN ) {
    alpha = beta = gamma = SIM_ABG_BAYESN ;
  }
  else {
    alpha = beta = gamma = -9.0 ;
  }

  fflush(FP_STDOUT);

  for(idsample=0; idsample < NSAMPLE; idsample++ ) {
    zMIN[idsample]     = SAMPLE_BIASCOR[idsample].RANGE_REDSHIFT[0] ;
    zMAX[idsample]     = SAMPLE_BIASCOR[idsample].RANGE_REDSHIFT[1] ;
    zbinSize[idsample] = SAMPLE_BIASCOR[idsample].BINSIZE_REDSHIFT ;
    ndata[idsample]    = ndata_reject[idsample] = 0 ;
  }
  
  for(iz=0; iz < MXz; iz++ ) {

    for(idsample=0; idsample < NSAMPLE; idsample++ ) {
      MUBIAS_FIT[idsample][iz] = MUBIAS_SIM[idsample][iz] = 0.0;
      SUMWGT[idsample][iz]     = 0.0 ;
      NSUM[idsample][iz]       = 0 ;
      zbin               = zbinSize[idsample] ;
      zlo[idsample][iz]  = zMIN[idsample]    + zbin * (double)iz ;
      zhi[idsample][iz]  = zlo[idsample][iz] + zbin ;
      zavg[idsample][iz] = 0.5 * ( zlo[idsample][iz] + zhi[idsample][iz] ) ;
    } 

    MUBIAS_SIM_HISNR = SUMWGT_HISNR = 0.0 ;
    USR_SUMz[iz] = USR_SUMWGT[iz] = 0.0 ;
  }

  // compute muBias in z-bins
  NCUTS = 0 ;

  for(ievt=0; ievt < NSN_BIASCOR; ievt++ ) { 

    SNRMAX    = (double)INFO_BIASCOR.TABLEVAR.snrmax[ievt];
    z         = (double)INFO_BIASCOR.TABLEVAR.zhd[ievt];
    zmuerr    = (double)INFO_BIASCOR.TABLEVAR.zmuerr[ievt];
    idsample  = (int   )INFO_BIASCOR.TABLEVAR.IDSAMPLE[ievt];
    cutmask   = (int   )INFO_BIASCOR.TABLEVAR.CUTMASK[ievt] ;
    name      =         INFO_BIASCOR.TABLEVAR.name[ievt];

    if ( cutmask )            { continue; }
    if ( z < zMIN[idsample] ) { continue ; }
    if ( z > zMAX[idsample] ) { continue ; }

    NCUTS++ ; 

    mu_true   = (double)INFO_BIASCOR.TABLEVAR.SIM_MUz[ievt];  // at zHD

    if ( ISMODEL_LCFIT_SALT2 ) {
      mB_fit    = (double)INFO_BIASCOR.TABLEVAR.fitpar[INDEX_d][ievt] ;
      x1_fit    = (double)INFO_BIASCOR.TABLEVAR.fitpar[INDEX_s][ievt] ;
      c_fit     = (double)INFO_BIASCOR.TABLEVAR.fitpar[INDEX_c ][ievt] ;
      mB_sim    = (double)INFO_BIASCOR.TABLEVAR.SIM_FITPAR[INDEX_d][ievt] ;
      x1_sim    = (double)INFO_BIASCOR.TABLEVAR.SIM_FITPAR[INDEX_s][ievt] ;
      c_sim     = (double)INFO_BIASCOR.TABLEVAR.SIM_FITPAR[INDEX_c ][ievt] ;
      mu_fit    = mB_fit + alpha*x1_fit - beta*c_fit - M0_DEFAULT ;
      mu_sim    = mB_sim + alpha*x1_sim - beta*c_sim - M0_DEFAULT ;
    }
    else if ( ISMODEL_LCFIT_BAYESN ) {
      mu_fit    = (double)INFO_BIASCOR.TABLEVAR.fitpar[INDEX_d][ievt];
      mu_sim    = mu_true ;
    }
    else {
      mu_fit = mu_sim = -9.0 ;
    }


    iz = (int)( (z-zMIN[idsample]) / zbinSize[idsample] ) ;
    
    if ( iz >= MXz ) {
      sprintf(c1err,"iz=%d exceeds bound for z=%.4f", iz, z);
      sprintf(c2err,"Check MAXBIN_z in SALT2mu.c");
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }

    for(j=0; j < NLCPAR; j++ ) {
      for(j2=0; j2 < NLCPAR; j2++ ) {
	covmat_tot[j][j2] = (double)INFO_BIASCOR.TABLEVAR.covmat_tot[ievt][j][j2];
      }
    }

    muerrsq = fcn_muerrsq(name, alpha, beta, gamma, covmat_tot,
			  z, zmuerr, optmask_muerrsq );

    if ( ievt < -3 ) {
      printf(" xxx %s: ievt=%d a,b,g=%.3f,%.2f,%.3f  z=%.3f muerrsq=%le\n",
	     fnam, ievt, alpha, beta, gamma, z, muerrsq );
      fflush(stdout);
    }

    if ( INPUTS.opt_biasCor & MASK_BIASCOR_1DZAVG ) 
      { WGT = 1.0 ; }
    else 
      { WGT = 1.0/muerrsq ; }

    SUMWGT[idsample][iz]     += WGT ;
    NSUM[idsample][iz]++ ;
    MUBIAS_FIT[idsample][iz] += WGT*(mu_fit - mu_true) ;
    MUBIAS_SIM[idsample][iz] += WGT*(mu_sim - mu_true) ;

    if ( SNRMAX > INPUTS.snrmin_sigint_biasCor  ) {
      SUMWGT_HISNR     += WGT ;
      MUBIAS_SIM_HISNR += WGT*(mu_fit - mu_true) ;
    }

    // get izusr = iz bin for user z bins ... can be different
    // from the z-bins used to interpolate the muBias
    // Needed to write z-wtged average in the M0-vs-z file.
    // Note that these sums are over the entire biasCor sample,
    // regardless of 'idsample'.

    izusr = IBINFUN(z, &INPUTS.BININFO_z, 0, fnam);
    USR_SUMz[izusr]   += (WGT*z) ;
    USR_SUMWGT[izusr] +=  WGT ;

  } // end loop over biasCor events

  fprintf(FP_STDOUT, "\t %d of %d biasCor events pass cuts. \n",  
	 NCUTS, NSN_BIASCOR);
  INFO_BIASCOR.TABLEVAR.NSN_PASSCUTS = NCUTS; 

  if ( NCUTS < 10 ) {
    print_eventStats(EVENT_TYPE_BIASCOR, fnam);
    sprintf(c1err,"NCUTS=%d is too few.", NCUTS );
    sprintf(c2err,"Something is wrong.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  // --------------------------------
  // get MU bias in each z-bin
  // Also store IZMIN, IZMAX and NBZ for interpolation below
  int izmin, izmax;
  int IZMIN[MXNUM_SAMPLE];
  int IZMAX[MXNUM_SAMPLE];
  int NBZ[MXNUM_SAMPLE];

  if ( SUMWGT_HISNR > 0.0 ) 
    { MUBIAS_SIM_HISNR /= SUMWGT_HISNR ; }
  else
    { MUBIAS_SIM_HISNR = 0.0 ; } // 4/2024
  
  fprintf(FP_STDOUT, "\t muBias(sim,SNR>%.0f) = %6.3f \n",
	 INPUTS.snrmin_sigint_biasCor, MUBIAS_SIM_HISNR);

  for(idsample=0; idsample < NSAMPLE; idsample++ ) {

    if ( SAMPLE_BIASCOR[idsample].DOFLAG_SELECT == 0 ) { continue; }
    IZMIN[idsample] = +999;
    IZMAX[idsample] = -999;
    
    fprintf(FP_STDOUT, "     %s : \n", SAMPLE_BIASCOR[idsample].NAME );
    for(iz=0; iz < MXz; iz++ ) {

      if ( SUMWGT[idsample][iz] <= 1.0E-9 ) { continue ; }

      if ( iz < IZMIN[idsample] ) { IZMIN[idsample] = iz; }
      if ( iz > IZMAX[idsample] ) { IZMAX[idsample] = iz; }
      
      MUBIAS_FIT[idsample][iz] /= SUMWGT[idsample][iz] ;
      MUBIAS_SIM[idsample][iz] /= SUMWGT[idsample][iz] ;

      // subtract muBias for hi-SNR so that muBias ~ 0 at low-z.
      MUBIAS_FIT[idsample][iz] -= MUBIAS_SIM_HISNR ;
      MUBIAS_SIM[idsample][iz] -= MUBIAS_SIM_HISNR ;

      fprintf(FP_STDOUT, "\t z=%.3f - %.3f : muBias = %6.3f  (iz=%2d, N=%d)\n",
	      zlo[idsample][iz], zhi[idsample][iz],
	      MUBIAS_FIT[idsample][iz], iz, NSUM[idsample][iz] );
      
    }  // end iz
    fflush(FP_STDOUT);

  } // end idsample

  for(idsample=0; idsample < NSAMPLE; idsample++ ) 
    {  NBZ[idsample] = IZMAX[idsample] - IZMIN[idsample] + 1; }


  // -----------------------------------
  // get z-wgted aveage in user z-bins 
  for(izusr=0; izusr < INPUTS.nzbin; izusr++ ) {
    if ( USR_SUMWGT[izusr] > 0.0 )
      { ptr_zM0[izusr] = USR_SUMz[izusr]/USR_SUMWGT[izusr];}
    else
      { ptr_zM0[izusr] = -9.0 ; }
  }

  // -----------------------------------------------
  fprintf(FP_STDOUT, "\n   Now compute muBias(z) for each data event. \n");
  fflush(FP_STDOUT);

  double muBias ;

  for(ievt=0; ievt < NSN_DATA; ievt++ ) {

    INFO_DATA.muBias_zinterp[ievt]  = 0.0;

    idsample = INFO_DATA.TABLEVAR.IDSAMPLE[ievt];
    cutmask = INFO_DATA.TABLEVAR.CUTMASK[ievt];
    if ( cutmask ) { continue ; }

    if ( SAMPLE_BIASCOR[idsample].DOFLAG_SELECT == 0 ) 
      { setbit_CUTMASK(ievt, CUTBIT_BIASCOR, &INFO_DATA.TABLEVAR); }

    z        = INFO_DATA.TABLEVAR.zhd[ievt] ;
    izmin    = IZMIN[idsample];
    izmax    = IZMAX[idsample];
    
    if ( z < zlo[idsample][izmin] || z > zhi[idsample][izmax] ) {
      setbit_CUTMASK(ievt, CUTBIT_BIASCOR, &INFO_DATA.TABLEVAR); 
      ndata_reject[idsample]++ ;
      NDATA_REJECT++ ;
    }

    cutmask = INFO_DATA.TABLEVAR.CUTMASK[ievt];
    if ( cutmask ) { continue ; }

    ndata[idsample]++ ;

    if ( z < zavg[idsample][izmin] ) 
      { muBias = MUBIAS_FIT[idsample][izmin]; }
    else if ( z > zavg[idsample][izmax] ) 
      { muBias = MUBIAS_FIT[idsample][izmax]; }
    else {
      // interpolate
      int OPT_INTERP = 1; 
      muBias = interp_1DFUN(OPT_INTERP, z, NBZ[idsample], 
			    &zavg[idsample][izmin], 
			    &MUBIAS_FIT[idsample][izmin], fnam);
    } 

    INFO_DATA.muBias_zinterp[ievt] = muBias ;

    // xxxxxxxxxxxxxxxxxxxx
    if ( ievt < -10 ) {
      printf(" xxx ievt=%3d : z=%.3f --> muBias=%6.3f \n",
	     ievt, z, muBias);      fflush(stdout);
    }
    // xxxxxxxxxxxxxxxxxxxx

  } // end ievt loop over data


  // give warning if any data are rejected because z is outside biasCor range
  int n, nrej;  float ratio ;
  if ( NDATA_REJECT > 0  ){
    fprintf(FP_STDOUT,"\n");
    fprintf(FP_STDOUT,
	    " ):--):--):--):--):--):--):--):--):--):--):--):--):--):--\n") ;
    fprintf(FP_STDOUT,
	    " %s WARNING: %d data events with invalid z rejected:\n",
	   fnam, NDATA_REJECT );
    for(idsample=0; idsample < NSAMPLE; idsample++ ) {
      n = ndata[idsample] ;  nrej = ndata_reject[idsample] ;
      if ( nrej > 0 ) {
	ratio = 100.0 * (float)nrej / (float)n;
	fprintf(FP_STDOUT, "\t NREJECT(%s) = %d (%.2f) \n",
	       SAMPLE_BIASCOR[idsample].NAME, nrej, ratio );  
      }
    }
    fprintf(FP_STDOUT,
	    " ):--):--):--):--):--):--):--):--):--):--):--):--):--):--\n");
    fflush(FP_STDOUT);
  }

    
  return ;

} // end prepare_biasCor_zinterp



// ================================================================
void set_MAPCELL_biasCor(int IDSAMPLE) {

  
  // set  CELLINFO_BIASCOR.MAPCELL[ia][ib][ig][iz][im][ix1][ic]
  // to map 5D indices to 1D index J1D.
  // July 31 2019: add logmass dimension [im]

  int ID = IDSAMPLE;
  int debug_malloc = INPUTS.debug_malloc ;
  int ia, ib, ig, iz, im, ix1, ic, NCELL, ipar, NDIM ;
  char fnam[] = "set_MAPCELL_biasCor" ;

  // -------------- BEGIN ----------------------------
  int NBINz   = CELLINFO_BIASCOR[IDSAMPLE].BININFO_z.nbin ;
  int NBINm   = CELLINFO_BIASCOR[IDSAMPLE].BININFO_m.nbin ;
  int NBINx1  = CELLINFO_BIASCOR[IDSAMPLE].BININFO_LCFIT[INDEX_s].nbin ;
  int NBINc   = CELLINFO_BIASCOR[IDSAMPLE].BININFO_LCFIT[INDEX_c].nbin ;
  int NBINa   = INFO_BIASCOR.BININFO_SIM_ALPHA.nbin ;
  int NBINb   = INFO_BIASCOR.BININFO_SIM_BETA.nbin ;
  int NBINg   = INFO_BIASCOR.BININFO_SIM_GAMMADM.nbin ;

  // ------------------------------------------
  // establish map between 1D array and 7D binning (only do once)
  
  NCELL = 0 ;
  
  for(ia=0; ia<NBINa; ia++ ) {
    for(ib=0; ib<NBINb; ib++ ) {
      for(ig=0; ig<NBINg; ig++ ) {
	for(iz=0; iz<NBINz; iz++ ) {
	  for(im=0; im<NBINm; im++ ) {
	    for(ix1=0; ix1<NBINx1; ix1++ ) {
	      for(ic=0; ic<NBINc; ic++ ) {
		if ( NCELL < MAXBIN_BIASCOR_1D )  {
		  CELLINFO_BIASCOR[ID].MAPCELL[ia][ib][ig][iz][im][ix1][ic] 
		    = NCELL ; 
		}
		NCELL++ ;
	      }
	    }
	  }	 
	}
      }
    }
  }

 

  // check array bound.
  if ( NCELL >= MAXBIN_BIASCOR_1D ) {
    sprintf(c1err,"NCELL=%d > bound of MAXBIN_BIASCOR_1D=%d", 
	    NCELL, MAXBIN_BIASCOR_1D ) ;
    sprintf(c2err,"NBIN(a,b,g,  z,m,x1,c) = %d,%d,%d   %d,%d,%d,%d",
	    NBINa, NBINb, NBINg, NBINz, NBINm, NBINx1, NBINc);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  CELLINFO_BIASCOR[IDSAMPLE].NCELL = NCELL ;

  NDIM = 5;
  if ( NBINg > 1 ) { NDIM++ ; }
  if ( NBINm > 1 ) { NDIM++ ; }

  fprintf(FP_STDOUT,"  %s : malloc for %d  %dD-cells for biasCor \n", 
	 fnam, NCELL, NDIM );
  fflush(FP_STDOUT);

  // malloc other CELLINFO arrays
  int MEMD0   = NCELL  * sizeof(double);
  int MEMI0   = NCELL  * sizeof(int);

  print_debug_malloc(+1*debug_malloc,fnam);
  CELLINFO_BIASCOR[IDSAMPLE].NperCell = (int   *) malloc(MEMI0);
  CELLINFO_BIASCOR[IDSAMPLE].WperCell = (double*) malloc(MEMD0);
  CELLINFO_BIASCOR[IDSAMPLE].AVG_z    = (double*) malloc(MEMD0);
  CELLINFO_BIASCOR[IDSAMPLE].AVG_m    = (double*) malloc(MEMD0);

  for(ipar=0; ipar < NLCPAR; ipar++ ) 
    {  CELLINFO_BIASCOR[IDSAMPLE].AVG_LCFIT[ipar] = (double*)malloc(MEMD0);}

  // -------------------------------------
  // malloc FITPARBIAS & MUCOVSCALE based on number of 7D cells
  // and number of SURVEY-FIELDs.

  int MEMBIAS, MEMCOV;
  MEMBIAS = NCELL   * sizeof(FITPARBIAS_DEF) ;
  MEMCOV  = NCELL   * sizeof(float) ;
  INFO_BIASCOR.FITPARBIAS[IDSAMPLE] = (FITPARBIAS_DEF*) malloc ( MEMBIAS);
  INFO_BIASCOR.MUCOVSCALE[IDSAMPLE] = (float *        ) malloc ( MEMCOV );
  INFO_BIASCOR.MUCOVADD[IDSAMPLE]   = (float *        ) malloc ( MEMCOV );

  fflush(FP_STDOUT);
  return ;

} // end set_MAPCELL_biasCor


// ================================================================
void makeMap_fitPar_biasCor(int IDSAMPLE, int ipar_LCFIT) {

  // Created Jan 2016 by R.Kessler
  // After reading simFile_bias, prepare bias vs. redshift & parval
  // so that fitting model can be corrected. Fill struct simdata_bias.
  // ipar_LCFIT is for mB, x1 or c.
  // Note that mB includes gammadm correction from host.
  //
  // WARNING: computes bias with user z-bining, so beware of
  //          combined low-z plus hi-z samples.
  //
  // Aug 26 2019: account for gammadm
  // Feb 24 2020: update for ipar_LCFIT = index_mu
  //
  // - - - - - - - - - -

#define MXJ1DNBR 10000

  int NCELL          = CELLINFO_BIASCOR[IDSAMPLE].NCELL ;
  int NBIASCOR_CUTS  = SAMPLE_BIASCOR[IDSAMPLE].NBIASCOR_CUTS ;
  char *PARNAME      = BIASCOR_NAME_LCFIT[ipar_LCFIT] ;
  int debug_malloc = INPUTS.debug_malloc ;

  int MEMD, NEVT_USE, NEVT_SAMPLE,  LDMP, N ;
  int J1D, ia, ib, ig, iz, im, ix1, ic, ievt, isp ;
  int J1DNBR_LIST[MXJ1DNBR], NJ1DNBR ;

  double fit_val, sim_val, biasVal, sim_gammadm ;
  double WGT, VAL, ERR, RMS, SQRMS, WN, XNLIST, tmp1, tmp2, WGT_pop ;
  double *SUMBIAS, *SUMWGT, *sum, *sumsq ;

  float *ptr_fitpar, *ptr_simpar, *ptr_gammadm;
  char fnam[] = "makeMap_fitPar_biasCor";  

  // ----------------- BEGIN -----------------

  fprintf(FP_STDOUT, "  %s of %s-bias(%s)  \n", 
	 fnam, PARNAME, INFO_BIASCOR.STRING_PARLIST);
  fflush(FP_STDOUT);

  // malloc arrays to store info in each biasCor cell
  print_debug_malloc(+1*debug_malloc,fnam);
  MEMD    = NCELL * sizeof(double) ;
  SUMBIAS = (double*) malloc(MEMD) ;
  SUMWGT  = (double*) malloc(MEMD) ;
  sum     = (double*) malloc(MEMD) ;
  sumsq   = (double*) malloc(MEMD) ;

  ptr_fitpar  = INFO_BIASCOR.TABLEVAR.fitpar[ipar_LCFIT] ;
  ptr_simpar  = INFO_BIASCOR.TABLEVAR.SIM_FITPAR[ipar_LCFIT] ;
  ptr_gammadm = INFO_BIASCOR.TABLEVAR.SIM_GAMMADM ;
  
  // ------------------------------------------
  for( J1D=0; J1D < NCELL ; J1D++ ) {
    // init global arrays  
    
    INFO_BIASCOR.FITPARBIAS[IDSAMPLE][J1D].VAL[ipar_LCFIT] = 999. ;
    INFO_BIASCOR.FITPARBIAS[IDSAMPLE][J1D].ERR[ipar_LCFIT] = 999. ;
    INFO_BIASCOR.FITPARBIAS[IDSAMPLE][J1D].RMS[ipar_LCFIT] = 999. ;    
    CELLINFO_BIASCOR[IDSAMPLE].NperCell[J1D]  = 0 ;
    CELLINFO_BIASCOR[IDSAMPLE].WperCell[J1D]  = 0.0 ;

    // init local arrays
    SUMBIAS[J1D] = SUMWGT[J1D] = 0.0 ;
    sum[J1D]     = sumsq[J1D]  = 0.0 ; 
  }


  // -----------------------------------------------
  // -------- LOOP OVER BIASCOR SIM ROWS -----------
  // -----------------------------------------------

  NEVT_SAMPLE = NEVT_USE = 0 ;

  for(isp=0; isp < NBIASCOR_CUTS; isp++ ) {

    ievt = SAMPLE_BIASCOR[IDSAMPLE].IROW_CUTS[isp];
    LDMP = ( ievt < -5 );
    NEVT_SAMPLE++ ;

    // get bias for ipar_LCFIT = mB,x1 or c
    fit_val  = (double)ptr_fitpar[ievt];
    sim_val  = (double)ptr_simpar[ievt];

    // Aug 26 2019: apply gammadm correction to simval
    if ( ipar_LCFIT == INDEX_d ) {
      sim_gammadm = ptr_gammadm[ievt];  // from biasCor table
      sim_val    += sim_gammadm ;       // true mB is SIM_mB + true gammadm
    }

    biasVal = fit_val - sim_val ; 

    WGT     = WGT_biasCor(2,ievt,fnam) ;  // WGT= WGT_pop * 1/muerr^2 for wgted average
    WGT_pop = WGT_biasCor_population(ievt,fnam) ;
    J1D     = J1D_biasCor(ievt,fnam);     // 1D index

    SUMBIAS[J1D]  += (WGT * biasVal) ;
    SUMWGT[J1D]   += WGT ;

    // increment unweighted sums to get RMS and bias-error
    sum[J1D]   += WGT_pop * (biasVal) ;
    sumsq[J1D] += WGT_pop * (biasVal * biasVal) ;  

    // -----------------
    NEVT_USE++ ;
    CELLINFO_BIASCOR[IDSAMPLE].NperCell[J1D]++ ;

    CELLINFO_BIASCOR[IDSAMPLE].WperCell[J1D] += WGT_pop ; 
  }

  // convert sums in each IZ,LCFIT bin into mean bias,
  
  int    NMAP_TOT = 0 ;
  int    NMAP_USE = 0 ;
  double sumsq_nbr, sum_nbr, Wsum_nbr ;
  int    J1D_nbr, inbr ;
  int    NgetList = 0 ;

  for(J1D=0; J1D < NCELL; J1D++ ) {

    NMAP_TOT++ ;  
    N   = CELLINFO_BIASCOR[IDSAMPLE].NperCell[J1D] ;
    WN  = CELLINFO_BIASCOR[IDSAMPLE].WperCell[J1D] ;

    if ( N < 1 ) { continue ; }
	
    NMAP_USE++ ;
	
    WGT = SUMWGT[J1D] ;               // WGT
    VAL = SUMBIAS[J1D]/SUMWGT[J1D] ;  // wgted bias value

    // if too few events in cell, sum 3x3 nbr grid to get
    // better stats for RMS
    NJ1DNBR = 1;  J1DNBR_LIST[0] = J1D ;
    if ( N < MINPERCELL_BIASCOR_RMS ) { 
      get_J1DNBR_LIST(IDSAMPLE, J1D, &NJ1DNBR, J1DNBR_LIST) ; 
      if ( NJ1DNBR >= MXJ1DNBR ) {
	sprintf(c1err,"NJ1DNBR=%d exceeds bound of %d",
		NJ1DNBR, MXJ1DNBR);
	sprintf(c2err,"J1D=%d", J1D);
	errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);     
      }
      NgetList++ ;
    }

    sumsq_nbr = sum_nbr = Wsum_nbr = 0.0 ; 
    for(inbr=0; inbr < NJ1DNBR; inbr++ ) {
      J1D_nbr  = J1DNBR_LIST[inbr] ;
      
      if ( J1D_nbr < 0 || J1D_nbr >= NCELL ) {
	sprintf(c1err,"Invalid J1D_nbr=%d for inbr=%d", J1D_nbr, inbr);
	sprintf(c2err,"J1D=%d", J1D);
	errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);     
      }
      sumsq_nbr += sumsq[J1D_nbr] ;
      sum_nbr   += sum[J1D_nbr] ;
      Wsum_nbr  += CELLINFO_BIASCOR[IDSAMPLE].WperCell[J1D_nbr] ;
    }

    XNLIST = Wsum_nbr ;

    tmp1   = sum_nbr/XNLIST;   tmp2=sumsq_nbr/XNLIST ;
    SQRMS  = tmp2 - tmp1*tmp1 ;

    RMS    = sqrt( fabs(SQRMS) ); // protect against -epsilon (Nov 18 2016)
    ERR    = RMS/sqrt(WN);   // note denom uses XN, not XNLIST
    if ( ERR == 0.0 ) { ERR = 1.0E-12; } // avoid nan = 1/ERR^2
    INFO_BIASCOR.FITPARBIAS[IDSAMPLE][J1D].VAL[ipar_LCFIT] = VAL ;
    INFO_BIASCOR.FITPARBIAS[IDSAMPLE][J1D].ERR[ipar_LCFIT] = ERR ;
    INFO_BIASCOR.FITPARBIAS[IDSAMPLE][J1D].RMS[ipar_LCFIT] = RMS ;    

  } // end J1D loop


  // -----------------------------------------------
  // print grid-cell stats on last parameter
  // (since it's the same for each parameter)
  if ( ipar_LCFIT == INFO_BIASCOR.ILCPAR_MAX ) {
    fprintf(FP_STDOUT,
	   "  BiasCor computed for %d of %d grid-cells with >=1 events.\n",
	   NMAP_USE, NMAP_TOT ) ;
    fprintf(FP_STDOUT,
	   "  BiasCor sample: %d of %d pass cuts for IDSAMPLE=%d.\n",
	   NEVT_USE, NEVT_SAMPLE, IDSAMPLE );

    if ( NEVT_USE == 0 ) {
      print_preAbort_banner(fnam);
      print_eventStats(EVENT_TYPE_BIASCOR, fnam );
      sprintf(c1err,"No BiasCor events passed for %s", 
	      SAMPLE_BIASCOR[IDSAMPLE].NAME );
      sprintf(c2err,"Check BiasCor file" );
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);     
    }

    fflush(FP_STDOUT);
  }
  

  // -----------------
  // debug dump
  LDMP = 0 ; 
  if ( LDMP ) {
    iz=7; im=0; ix1=5; ic=6; ia=0; ib=0;
    J1D = CELLINFO_BIASCOR[IDSAMPLE].MAPCELL[ia][ib][ig][iz][im][ix1][ic] ;
    VAL = INFO_BIASCOR.FITPARBIAS[IDSAMPLE][J1D].VAL[ipar_LCFIT];
    ERR = INFO_BIASCOR.FITPARBIAS[IDSAMPLE][J1D].ERR[ipar_LCFIT];

    printf(" xxx --------------------------------------- \n");
    printf(" xxx %s-bias = %.3f +- %.3f for \n"
	   " xxx \t z[%.3f:%.3f] x1[%.3f:%.3f] c[%.3f:%.3f]  N=%d\n"
	   ,CELLINFO_BIASCOR[IDSAMPLE].BININFO_LCFIT[ipar_LCFIT].varName
	   ,VAL, ERR
	   ,CELLINFO_BIASCOR[IDSAMPLE].BININFO_z.lo[iz]
	   ,CELLINFO_BIASCOR[IDSAMPLE].BININFO_z.hi[iz]
	   ,CELLINFO_BIASCOR[IDSAMPLE].BININFO_LCFIT[INDEX_s].lo[ix1]
	   ,CELLINFO_BIASCOR[IDSAMPLE].BININFO_LCFIT[INDEX_s].hi[ix1]
	   ,CELLINFO_BIASCOR[IDSAMPLE].BININFO_LCFIT[INDEX_c].lo[ic]
	   ,CELLINFO_BIASCOR[IDSAMPLE].BININFO_LCFIT[INDEX_c].hi[ic]
	   ,CELLINFO_BIASCOR[IDSAMPLE].NperCell[J1D] 	   );
    fflush(stdout);
    debugexit(fnam);
  }
  // ------------

  fflush(FP_STDOUT);

  print_debug_malloc(-1*debug_malloc,fnam);
  free(SUMBIAS); free(SUMWGT); free(sum); free(sumsq);

  return ;

} //end makeMap_fitPar_biasCor

// =============================
void get_J1DNBR_LIST(int IDSAMPLE, int J1D, int *NJ1DNBR, int *J1DNBR_LIST) {

  // Created May 2016
  // For input J1D index, return
  //  *NJ1DNBR = number of bin neighbors in space of z,x1,c.
  //  *J1DNBR_LIST = list of J1D indices for neighbors
  //
  // Usually NJ1DNBR = 3^3 = 27, but near boundaries it can be less.
  //

  int ID     = IDSAMPLE;
  int NBINz  = CELLINFO_BIASCOR[IDSAMPLE].BININFO_z.nbin ;
  int NBINm  = CELLINFO_BIASCOR[IDSAMPLE].BININFO_m.nbin ;
  int NBINs  = CELLINFO_BIASCOR[IDSAMPLE].BININFO_LCFIT[INDEX_s].nbin ;
  int NBINc  = CELLINFO_BIASCOR[IDSAMPLE].BININFO_LCFIT[INDEX_c].nbin ;

  int iz, im, is, ic ;
  int IA, IB, IG, IZ, IM, IS, IC ;
  int NJ1D_local = 0 ;
  int J1D_local ;

  //  char fnam[] = "get_J1DNBR_LIST";

  // ----------------- BEGIN --------------

  // convert J1D into index for each dimension
  J1D_invert_I(IDSAMPLE, J1D, &IA, &IB, &IG, &IZ, &IM, &IS, &IC );

  /*
  printf(" xxx J1D=%d -> IA,IB,IZ,IX1,IC = %d %d %d %d %d \n",
	 J1D, IA,IB,IZ,IX1,IC ); fflush(stdout); 
  */

 
  for(iz=IZ-1; iz <= IZ+1; iz++ ) {
    if ( iz <  0     ) { continue ; }
    if ( iz >= NBINz ) { continue ; }

    for(im=IM-1; im <= IM+1; im++ ) {
      if ( im <  0     ) { continue ; }
      if ( im >= NBINm ) { continue ; }
      
      for(is=IS-1; is<=IS+1 ; is++ ) {
	if ( is <  0      ) { continue ; }
	if ( is >= NBINs ) { continue ; }
	
	for(ic=IC-1; ic<=IC+1; ic++ ) {
	  if ( ic <  0     ) { continue ; }
	  if ( ic >= NBINc ) { continue ; }
	  J1D_local=CELLINFO_BIASCOR[ID].MAPCELL[IA][IB][IG][iz][im][is][ic];
	  J1DNBR_LIST[NJ1D_local] = J1D_local ;
	  NJ1D_local++ ;
	}
      }
    }
  }

  
  // load return arg.
  *NJ1DNBR  = NJ1D_local ;

  return ;

} // end get_J1DNBR_LIST

// ============================
double WGT_biasCor(int opt, int ievt, char *msg ) {

  // For biasCor event "ievt", return WGT to use for
  // averaging bias within each bin.
  // *msg is for error message only.
  //
  // opt=1 --> 1/muerr^2 only
  // opt=2 --> muerr^-2 x [wgt from cell location]
  //
  // Aug 22 2019: include logmass dependence
  // Sep 27 2021: check INPUTS.interp_biascor_logmass

  int  USEMASK = USEMASK_BIASCOR_COVTOT + USEMASK_BIASCOR_ZMUERR;
  int  istat_cov, J1D, idsample ;
  double WGT, muerrsq ;
  char fnam[] = "WGT_biasCor" ;
  
  // --------------- BEGIN -------------------

  WGT = WGT_biasCor_population(ievt,msg); // Dec 2023

  muerrsq  = muerrsq_biasCor(ievt, USEMASK, &istat_cov, fnam) ; 
  WGT     *= 1.0/muerrsq ;

  if ( opt == 1 ) { return(WGT); }

  if ( INPUTS.sigma_cell_biasCor > 10.0 ) { return(WGT); } // default

  // If we get here, compute additional weight based on 3D/4D
  // separation from wgted-avg in cell.
  double z, m, s, c, Dz, Dm, Ds, Dc, SQD, ARG, WGT_CELL, SQSIGMA_CELL ;
  double binSize_z, binSize_m, binSize_s, binSize_c ;

  idsample = (int)INFO_BIASCOR.TABLEVAR.IDSAMPLE[ievt];
  z   = (double)INFO_BIASCOR.TABLEVAR.zhd[ievt] ;
  s   = (double)INFO_BIASCOR.TABLEVAR.fitpar[INDEX_s][ievt] ;
  c   = (double)INFO_BIASCOR.TABLEVAR.fitpar[INDEX_c][ievt] ;   
  

  J1D          = J1D_biasCor(ievt,fnam);   // 1D index
  binSize_z    = CELLINFO_BIASCOR[idsample].BININFO_z.binSize ;
  binSize_s    = CELLINFO_BIASCOR[idsample].BININFO_LCFIT[INDEX_s].binSize ;
  binSize_c    = CELLINFO_BIASCOR[idsample].BININFO_LCFIT[INDEX_c].binSize ;

  
  Dz  = (z  - CELLINFO_BIASCOR[idsample].AVG_z[J1D])/binSize_z ;
  Ds  = (s - CELLINFO_BIASCOR[idsample].AVG_LCFIT[INDEX_s][J1D])/binSize_s ;
  Dc  = (c  - CELLINFO_BIASCOR[idsample].AVG_LCFIT[INDEX_c ][J1D])/binSize_c ;
  SQD = Dz*Dz + Ds*Ds + Dc*Dc ;

  // check for logmass contribution
  int NBINm  = CELLINFO_BIASCOR[idsample].BININFO_m.nbin ;
  if ( NBINm > 1 && INPUTS.interp_biascor_logmass ) {
    m          = (double)INFO_BIASCOR.TABLEVAR.host_logmass[ievt] ;
    binSize_m  = CELLINFO_BIASCOR[idsample].BININFO_m.binSize ;
    Dm         = (m  - CELLINFO_BIASCOR[idsample].AVG_m[J1D])/binSize_m ;
    SQD       += (Dm*Dm);
  }


  SQSIGMA_CELL = INPUTS.sigma_cell_biasCor * INPUTS.sigma_cell_biasCor ;
  ARG      = -0.5 * (SQD/SQSIGMA_CELL);
  WGT_CELL = exp(ARG) ;
  WGT     *= WGT_CELL ;

  return(WGT);

} // end WGT_biasCor

// =====================================================
double WGT_biasCor_population(int ievt, char *msg) {

  // Created Dec 2023
  // Inputs:
  //   ievt : biasCor event index
  //   msg  : error message for abort.

  double WGT = 1.0 ;
  char fnam[] = "WGT_biasCor_population"; (void)fnam;

  // ------------ BEGIN ------------
  WGT = INFO_BIASCOR.TABLEVAR.SIM_WGT_POPULATION[ievt];
  return WGT;

} // end WGT_biasCor_population

// ===========================
int J1D_biasCor(int ievt, char *msg ) {

  // Created May 12 2016
  // For biasCor event "ievt", return 1D index to biasCor map.
  // *msg is used only for error message.

  double a, b, g, z, m, s, c ;
  char *name, MSGERR[100] ;
  int ia, ib, ig, iz, im, is, ic, J1D, idsample ;
  BININFO_DEF *BININFO_SIM_ALPHA, *BININFO_SIM_BETA, *BININFO_SIM_GAMMADM;
  BININFO_DEF *BININFO_z, *BININFO_m, *BININFO_s, *BININFO_c;

  char fnam[] = "J1D_biasCor" ;

  // -------------- BEGIN ------------

  J1D = -9 ;

  get_abg_biasCor(ievt, &a, &b, &g, fnam);
  
  z        = (double)INFO_BIASCOR.TABLEVAR.zhd[ievt];
  m        = (double)INFO_BIASCOR.TABLEVAR.host_logmass[ievt];
  s        = (double)INFO_BIASCOR.TABLEVAR.fitpar[INDEX_s][ievt] ;
  c        = (double)INFO_BIASCOR.TABLEVAR.fitpar[INDEX_c][ievt] ;
  name     = INFO_BIASCOR.TABLEVAR.name[ievt];
  idsample = (int)INFO_BIASCOR.TABLEVAR.IDSAMPLE[ievt];
  BININFO_SIM_ALPHA    = &INFO_BIASCOR.BININFO_SIM_ALPHA ;
  BININFO_SIM_BETA     = &INFO_BIASCOR.BININFO_SIM_BETA ;
  BININFO_SIM_GAMMADM  = &INFO_BIASCOR.BININFO_SIM_GAMMADM ;
  
  BININFO_z  = &CELLINFO_BIASCOR[idsample].BININFO_z ;
  BININFO_m  = &CELLINFO_BIASCOR[idsample].BININFO_m ;
  BININFO_s  = &CELLINFO_BIASCOR[idsample].BININFO_LCFIT[INDEX_s];
  BININFO_c  = &CELLINFO_BIASCOR[idsample].BININFO_LCFIT[INDEX_c];

  // find integer bin for each map variable to store bias
  sprintf(MSGERR, "%s : CID=%s  z=%.3f m=%.2f s=%.3f c=%.3f", 
	  fnam, name, z, m, s, c);

  ia  = IBINFUN(a,  BININFO_SIM_ALPHA,    1, MSGERR ) ;
  ib  = IBINFUN(b,  BININFO_SIM_BETA,     1, MSGERR ) ;
  ig  = IBINFUN(g,  BININFO_SIM_GAMMADM,  1, MSGERR ) ;
  iz  = IBINFUN(z,  BININFO_z,            1, MSGERR ) ;
  im  = IBINFUN(m,  BININFO_m,            1, MSGERR ) ;
  is  = IBINFUN(s,  BININFO_s,            1, MSGERR ) ;
  ic  = IBINFUN(c,  BININFO_c,            1, MSGERR ) ;

  int NBINz  = CELLINFO_BIASCOR[idsample].BININFO_z.nbin ;
  int NBINm  = CELLINFO_BIASCOR[idsample].BININFO_m.nbin ;
  int NBINs  = CELLINFO_BIASCOR[idsample].BININFO_LCFIT[INDEX_s].nbin ;
  int NBINc  = CELLINFO_BIASCOR[idsample].BININFO_LCFIT[INDEX_c].nbin ;
  if ( iz  < 0 || iz  >= NBINz  ) { return J1D; }
  if ( im  < 0 || im  >= NBINm  ) { return J1D; }
  if ( is  < 0 || is  >= NBINs  ) { return J1D; }
  if ( ic  < 0 || ic  >= NBINc  ) { return J1D; }

  J1D = CELLINFO_BIASCOR[idsample].MAPCELL[ia][ib][ig][iz][im][is][ic] ;

  if ( J1D >= MAXBIN_BIASCOR_1D || J1D < 0 ) 
    {  J1D = -9 ;  }

  return(J1D);

} // end J1D_biasCor


// ======================================================
void  J1D_invert_D(int IDSAMPLE, int J1D, 
		   double *a, double *b, double *g,
		   double *z, double *m, double *x1, double *c) {

  // May 2016: for input J1D index, return doubles a,b,z,x1,c

  int ID = IDSAMPLE;
  int NBINa, NBINb, NBINg, NBINz, NBINm, NBINx1, NBINc;
  int ia, ib, ig, iz, im, ix1, ic, J1TMP ;

  BININFO_DEF *BININFO_z, *BININFO_m, *BININFO_x1, *BININFO_c;
  BININFO_DEF *BININFO_SIM_ALPHA, *BININFO_SIM_BETA, *BININFO_SIM_GAMMADM;

  // --------------- BEGIN ----------------

  *a = *b = *g = *z = *m = *x1 = *c = -999.9 ;

  BININFO_SIM_ALPHA   = &INFO_BIASCOR.BININFO_SIM_ALPHA ;
  BININFO_SIM_BETA    = &INFO_BIASCOR.BININFO_SIM_BETA ;
  BININFO_SIM_GAMMADM = &INFO_BIASCOR.BININFO_SIM_GAMMADM ;

  BININFO_z         = &CELLINFO_BIASCOR[IDSAMPLE].BININFO_z;
  BININFO_m         = &CELLINFO_BIASCOR[IDSAMPLE].BININFO_m;
  BININFO_x1        = &CELLINFO_BIASCOR[IDSAMPLE].BININFO_LCFIT[INDEX_s];
  BININFO_c	    = &CELLINFO_BIASCOR[IDSAMPLE].BININFO_LCFIT[INDEX_c];

  NBINa   = (*BININFO_SIM_ALPHA).nbin ;
  NBINb   = (*BININFO_SIM_BETA).nbin ;
  NBINg   = (*BININFO_SIM_GAMMADM).nbin ;
  NBINz   = (*BININFO_z).nbin ;
  NBINm   = (*BININFO_m).nbin ;
  NBINx1  = (*BININFO_x1).nbin ;
  NBINc   = (*BININFO_c).nbin ;
	  
 
  for(ia=0; ia<NBINa; ia++ ) {
    for(ib=0; ib<NBINb; ib++ ) {
      for(ig=0; ig<NBINg; ig++ ) {
	for(iz=0; iz<NBINz; iz++ ) {
	  for(im=0; im<NBINm; im++ ) {
	    for(ix1=0; ix1<NBINx1; ix1++ ) {
	      for(ic=0; ic<NBINc; ic++ ) {
		
		J1TMP=CELLINFO_BIASCOR[ID].MAPCELL[ia][ib][ig][iz][im][ix1][ic];
		if ( J1TMP == J1D ) {
		  *a  = (*BININFO_SIM_ALPHA).avg[ia];
		  *b  = (*BININFO_SIM_BETA).avg[ib];
		  *g  = (*BININFO_SIM_GAMMADM).avg[ib];
		  *z  = (*BININFO_z).avg[iz];
		  *m  = (*BININFO_m).avg[im];
		  *x1 = (*BININFO_x1).avg[ix1];
		  *c  = (*BININFO_c).avg[ic];
		  return ;
		}	      
	      }
	    }
	  }
	}
      }
    }
  }
  
} // end J1D_invert_D

// ======================================================
void  J1D_invert_I(int IDSAMPLE, int J1D, int *ja, int *jb, int *jg,
		   int *jz, int *jm, int *jx1, int *jc) {

  // May 2016: for input J1D index, return int indices for a,b,z,x1,c

  int ID = IDSAMPLE;
  int NBINa, NBINb, NBINg, NBINz, NBINm, NBINx1, NBINc;
  int ia, ib, ig, iz, im, ix1, ic, J1TMP ;
  BININFO_DEF *BININFO_z, *BININFO_m, *BININFO_x1, *BININFO_c;
  BININFO_DEF *BININFO_SIM_ALPHA, *BININFO_SIM_BETA, *BININFO_SIM_GAMMADM;

  // --------------- BEGIN ----------------

  *ja = *jb = *jg = *jz = *jm = *jx1 = *jc = -9 ;

  BININFO_SIM_ALPHA   = &INFO_BIASCOR.BININFO_SIM_ALPHA ;
  BININFO_SIM_BETA    = &INFO_BIASCOR.BININFO_SIM_BETA ;
  BININFO_SIM_GAMMADM = &INFO_BIASCOR.BININFO_SIM_GAMMADM ;

  BININFO_z         = &CELLINFO_BIASCOR[IDSAMPLE].BININFO_z;
  BININFO_m         = &CELLINFO_BIASCOR[IDSAMPLE].BININFO_m;
  BININFO_x1        = &CELLINFO_BIASCOR[IDSAMPLE].BININFO_LCFIT[INDEX_s];
  BININFO_c	    = &CELLINFO_BIASCOR[IDSAMPLE].BININFO_LCFIT[INDEX_c];

  NBINa   = (*BININFO_SIM_ALPHA).nbin ;
  NBINb   = (*BININFO_SIM_BETA).nbin ;
  NBINg   = (*BININFO_SIM_GAMMADM).nbin ;
  NBINz   = (*BININFO_z).nbin ;
  NBINm   = (*BININFO_m).nbin ;
  NBINx1  = (*BININFO_x1).nbin ;
  NBINc   = (*BININFO_c).nbin ;

  for(ia=0; ia<NBINa; ia++ ) {
    for(ib=0; ib<NBINb; ib++ ) {
      for(ig=0; ig<NBINg; ig++ ) {
	for(iz=0; iz<NBINz; iz++ ) {
	  for(im=0; im<NBINm; im++ ) {
	    for(ix1=0; ix1<NBINx1; ix1++ ) {
	      for(ic=0; ic<NBINc; ic++ ) {
		
		J1TMP=CELLINFO_BIASCOR[ID].MAPCELL[ia][ib][ig][iz][im][ix1][ic];
		if ( J1TMP == J1D ) {
		  *ja  = ia ;
		  *jb  = ib ;
		  *jg  = ig ;
		  *jz  = iz ;
		  *jm  = im ;
		  *jx1 = ix1 ;
		  *jc  = ic ;
		  return ;
		}	      	  
	      }    
	    }
	  }
	}
      }
    }
  }


} // end J1D_invert_I


// ======================================================
void  zero_FITPARBIAS(FITPARBIAS_DEF *FITPARBIAS) {
  int ipar;
  FITPARBIAS->NEVT_BIASCOR = 0 ;
  for(ipar=0; ipar < NLCPAR; ipar++ ) {
    FITPARBIAS->VAL[ipar] = 0.0 ;
    FITPARBIAS->ERR[ipar] = 0.0 ;
    FITPARBIAS->RMS[ipar] = 0.0 ;
  }
} // end zero_FITPARBIAS


// ======================================================
void makeMap_sigmu_biasCor(int IDSAMPLE) {

  // Created May 12, 2016
  // Make map of MUCOVSCALE, where MUCOVSCALE = RMS(MURES)/AVG(MUERR)
  // as a function of (z,x1,c,a,b).
  //
  // To get better stats, the bias is just a function of {z,c,m},
  // but the 5D binning is still used so that the on-the-fly lookup is 
  // done the same way as other bias corrections.
  //
  // Beware that the binning for alpha,beta,z is the same
  // for biasCor and sigmu-scale ... but the color bins 
  // are different; courser bins for sigmu-scale.
  //
  // Jan 17 2020: fix gamma-dimension that tripped valgrind errors.
  // Jun 29 2021: fix bug setting im index for logmass.
  // Sep 14 2021: little cleanup/refac 
  // Sep 16 2021: add dump utils; see i1d_dump_mucovscale and OPTMASK
  // Jun 05 2022: write SALT2 fit params in abort msg for crazy muErr
  //
  // Jun 03 2026: REFACTOR to use 
  //       + new arrayStat_STD
  //       + OPTMASK += 4 for sigint_mures function to use MAD instead of STD

  int NBIASCOR_CUTS    = SAMPLE_BIASCOR[IDSAMPLE].NBIASCOR_CUTS ;
  int NBIASCOR_ALL     = INFO_BIASCOR.TABLEVAR.NSN_ALL ;
  bool DO_MAD          = (INPUTS.opt_biasCor & MASK_BIASCOR_MAD) > 0;
  int debug_malloc     = INPUTS.debug_malloc ;
  int debug_mucovscale = INPUTS.debug_mucovscale ;

  //  bool DO_COVSCALE = (INPUTS.opt_biasCor & MASK_BIASCOR_MUCOVSCALE) > 0;
  bool DO_COVADD   = (INPUTS.opt_biasCor & MASK_BIASCOR_MUCOVADD) > 0;

  int    NBINa, NBINb, NBINg, NBINz, NBINm, NBINc, NperCell ;
  int    OPTMASK;
  int    ia, ib, ig, iz, im, ic, i1d, NCELL, isp ; 
  int    ievt, istat_cov, istat_bias, J1D, ipar, USEMASK, nevt_biascor ;
  double muErr, muErrsq, muErrsq_raw, muDif, muDifsq, pull ;
  double muBias, muBiasErr, muCOVscale, muCOVadd, fitParBias[NLCPAR+1] ;
  double a, b, gDM, z, m, c, WGT_POP ;
  double *SUM_MUDIF, *SUM_SQMUDIF, *MUSTD ;
  double *SIG_PULL_MAD; //1.48*MedianAbsDev
  double *SIG_PULL_STD;
  char   *name ;

  int NperCell_min = MINPERCELL_MUCOVSCALE;

  // Declare lists for debug_mucovscale
  double *muErr_list=NULL, *muErr_raw_list=NULL, *muDif_list=NULL;
  double *muBias_list=NULL;
  int NPERCELL_REALLOC=2000;

  double    UNDEFINED = 9999.0, WGT_IGNORE=-9.0 ;
  float    *ptr_MUCOVSCALE;
  float    *ptr_MUCOVADD;
  float fmem;  (void)fmem;
  BIASCORLIST_DEF     BIASCORLIST ;
  FITPARBIAS_DEF      FITPARBIAS[MXa][MXb][MXg] ;
  double              MUCOVSCALE[MXa][MXb][MXg] ;
  double              MUCOVADD[MXa][MXb][MXg] ;
  INTERPWGT_AlphaBetaGammaDM INTERPWGT ;
 
  int  newmem ;
  bool DO_REALLOC;

  CELLINFO_DEF *CELL_BIASCOR    = &CELLINFO_BIASCOR[IDSAMPLE];
  CELLINFO_DEF *CELL_MUCOVSCALE = &CELLINFO_MUCOVSCALE[IDSAMPLE];
  CELLINFO_DEF *CELL_MUCOVADD   = &CELLINFO_MUCOVADD[IDSAMPLE];

  int  DUMPFLAG = 0 ; // (IDSAMPLE ==0 ) ;
  char fnam[]  = "makeMap_sigmu_biasCor" ;
  
  // ----------------- BEGIN -------------------

  if  ( SAMPLE_BIASCOR[IDSAMPLE].DOFLAG_BIASCOR == 0 ) { return; }

  if ( DO_COVADD ) {
    // zero out sigInt for COV-additive method. M.Vincenzi 5/30/2023
    LOAD_SIGINT_ABGRID(0.0, IDSAMPLE);
    if ( IDSAMPLE == 0) {
      fprintf(FP_STDOUT, " %s: set sigInt=0 for COVADD method\n", fnam);
    }
  }

  if ( debug_mucovscale > 0 ) {
    int memd   = sizeof(double) * NBIASCOR_ALL;
    int memi   = sizeof(int   ) * NBIASCOR_ALL;
    if ( IDSAMPLE == 0 ) 
      { INFO_BIASCOR.TABLEVAR.IMUCOV = (int   *) malloc(memi); }
    muErr_list                = (double*) malloc(memd);
    muErr_raw_list            = (double*) malloc(memd);
    muDif_list                = (double*) malloc(memd);
    muBias_list               = (double*) malloc(memd);
  }

  fprintf(FP_STDOUT, " %s: make map of muCOVscale(a,b,g,z,c) for IDSAMPLE=%d\n", 
	  fnam, IDSAMPLE);
  fflush(FP_STDOUT);

  malloc_MUCOV(+1,IDSAMPLE, CELL_MUCOVSCALE, "MUCOVSCALE" );
  malloc_MUCOV(+1,IDSAMPLE, CELL_MUCOVADD,   "MUCOVADD"   );
  NCELL = CELL_MUCOVSCALE->NCELL;

  int MEMD     = NCELL   * sizeof(double);

  ptr_MUCOVSCALE = INFO_BIASCOR.MUCOVSCALE[IDSAMPLE];         
  ptr_MUCOVADD   = INFO_BIASCOR.MUCOVADD[IDSAMPLE];         

  NBINa    = INFO_BIASCOR.BININFO_SIM_ALPHA.nbin ;
  NBINb    = INFO_BIASCOR.BININFO_SIM_BETA.nbin ;  
  NBINg    = INFO_BIASCOR.BININFO_SIM_GAMMADM.nbin ;  
  NBINz    = CELL_MUCOVSCALE->BININFO_z.nbin ;
  NBINm    = CELL_MUCOVSCALE->BININFO_m.nbin ;  
  NBINc    = CELL_MUCOVSCALE->BININFO_LCFIT[INDEX_c].nbin;
 
  // malloc local 1D arrays to track local sums.
  print_debug_malloc(+1*debug_malloc,fnam);
  SUM_MUDIF      = (double*) malloc(MEMD);
  SUM_SQMUDIF    = (double*) malloc(MEMD);
  MUSTD          = (double*) malloc(MEMD);
  SIG_PULL_MAD   = (double*) malloc(MEMD);
  SIG_PULL_STD   = (double*) malloc(MEMD);
  ig = 0 ;


  int N1D=0;
  for(ia=0; ia< NBINa; ia++ ) {
    for(ib=0; ib< NBINb; ib++ ) {  
      for(ig=0; ig< NBINg; ig++ ) {  
	MUCOVSCALE[ia][ib][ig] = 1.0 ; // dummy arg for get_muBias below
	MUCOVADD[ia][ib][ig] = 1.0 ;   // dummy arg for get_muBias below
	for(iz=0; iz < NBINz; iz++ ) {
	  for(im=0; im < NBINm; im++ ) {
	    for(ic=0; ic < NBINc; ic++ ) {
	      SUM_MUDIF[N1D] = SUM_SQMUDIF[N1D] = 0.0 ;	
              SIG_PULL_MAD[N1D] = UNDEFINED ;
	      SIG_PULL_STD[N1D] = UNDEFINED ;

	      ptr_MUCOVSCALE[N1D] = 1.0 ;
	      CELL_MUCOVSCALE->NperCell[N1D]  = 0 ;
	      CELL_MUCOVSCALE->WperCell[N1D]  = 0.0 ;
	      CELL_MUCOVSCALE->AVG_z[N1D]     = 0.0 ;
	      CELL_MUCOVSCALE->AVG_m[N1D]     = 0.0 ;
	      CELL_MUCOVSCALE->AVG_LCFIT[INDEX_c][N1D] = 0.0 ;
	      CELL_MUCOVSCALE->MAPCELL[ia][ib][ig][iz][im][0][ic]=N1D;

	      ptr_MUCOVADD[N1D] = 1.0e-12 ;
	      CELL_MUCOVADD->NperCell[N1D]  = 0 ;
	      CELL_MUCOVADD->WperCell[N1D]  = 0.0 ;
	      CELL_MUCOVADD->AVG_z[N1D]     = 0.0 ;
	      CELL_MUCOVADD->AVG_m[N1D]     = 0.0 ;
	      CELL_MUCOVADD->AVG_LCFIT[INDEX_c][N1D] = 0.0 ;
	      CELL_MUCOVADD->MAPCELL[ia][ib][ig][iz][im][0][ic]=N1D;

	      N1D++ ;
	    }	  
	  }
	}
      }
    }
  }

  // - - - - -
  for(isp=0; isp < NBIASCOR_CUTS; isp++ ) {

    ievt = SAMPLE_BIASCOR[IDSAMPLE].IROW_CUTS[isp] ;
    WGT_POP = WGT_biasCor_population(ievt,fnam);

    if ( debug_mucovscale > 0 ) { INFO_BIASCOR.TABLEVAR.IMUCOV[ievt] = -9;  }

    // check if there is valid biasCor for this event
    J1D = J1D_biasCor(ievt,fnam);
    if ( CELL_BIASCOR->NperCell[J1D] < INPUTS.min_per_cell_biasCor ) 
      { continue ; } 

    for(ia=0; ia<MXa; ia++ ) {
      for(ib=0; ib<MXb; ib++ ) {
	for(ig=0; ig<MXg; ig++ ) {
	  zero_FITPARBIAS(&FITPARBIAS[ia][ib][ig] ); 
	}
      }
    }


    get_abg_biasCor(ievt, &a, &b, &gDM, fnam);    
    z    = (double)INFO_BIASCOR.TABLEVAR.zhd[ievt];
    m    = (double)INFO_BIASCOR.TABLEVAR.host_logmass[ievt];
    c    = (double)INFO_BIASCOR.TABLEVAR.fitpar[INDEX_c][ievt];

    ia   = (int)INFO_BIASCOR.IA[ievt];
    ib   = (int)INFO_BIASCOR.IB[ievt];
    ig   = (int)INFO_BIASCOR.IG[ievt];

    name = INFO_BIASCOR.TABLEVAR.name[ievt];
    for(ipar=0; ipar < NLCPAR; ipar++ ) 
      { BIASCORLIST.FITPAR[ipar] = 
	  (double)INFO_BIASCOR.TABLEVAR.fitpar[ipar][ievt]; 
      }
    BIASCORLIST.FITPAR[INDEX_mu] = 0.0; // mu slot not used

    // allow color (c) and logmass to be outside map
    iz = IBINFUN(z, &CELL_MUCOVSCALE->BININFO_z, 
		 1, fnam );

    im = IBINFUN(m, &CELL_MUCOVSCALE->BININFO_m, 
		 2, fnam );

    ic = IBINFUN(c, &CELL_MUCOVSCALE->BININFO_LCFIT[INDEX_c], 
		 2, fnam );

    // ---------------------------------------------------
    // need bias corrected distance to compute pull

    BIASCORLIST.z            = z ;
    BIASCORLIST.host_logmass = m ;
    BIASCORLIST.alpha        = a ;
    BIASCORLIST.beta         = b ;
    BIASCORLIST.gammadm      = gDM ;
    BIASCORLIST.idsample     = IDSAMPLE ;

    istat_bias = 
      get_fitParBias(name, &BIASCORLIST, DUMPFLAG, fnam, 
		     &FITPARBIAS[ia][ib][ig] ); // <== returned

    // skip if bias cannot be computed, just like for data
    if ( istat_bias <= 0 ) { continue ; }

    get_INTERPWGT_abg(a,b,gDM, DUMPFLAG, &INTERPWGT, fnam );
    get_muBias(name, &BIASCORLIST, FITPARBIAS,MUCOVSCALE,MUCOVADD, &INTERPWGT, fnam,
	       fitParBias, &muBias, &muBiasErr, &muCOVscale, &muCOVadd,
	       &nevt_biascor);  

    // ----------------------------
    muDif   =  muresid_biasCor(ievt);  // mu - muTrue
    muDif  -=  muBias ;  
    muDifsq =  muDif*muDif ;
    
    // compute error with intrinsic scatter
    // 2.10.2023: include vpec uncertainties in muerr computation
    if ( DO_COVADD )
      { USEMASK = USEMASK_BIASCOR_COVFIT + USEMASK_BIASCOR_ZMUERR; }
    else
      { USEMASK = USEMASK_BIASCOR_COVTOT + USEMASK_BIASCOR_ZMUERR; }

    // - - - -  restore bugs - - - - - -
    if ( INPUTS.restore_bug_muzerr )
      { USEMASK = USEMASK_BIASCOR_COVTOT; } // not including VPEC uncertainties

    // - - - - - 

    muErrsq = muerrsq_biasCor(ievt, USEMASK, &istat_cov, fnam) ; 

    if ( muErrsq <= 1.0E-14 || muErrsq > 100.0 || isnan(muErrsq) ) {
      print_preAbort_banner(fnam);
      printf("\t z=%f  a=%f  b=%f  gDM=%f\n",
	     z, a, b, gDM);
      printf("\t ia,ib,ig = %d, %d, %d \n", ia, ib, ig);
      printf("\t istat_cov = %d \n", istat_cov);
      printf("\t IDSAMPLE=%d (%s) \n",
	     IDSAMPLE, SAMPLE_BIASCOR[IDSAMPLE].NAME );
      for(ipar=0; ipar < NLCPAR; ipar++ ) { 
	char *name = BIASCOR_NAME_LCFIT[ipar];
	float val  = INFO_BIASCOR.TABLEVAR.fitpar[ipar][ievt]; 
	float err  = INFO_BIASCOR.TABLEVAR.fitpar_err[ipar][ievt]; 
	printf("\t %3s = %f +_ %f \n", name, val, err); 
	fflush(stdout);
      }

      sprintf(c1err,"Invalid muErrsq=%f for ievt=%d (SNID=%s)", 
	      muErrsq, ievt, name );
      sprintf(c2err,"Something is messed up.");
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);     
    }

    muErr   = sqrt(muErrsq) ;    
    pull    = (muDif/muErr) ;

    // get 1d index
    i1d = CELL_MUCOVSCALE->MAPCELL[ia][ib][ig][iz][im][0][ic] ;

    if ( debug_mucovscale > 0 ) {
      INFO_BIASCOR.TABLEVAR.IMUCOV[ievt] = i1d;
      muDif_list[ievt]  = muDif;
      muErr_list[ievt]  = muErr;
      muBias_list[ievt] = muBias;

      // store raw muErr (RK, 9.14.2021)
      USEMASK     = USEMASK_BIASCOR_COVFIT;
      muErrsq_raw = muerrsq_biasCor(ievt, USEMASK, &istat_cov, fnam) ; 
      muErr_raw_list[ievt] = sqrt(muErrsq_raw);
    }

    SUM_SQMUDIF[i1d] += WGT_POP *  muDifsq ; // for diagnostic print only
    SUM_MUDIF[i1d]   += WGT_POP *  muDif ;   // for diagnostic print only

    NperCell = CELL_MUCOVSCALE->NperCell[i1d];
    CELL_MUCOVSCALE->WGT_POP[i1d][NperCell] = WGT_POP ;
    CELL_MUCOVSCALE->PULL[i1d][NperCell]    = pull ;
    if ( DO_MAD ) {
      CELL_MUCOVSCALE->ABSPULL[i1d][NperCell] = fabs(pull);
      if ( DO_COVADD ) {
	CELL_MUCOVADD->MURES[i1d][NperCell] = muDif;
	CELL_MUCOVADD->MUCOV[i1d][NperCell] = muErrsq;
      }
    }


    // realloc each i1d array ass needed to avoid using too much memory
    DO_REALLOC = (NperCell+1)%NPERCELL_REALLOC == 0 && NperCell > 0;

    if ( DO_REALLOC ) {
      newmem     = (NperCell+1+NPERCELL_REALLOC) * sizeof(double);
      CELL_MUCOVSCALE->WGT_POP[i1d] = 
	(double *)realloc(CELL_MUCOVSCALE->WGT_POP[i1d], newmem);
      CELL_MUCOVSCALE->PULL[i1d] = 
	(double *)realloc(CELL_MUCOVSCALE->PULL[i1d], newmem);

      if ( DO_MAD ) {
	CELL_MUCOVSCALE->ABSPULL[i1d] = 
	  (double *)realloc(CELL_MUCOVSCALE->ABSPULL[i1d], newmem);
      }
      if (DO_COVADD) {
	CELL_MUCOVADD->MURES[i1d] = 
	  (double *)realloc(CELL_MUCOVADD->MURES[i1d], newmem);
	CELL_MUCOVADD->MUCOV[i1d] = 
	  (double *)realloc(CELL_MUCOVADD->MUCOV[i1d], newmem);
      }

    } // end DO_REALLOC

    // increment sums to get average in each cell   
    CELL_MUCOVSCALE->NperCell[i1d]           += 1 ;
    CELL_MUCOVSCALE->WperCell[i1d]           += WGT_POP;
    CELL_MUCOVSCALE->AVG_z[i1d]              += (z * WGT_POP) ;
    CELL_MUCOVSCALE->AVG_m[i1d]              += (m * WGT_POP) ;
    CELL_MUCOVSCALE->AVG_LCFIT[INDEX_c][i1d] += (c * WGT_POP) ;

  } // end ievt


  // -------------------------------------------------
  double WN, AVG = -9.0, STD=-9.0, MAD=-9.0 ;
  int N;

  for(i1d=0; i1d < NCELL; i1d++ ) {

    MUSTD[i1d] = 0.0 ;
    
    N  = CELL_MUCOVSCALE->NperCell[i1d] ;
    WN = CELL_MUCOVSCALE->WperCell[i1d] ;

    if ( N < NperCell_min ) {       
      CELL_MUCOVSCALE->USE[i1d]   = false;
      CELL_MUCOVSCALE->AVG_z[i1d]           = UNDEFINED ;
      CELL_MUCOVSCALE->AVG_m[i1d]           = UNDEFINED ;
      CELL_MUCOVSCALE->AVG_LCFIT[INDEX_c][i1d] = UNDEFINED ;
      continue ; 
    }
    
    CELL_MUCOVSCALE->USE[i1d]                 = true;
    CELL_MUCOVSCALE->AVG_z[i1d]              /= WN ;
    CELL_MUCOVSCALE->AVG_m[i1d]              /= WN ;
    CELL_MUCOVSCALE->AVG_LCFIT[INDEX_c][i1d] /= WN ;


    // store MUSTD for diagnostic print below
    MUSTD[i1d] = STD_from_SUMS( (int)(WN+.5), SUM_MUDIF[i1d], SUM_SQMUDIF[i1d] );

    if ( DO_MAD ) {
      arrayStat_MEDIAN( N, CELL_MUCOVSCALE->ABSPULL[i1d], CELL_MUCOVSCALE->WGT_POP[i1d], 
			fnam, &MAD);
      SIG_PULL_MAD[i1d]   = 1.48 * MAD;
      ptr_MUCOVSCALE[i1d] = (float)(SIG_PULL_MAD[i1d]*SIG_PULL_MAD[i1d]) ;
    } 
    else {
      // STD
      arrayStat_STD( N, CELL_MUCOVSCALE->PULL[i1d], CELL_MUCOVSCALE->WGT_POP[i1d], 
		     fnam, &AVG, &STD);
      SIG_PULL_STD[i1d] = STD; 
      ptr_MUCOVSCALE[i1d] = (float)(SIG_PULL_STD[i1d]*SIG_PULL_STD[i1d]) ; 
    }

    if ( DO_COVADD ) {
      double sigInt;
      char   callfun[100];
      sprintf(callfun,"%s(j1d=%d,z=%.2f,c=%.2f,m=%.2f,IDSAMPLE=%d)",
	      fnam, i1d,
	      CELL_MUCOVSCALE->AVG_z[i1d],
	      CELL_MUCOVSCALE->AVG_LCFIT[INDEX_c][i1d],
	      CELL_MUCOVSCALE->AVG_m[i1d],
	      IDSAMPLE);
      OPTMASK = 1;  // 1 --> do NOT abort if sigInt < 0

      if ( i1d == INPUTS.debug_mucovscale ) {
	OPTMASK += 64;
	printf(" xxx %s: ========================================= \n", fnam);
	printf(" xxx %s: i1d=%d  IDSAMPLE=%d(%s) \n", 
	       fnam, i1d, IDSAMPLE, SAMPLE_BIASCOR[IDSAMPLE].NAME );
	printf(" xxx %s: ptr_MUCOVSCALE[%d] = %f   NperCell=%d\n", 
	       fnam, i1d, ptr_MUCOVSCALE[i1d], N );
	printf(" xxx %s: SIG_PULL_[STD,MAD][%d] = %f, %f \n",
	       fnam, i1d, SIG_PULL_STD[i1d], SIG_PULL_MAD[i1d] );
        sprintf(callfun,"%s(i1d=%d)", fnam, i1d); 
      }
      
      if ( INPUTS.restore_sn_unite ) 
	{ (void)OPTMASK  ; }  //  do nothing
      else 
	{ OPTMASK += 4; }   // enable new MAD feature in REFAC code

      if ( INPUTS.debug_flag == -922 ) { OPTMASK += 32 ; } // test mode

      sigInt =  
	sigint_muresid_list(N, 
			    CELL_MUCOVADD->MURES[i1d],
			    CELL_MUCOVADD->MUCOV[i1d], &WGT_IGNORE,
			    OPTMASK, callfun );	
    

      if (sigInt == 0.) { sigInt = 1.0e-12;}
      ptr_MUCOVADD[i1d] = sigInt*fabs(sigInt); // preserve the sign 

      if ( i1d == INPUTS.debug_mucovscale ) {
	printf(" xxx %s: store MUCOVADD[%d] = %.4f \n",
	       fnam, i1d, ptr_MUCOVADD[i1d]);  fflush(stdout);
      }
    }
  }  // end i1d loop
 
 
  // -------------------------
  // print errBias info in z bins
  int LPRINT ;
  LPRINT = !INPUTS.cutwin_only ;
  LPRINT = 0; // Sep 16 2025: remove this bulky output

  if ( LPRINT ) {

    double zlo, zhi ;  
    //    printf("NUMBER OF MASS BINS %d\n",NBINm);
    printf("\n");
    if ( DO_COVADD ){
      printf("                            "
	     "RMS(muDif)/RMS(Pull)/SIGINT/NSIM for \n");
    }
    else {
      printf("                            "
	     "RMS(muDif)/RMS(Pull)/NSIM for \n");
    }

    printf("  ia,ib,ig,im  z-range :   "
	   "    ic=0               ic=1                ic=2 \n");
    
    printf("  -------------------------------------------------"
	   "------------------------\n");
    fflush(stdout);
    
    for(ia=0; ia< NBINa; ia++ ) {
      for(ib=0; ib < NBINb; ib++ ) {      
	for(ig=0; ig < NBINg; ig++ ) {      
	  for(iz=0; iz < NBINz; iz++ ) {	
	    zlo = CELL_MUCOVSCALE->BININFO_z.lo[iz];
	    zhi = CELL_MUCOVSCALE->BININFO_z.hi[iz];
	    
	    for(im=0; im < NBINm; im++ ) {	
	      printf("  %d,%d,%d,%d  %.2f-%.2f : ",  ia,ib,ig,im, zlo, zhi );
	      for(ic=0; ic<3; ic++ ) {  
		i1d=CELL_MUCOVSCALE->MAPCELL[ia][ib][ig][iz][im][0][ic];
		N     = CELL_MUCOVSCALE->NperCell[i1d] ;
		muCOVscale = (double)ptr_MUCOVSCALE[i1d] ;
		STD        = MUSTD[i1d] ;
		if ( DO_COVADD ) {
		  double covint = (double)ptr_MUCOVADD[i1d];
		  double sigint = (covint/fabs(covint))*sqrt(fabs(covint));
		  printf("%6.3f/%5.3f/%5.3f/%5d ", 
			 STD, sqrt(muCOVscale), sigint, N );	  
		}
		else {
		  printf("%6.3f/%5.3f/%5d ",
			 STD, sqrt(muCOVscale), N );	  
		}
	      } // ic
	      printf("\n");     fflush(stdout);
	    } // im
	    printf("\n");     fflush(stdout);
	  } // iz
	} // ig
      } // ib
    } // ia
    
  } // end LPRINT

  // - - - - - - - - - - - - - - - - - - - 

  if ( debug_mucovscale > 0 ) {   
    write_debug_mucovcorr(IDSAMPLE, muDif_list, muBias_list, muErr_list, muErr_raw_list);
    free(muErr_list); free(muErr_raw_list); free(muDif_list);
  }  // end debug_mucovscale

  // - - - - - 
  print_debug_malloc(-1*debug_malloc,fnam);
  free(SUM_MUDIF);   free(SUM_SQMUDIF) ;  free(MUSTD);

  if ( DO_MAD ) {
    float fmem ; (void)fmem;
    fmem = malloc_double2D(-1, NCELL, 0, &CELL_MUCOVSCALE->WGT_POP);
    fmem = malloc_double2D(-1, NCELL, 0, &CELL_MUCOVSCALE->ABSPULL);
    fmem = malloc_double2D(-1, NCELL, 0, &CELL_MUCOVSCALE->PULL);

    /* xxxxxxx mark delete Jun 3 2026 xxxxxxxxx
    for (i1d=0; i1d<NCELL; i1d++) { 
      free(CELL_MUCOVSCALE->WGT_POP[i1d]); 
      free(CELL_MUCOVSCALE->ABSPULL[i1d]); 
      free(CELL_MUCOVSCALE->PULL[i1d]); 
    }
    free(CELL_MUCOVSCALE->ABSPULL);
    free(CELL_MUCOVSCALE->PULL);
    xxxxxxxx end mark xxxxxxx */

  }
  return;

} // end makeMap_sigmu_biasCor




// ======================================================
void  store_index_abg_biasCor(void) {

  // store alpha, beta, gamma, zcmb (ia,ib,ig iz) for each biasCor event.
  // 
  // Jul 16 2019: include gammaDM index (ig).

  int NSN = INFO_BIASCOR.TABLEVAR.NSN_ALL; 
  double a, b, g, z, Z ;
  int i, IA, IB, IG, IZ, iz, ID;
  char fnam[] = "store_index_abg_biasCor" ;

  // ------------ BEGIN ----------

  for(i=0; i < NSN; i++ ) {

    if ( INFO_BIASCOR.TABLEVAR.SIM_TEMPLATE_INDEX[i] != 0 ) { continue ; }

    ID  = (int)INFO_BIASCOR.TABLEVAR.IDSAMPLE[i];
    if ( ID < 0 ) { continue ; }


    get_abg_biasCor(i, &a, &b, &g, fnam); 
    Z      = (double)INFO_BIASCOR.TABLEVAR.SIM_ZCMB[i] ;  // true ZCMB
    z      = (double)INFO_BIASCOR.TABLEVAR.zhd[i] ;       // measured zcmb

    IA  = IBINFUN(a, &INFO_BIASCOR.BININFO_SIM_ALPHA,   1, fnam ) ;
    IB  = IBINFUN(b, &INFO_BIASCOR.BININFO_SIM_BETA,    1, fnam ) ;
    IG  = IBINFUN(g, &INFO_BIASCOR.BININFO_SIM_GAMMADM, 1, fnam ) ;
    IZ  = IBINFUN(Z, &CELLINFO_BIASCOR[ID].BININFO_z, 0, fnam ) ;
    iz  = IBINFUN(z, &CELLINFO_BIASCOR[ID].BININFO_z, 0, fnam ) ;

    INFO_BIASCOR.IA[i] = (int8_t)IA ;
    INFO_BIASCOR.IB[i] = (int8_t)IB ;
    INFO_BIASCOR.IG[i] = (int8_t)IG ;
    INFO_BIASCOR.IZ[i] = (int8_t)IZ ;
    INFO_BIASCOR.iz[i] = (int8_t)iz ;     

  } // end loop over biasCor rows

  return ; 

} // end store_index_abg_biasCor



// ==================================
double muresid_biasCor(int ievt ) {

  // Return muFit - muTrue for biasCor sample event "ievt"
  // Note that there is no bias correction here, just the
  // naive distance from Trip formula.
  //
  // Aug 22 2019: include dmHost term based on initial hostPar values.
  // Apr 02 2020: for BIASCOR_MU option, a,b = user input p1,p2
  // May 09 2024: fix to work for BayeSN
  // Aug 05 2026 TZ Tang: for BIASCOR_MU, use each event's own true a,b
  //   (fallback to user input if undefined) so multi-node grids do not
  //   inflate muCOVscale/muCOVadd/SIGINT_ABGRID.

  bool ISMODEL_LCFIT_SALT2  = INPUTS.ISMODEL_LCFIT_SALT2 ;
  bool ISMODEL_LCFIT_BAYESN = INPUTS.ISMODEL_LCFIT_BAYESN ;
  bool DOBIAS_MU = ( INPUTS.opt_biasCor & MASK_BIASCOR_MU     ) ;
  
  double z, a, b, g, M0, mB, x1, c, logmass, dmHost, hostPar[10];
  double zTrue, muFit, muTrue, muz, muDif ;
  double dlz, dlzTrue, dmu  ;
  char fnam[] = "muresid_biasCor" ;

  // ----------------- BEGIN ----------------

  M0     = M0_DEFAULT ;

  //  g        = (double)INFO_BIASCOR.TABLEVAR.SIM_GAMMADM[ievt] ;
  z        = (double)INFO_BIASCOR.TABLEVAR.zhd[ievt] ;
  logmass  = (double)INFO_BIASCOR.TABLEVAR.host_logmass[ievt];
  zTrue    = (double)INFO_BIASCOR.TABLEVAR.SIM_ZCMB[ievt];
  muTrue   = (double)INFO_BIASCOR.TABLEVAR.SIM_MU[ievt];
  
  dmHost = 0.0 ;
  if ( INPUTS.USE_GAMMA0 ) {
    hostPar[0] = INPUTS.parval[IPAR_GAMMA0];   // user-initial values
    hostPar[1] = INPUTS.parval[IPAR_GAMMA0+1];
    hostPar[2] = INPUTS.parval[IPAR_LOGMASS_CEN];
    hostPar[3] = INPUTS.parval[IPAR_LOGMASS_TAU];
    dmHost     = get_gammadm_host(z,logmass,hostPar);
  }

  // need true MU at observed redshift z for biasCor COSPAR. 
  // We don't have access to the biasCor COSPAR, so add 
  // mu-shift (dmu) to SIM_MU(biasCor) where
  //   dmu = mu(z,COSPAR_BBC) - mu(zTrue,COSPAR_BBC) 
  //
  // and COSPAR_BBC are the BBC-input cosmology params

  // get d_l for measured redshift 
  dlz      = cosmodl_forFit(z, z, INPUTS.COSPAR);  // zhel approx ok here

  // get d_l for true redshift
  dlzTrue  = cosmodl_forFit(zTrue, zTrue, INPUTS.COSPAR); // zhel approx ok here

  dmu    = 5.0*log10(dlz/dlzTrue) ;
  muz    = muTrue + dmu ;  // mu at measured z and biasCor COSPAR

  if ( ISMODEL_LCFIT_SALT2 ) {
    // TODO: make per-event a,b the default for all BIASCOR_MU
    //       (requires regenerating regression references)
    bool LEGACY_ab = ( DOBIAS_MU && !INPUTS.USE_ALPHA1 ) ;

    if ( LEGACY_ab ) {
      // legacy common user-input a,b; preserves current single-alpha results
      a  = INPUTS.parval[IPAR_ALPHA0];
      b  = INPUTS.parval[IPAR_BETA0];
    }
    else {
      // event's own true a,b (matches mu_obs convention); fallback if undefined
      get_abg_biasCor(ievt, &a, &b, &g, fnam);
      bool UNDEFINED_ab = ( a < -8.0 || b < -8.0 ) ;
      if ( DOBIAS_MU && UNDEFINED_ab ) {
	a  = INPUTS.parval[IPAR_ALPHA0];
	b  = INPUTS.parval[IPAR_BETA0];
      }
    }
    
    mB       = (double)INFO_BIASCOR.TABLEVAR.fitpar[INDEX_d][ievt] ; 
    x1       = (double)INFO_BIASCOR.TABLEVAR.fitpar[INDEX_s][ievt] ;
    c        = (double)INFO_BIASCOR.TABLEVAR.fitpar[INDEX_c][ievt] ;
    muFit  = mB + a*x1 - b*c + dmHost - M0 ;
  }
  else if ( ISMODEL_LCFIT_BAYESN ) {
    muFit = (double)INFO_BIASCOR.TABLEVAR.fitpar[INDEX_d][ievt];
  }
  else {
    muFit = -9.0; 
  }
  

  muDif  = muFit - muz ;

  return(muDif);

} // end muresid_biasCor


// ===============================================================
double muerrsq_biasCor(int ievt, int maskCov, int *istat_cov, char *msg) {

  // Created Sep 04 2017
  // Return squre of distance-modulus error for event "ievt"
  // of biasCor sample. 
  // 
  // Inputs:
  //   ievt   = event number for biasCor sample
  //   maskCov & 1 ==> include SALT2-fitted COV 
  //   maskCov & 2 ==> include intrinsic COV
  //   maskCov & 4 ==> include zMUERR from VPECERR  (Jun 8 2021)
  //   msg = name of calling function fo diagnostic only
  // 
  // Output:
  //   istat_cov is returned non-zero if the cov matrix was tweaked.
  //   Function returns square of error on distance modulus.
  //
  //  Jun 8 2021: check USEMASK_BIASCOR_ZMUERR option
  //



  bool DOCOVFIT     = ( (maskCov & USEMASK_BIASCOR_COVFIT)>0 ) ;
  bool DOCOVINT     = ( (maskCov & USEMASK_BIASCOR_COVINT)>0 ) ;
  bool DOZMUERR     = ( (maskCov & USEMASK_BIASCOR_ZMUERR)>0 ) ;
  
  int IDSAMPLE, OPTMASK;
  double zhd, zmuerr=0.0, a, b, gDM;
  double COVTOT[NLCPAR][NLCPAR] ;
  double COVINT[NLCPAR][NLCPAR] ;
  double COVTMP, muErrsq ;
  int  j0, j1 ;
  char *name ;
  char fnam[] = "muerrsq_biasCor" ;
  int LDMP = 0; // (ievt<10);

  // ------------- BEGIN -----------

  IDSAMPLE = (int)INFO_BIASCOR.TABLEVAR.IDSAMPLE[ievt] ;
  zhd      = (double)INFO_BIASCOR.TABLEVAR.zhd[ievt] ;

  get_abg_biasCor(ievt, &a, &b, &gDM, fnam);   

  
  //  ia       = (int)INFO_BIASCOR.IA[ievt] ;
  //  ib       = (int)INFO_BIASCOR.IB[ievt] ;
  //  ig       = (int)INFO_BIASCOR.IG[ievt] ;
  name     = INFO_BIASCOR.TABLEVAR.name[ievt];
  //  iz       = IBINFUN(zhd,  &INPUTS.BININFO_z, 0, "" );
  if ( DOCOVINT ) 
    { get_COVINT_biasCor(IDSAMPLE,zhd,a,b,gDM, COVINT); } // return COVINT
   
  //  check option to include intrinsic scatter matrix
  for(j0=0; j0<NLCPAR; j0++ )  { 
    for(j1=0;j1<NLCPAR;j1++ ) { 
      COVTMP = 0.0 ;
      if ( DOCOVFIT ) 
	{ COVTMP += (double)INFO_BIASCOR.TABLEVAR.covmat_fit[ievt][j0][j1]; }
      
      if ( DOCOVINT )	
	{ COVTMP += COVINT[j0][j1]; }

      COVTOT[j0][j1] = COVTMP ;
    } 
  }

  // fix matrix if it has bad eigenvalues (just like for data)
  OPTMASK=0;
  update_covMatrix( name, OPTMASK, NLCPAR, COVTOT, EIGMIN_COV, istat_cov ); 
  
  // compute error on distance, including covariances
  if ( DOZMUERR )  
    { zmuerr = (double)INFO_BIASCOR.TABLEVAR.zmuerr[ievt] ; }

  muErrsq = fcn_muerrsq(name, a, b, gDM, COVTOT, zhd, zmuerr, 0 );

  if (LDMP){
    printf("xxxx ---- \n");
    printf("xxxx %s dump for msg=%s\n", fnam,msg);
    printf("xxxx maskCov=%d, ievt=%d, name=%s \n", maskCov, ievt, name);
    printf("xxxx a=%.4f, b=%.4f, gDM=%.4f, COVTOT[0][0]=%f, COVTOT[1][1]=%f, COVTOT[0][1]=%f, zhd=%.4f, zmuerr=%.4f muErrsq=%f\n",
	   a,b,gDM,COVTOT[0][0], COVTOT[1][1], COVTOT[0][1], zhd, zmuerr, muErrsq);
    fflush(stdout);
  }

  return(muErrsq);

} // end muerrsq_biasCor


// ============================================================
void get_COVINT_biasCor(int IDSAMPLE, double z, 
			double alpha, double beta, double gammadm,
			double (*COVINT)[NLCPAR] ) {

  // Created Sep 5 2017
  // For input values(IDSAMPLE,z,alpha,beta), return
  // 3x3 intrinsic scatter matrix for biasCor sample: 
  //  --> return COVINT[3][3]
  //
  // Note that this function can be used for both the
  // biasCor sample and the data.
  //
  // Intrinsic scatter matrix is stored at the a,b 
  // corners, so need to interpolate.
  //
  // Nov 16 2018: alpha,beta min -> 1.0E-5 (was 1.0E-4)

  int  Na       = INFO_BIASCOR.BININFO_SIM_ALPHA.nbin ;
  int  Nb       = INFO_BIASCOR.BININFO_SIM_BETA.nbin ;
  int  Ng       = INFO_BIASCOR.BININFO_SIM_GAMMADM.nbin ;
  INTERPWGT_AlphaBetaGammaDM INTERPWGT ;
  int j0, j1, iz, ia, ib, ig ;
  int LDMP = 0 ;
  int DUMPFLAG_abWGT = LDMP ;
  double WGT, COVTMP ;
  char fnam[] = "get_COVINT_biasCor" ;

  // -------------- BEGIN ----------------

  // check for valid arguments
  if ( IDSAMPLE < 0 || z<0.0 || alpha < 1.0E-5 || beta < 1.0E-5 ) {
    sprintf(c1err, "Invalid argument(s)");
    sprintf(c2err, "IDSAMPLE=%d  z=%.4f  a=%.4f  b=%.4f  g=%.3f", 
	    IDSAMPLE, z, alpha, beta, gammadm );
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  zero_COV(COVINT);

  if ( LDMP ) {
    printf("\n xxx ------------------------ \n");
    printf(" xxx IDSAMP=%d  z=%.4f  a=%.4f  b=%.4f  g=%.3f\n",
	   IDSAMPLE, z, alpha, beta, gammadm );
    fflush(stdout);
  }

  // convert redshift to index
  iz  = IBINFUN(z, &CELLINFO_BIASCOR[IDSAMPLE].BININFO_z, 0, "" );

  // get alpha,beta interp weights
  get_INTERPWGT_abg(alpha, beta, gammadm, DUMPFLAG_abWGT, 
		    &INTERPWGT, fnam );

  for(j0=0; j0<NLCPAR; j0++ )  { 
    for(j1=0; j1<NLCPAR; j1++ )  { 

      for(ia=0; ia<Na; ia++ ) {
	for(ib=0; ib<Nb; ib++ ) {
	  for(ig=0; ig<Ng; ig++ ) {
	    WGT    = INTERPWGT.WGT[ia][ib][ig] ; 
	    COVTMP = INFO_BIASCOR.COVINT[IDSAMPLE][iz][ia][ib][ig].VAL[j0][j1];
	    COVINT[j0][j1] += ( WGT * COVTMP );
	  } // end ig
	} // end ib
      } // end ia

      if ( LDMP ) {
	printf(" xxx COVINT[%d][%d] = %f \n",
	       j0, j1, COVINT[j0][j1] ); fflush(stdout);
      }

    }  // j1
  }  // j0

  if ( LDMP ) {  debugexit(fnam); } 

  return ;

} // end get_COVINT_biasCor
 

// =======================================
void  write_COVINT_biasCor(void) {

  // Open text file [prefix].COVINT and each COV matrix
  // to table row  in text file.

  int  NSAMPLE  = NSAMPLE_BIASCOR ;
  int  Na       = INFO_BIASCOR.BININFO_SIM_ALPHA.nbin ;
  int  Nb       = INFO_BIASCOR.BININFO_SIM_BETA.nbin ;
  int  Ng       = INFO_BIASCOR.BININFO_SIM_GAMMADM.nbin ;
  int  idsample, Nz, ia ,ib, ig, iz, NEVT, k0 ;
  int  IROW=0 ;
  FILE *fp;
  double z, a, b, g, cov, rho, covDiag, sigma[NLCPAR] ;
  char outFile[200], cline[200], cval[12] ;
  char fnam[] = "write_COVINT_biasCor" ;  (void)fnam;

  // ------------ BEGIN ----------------

  sprintf(outFile,"%s.COVINT", INPUTS.PREFIX );
  fp = fopen(outFile,"wt");
  check_file_pointer(fp, outFile, "wt", fnam);

  fprintf(fp, "# REDCOV01 = COVINT(mB,x1)/(sigma_mB*sigma_x1) \n");
  fprintf(fp, "# REDCOV02 = COVINT(mB,c )/(sigma_mB*sigma_c ) \n");
  fprintf(fp, "# REDCOV12 = COVINT(x1,c )/(sigma_x1*sigma_c ) \n");
  fprintf(fp, "# \n");

  fprintf(fp, "VARNAMES: "
	  "ROW NEVT IDSAMPLE z alpha beta gammaDM"    // 7
	  "sigma_mB sigma_x1 sigma_c "            // 3
	  "REDCOV01  REDCOV02 REDCOV12 "          // 3
	  "\n" );
  
  for(idsample=0; idsample < NSAMPLE; idsample++ ) {
    Nz       = CELLINFO_BIASCOR[idsample].BININFO_z.nbin ;
    for(iz=0; iz < Nz; iz++ ) {
      for(ia=0; ia < Na; ia++ ) {
	for(ib=0; ib < Nb; ib++ ) {
	  for(ig=0; ig < Ng; ig++ ) {
	    IROW++ ; 
	    NEVT = INFO_BIASCOR.NEVT_COVINT[idsample][iz][ia][ib][ig]; 
	    z    = CELLINFO_BIASCOR[idsample].BININFO_z.avg[iz] ;
	    a    = INFO_BIASCOR.BININFO_SIM_ALPHA.avg[ia] ;
	    b    = INFO_BIASCOR.BININFO_SIM_ALPHA.avg[ib] ;
	    g    = INFO_BIASCOR.BININFO_SIM_GAMMADM.avg[ig] ;
	    cline[0] = 0 ;

	    sprintf(cline,"ROW: "
		    "%3d %4d %d %.3f %4.2f %4.2f %4.2f",
		    IROW, NEVT, idsample, z, a, b, g );

	    for(k0=0; k0<NLCPAR; k0++ ) {
	      covDiag=INFO_BIASCOR.COVINT[idsample][iz][ia][ib][ig].VAL[k0][k0];
	      sigma[k0] = sqrt(covDiag);
	      sprintf(cval," %7.4f ", sigma[k0]);    strcat(cline, cval);
	      // xxx mark sprintf(cline,"%s %7.4f ", cline, sigma[k0] );
	    }
	  
	    // REDCOV01
	    cov = INFO_BIASCOR.COVINT[idsample][iz][ia][ib][ig].VAL[0][1] ;
	    rho = cov / (sigma[0]*sigma[1]);
	    sprintf(cval," %7.4f ", rho);	    strcat(cline, cval);
	    // xxx mark sprintf(cline,"%s %7.4f ", cline, rho );

	    // REDCOV02
	    cov = INFO_BIASCOR.COVINT[idsample][iz][ia][ib][ig].VAL[0][2] ;
	    rho = cov / (sigma[0]*sigma[2]);
	    sprintf(cval," %7.4f ", rho);	    strcat(cline, cval);
	    // xxx mark sprintf(cline,"%s %7.4f ", cline, rho );

	    // REDCOV12
	    cov = INFO_BIASCOR.COVINT[idsample][iz][ia][ib][ig].VAL[1][2] ;
	    rho = cov / (sigma[1]*sigma[2]);
	    sprintf(cval," %7.4f ", rho);	    strcat(cline, cval);
	    // xxx mark sprintf(cline,"%s %7.4f ", cline, rho );
	    
	    fprintf(fp,"%s\n", cline);
	    
	  } 
	}
      }
    }
  }

  fclose(fp);
  return ;

} // end void   write_COVINT_biasCor


// ===============================================
void  dump_COVINT_biasCor(int idsample, int iz, int ia, int ib, int ig) {

  // Screen dump COVINT for the input indices.

  int k0, k1, NEVT ;
  double covDiag, cov, sigma0, sigma1, rho ;
  double zlo = CELLINFO_BIASCOR[idsample].BININFO_z.lo[iz] ;
  double zhi = CELLINFO_BIASCOR[idsample].BININFO_z.hi[iz] ;
  char *parName ;
  COV_DEF *COV_LOCAL;
  char fnam[] = "dump_COVINT_biasCor" ;

  // ------------- BEGIN --------------

  //INFO_BIASCOR.COVINT[idsample][iz][ia][ib].VAL[k0][k0] ; }

  NEVT = INFO_BIASCOR.NEVT_COVINT[idsample][iz][ia][ib][ig] ; 
  COV_LOCAL = &INFO_BIASCOR.COVINT[idsample][iz][ia][ib][ig] ;
  
  fprintf(FP_STDOUT,"\n");
  fprintf(FP_STDOUT,"# ----------------------------------------- \n");
  fprintf(FP_STDOUT,"# %s: \n", fnam);
  fprintf(FP_STDOUT,
	 "#   idsample=%d  iz=%d(%.3f-%.3f)  ia,ib,ig=%d,%d,%d   NEVT=%d\n", 
	 idsample, iz,zlo,zhi, ia,ib,ig, NEVT);


  for(k0=0; k0 < NLCPAR; k0++ ) {   
    covDiag = (*COV_LOCAL).VAL[k0][k0] ;     
    sigma0  = sqrt(covDiag);
    parName = BIASCOR_NAME_LCFIT[k0] ;

    fprintf(FP_STDOUT, "\t sigma(%2s) = %7.4f | ", parName, sigma0 );
    for(k1=0; k1 < NLCPAR; k1++ ) {
      // print reduced COV here ...
      covDiag = (*COV_LOCAL).VAL[k1][k1] ;
      cov     = (*COV_LOCAL).VAL[k0][k1] ;
      sigma1  = sqrt(covDiag);
      rho     = cov/(sigma0*sigma1);
      fprintf(FP_STDOUT," %8.4f ", rho);
    }
    fprintf(FP_STDOUT,"\n");
  }
  fflush(FP_STDOUT);

  return ;

} // end dump_COVINT_biasCor


// =====================================
void init_COVINT_biasCor(void) {

  // Jan 2018
  // Compute and store intrinsic scatter matrix for biasCor.
  //
  // * For traditional model (IDEAL_COVINT=0), 
  //   set COV[0][0] = sigma_int^2
  //
  // * For emprical method (IDEAL_COVINT=1), compute COV in bins of
  //   idsample,redshift,alpha,beta
  //
  // Jun 7 2024: use WGT_POP
  
  int  DO_IDEAL_COVINT = ( INPUTS.opt_biasCor & MASK_BIASCOR_COVINT ) ;
  int  DO_COV00_ONLY   = ( DO_IDEAL_COVINT ==0 ) ;
  int  NSAMPLE  = NSAMPLE_BIASCOR ;
  int  NROW_TOT = INFO_BIASCOR.TABLEVAR.NSN_ALL ; 
  int  Na       = INFO_BIASCOR.BININFO_SIM_ALPHA.nbin ;
  int  Nb       = INFO_BIASCOR.BININFO_SIM_BETA.nbin ;
  int  Ng       = INFO_BIASCOR.BININFO_SIM_GAMMADM.nbin ;
  int  Nz, idsample, iz, ia, ib, ig, ievt, ipar, ipar2 ; 
  double sigInt, COV, WGT_POP ;
  char fnam[] = "init_COVINT_biasCor" ;

  //  int DOTEST_SIGINT_ONLY = 1 ; // traditional sigma_int model (debug only)

  // ------------- BEGIN ---------------

  sprintf(BANNER,"%s:", fnam);
  fprint_banner(FP_STDOUT,BANNER); 

  fprintf(FP_STDOUT,
	 "\t Compute Intrinsic Matrix (COVINT) from BiasCor Sample.\n");
  fprintf(FP_STDOUT,
	 "\t COVINT -> bins of IDSAMPLE, Redshift, Alpha, Beta, GammaDM\n");
  fflush(FP_STDOUT);

  // zero out entire COV matrix.
  // For traditional sigma_int model (IDEAL_COVINT=0), set COV[0][0]
  for(idsample=0; idsample < NSAMPLE; idsample++ ) {
    zero_COV(INFO_BIASCOR.COVINT_AVG[idsample].VAL) ;
    Nz       = CELLINFO_BIASCOR[idsample].BININFO_z.nbin ;
    for(iz=0; iz < Nz; iz++ ) {
      for(ia=0; ia < Na; ia++ ) {
	for(ib=0; ib < Nb; ib++ ) {
	  for(ig=0; ig < Ng; ig++ ) {
	    zero_COV(INFO_BIASCOR.COVINT[idsample][iz][ia][ib][ig].VAL) ;
	    INFO_BIASCOR.NEVT_COVINT[idsample][iz][ia][ib][ig] = 0 ;
	    INFO_BIASCOR.SUMWGT_COVINT[idsample][iz][ia][ib][ig] = 0.0 ;
	    if ( DO_COV00_ONLY ) {
	      sigInt = INFO_BIASCOR.SIGINT_ABGRID[idsample][ia][ib][ig]; 
	      COV    = (sigInt * sigInt) ;
	      INFO_BIASCOR.COVINT[idsample][iz][ia][ib][ig].VAL[0][0] = COV ;
	    }

	  } // end ig
	} // end ib
      } // and ia
    } // ene iz
  }  // end idsample


  if ( DO_COV00_ONLY ) { return ; }

  // - - - - - - - - - - - - - - - - - - - - - - - - - 
  // - - - - - - - - - - - - - - - - - - - - - - - - - 
  // If we get here, compute full COV matrix in bins of 
  // IDSAMPLE, z, a, b  
  //   COV(x,y) = sum[(x-xtrue)*(y-ytrue) ] / N

  int NBIASCOR_IDEAL=0, NBIASCOR_CUTS=0 ;
  double tmpVal, tmpVal2, x0_IDEAL, mB_IDEAL ;

  for(ievt=0; ievt < NROW_TOT; ievt++ ) {

    // apply selection
    if ( INFO_BIASCOR.TABLEVAR.CUTMASK[ievt] ) { continue; }
    NBIASCOR_CUTS++ ;

    WGT_POP = WGT_biasCor_population(ievt,fnam);
    
    // check for valid IDEAL fit params 
    tmpVal = INFO_BIASCOR.TABLEVAR.fitpar_ideal[INDEX_d][ievt];
    if ( tmpVal > 900.0 ) { continue ; }
    
    // mB_IDEAL is corrupt, so hack fix based on x0
    x0_IDEAL = (double)INFO_BIASCOR.TABLEVAR.x0_ideal[ievt] ;
    mB_IDEAL = -2.5*log10(x0_IDEAL);
    INFO_BIASCOR.TABLEVAR.fitpar_ideal[INDEX_d][ievt] = (float)mB_IDEAL;

    // reject mB outliers:
    tmpVal = 
      INFO_BIASCOR.TABLEVAR.fitpar_ideal[INDEX_d][ievt] -
      INFO_BIASCOR.TABLEVAR.SIM_FITPAR[INDEX_d][ievt] ;
    if ( fabs(tmpVal) > 1.0 ) { continue ; }

    idsample = (int)INFO_BIASCOR.TABLEVAR.IDSAMPLE[ievt];
    ia       = (int)INFO_BIASCOR.IA[ievt] ; // true alpha index
    ib       = (int)INFO_BIASCOR.IB[ievt] ; // true beta index
    ig       = (int)INFO_BIASCOR.IG[ievt] ; // true gamma DM

    // use true or meaured redshift ??? [7.01.2020]
    iz       = (int)INFO_BIASCOR.IZ[ievt] ; // true zcmb index

    INFO_BIASCOR.NEVT_COVINT[idsample][iz][ia][ib][ig]++ ;
    INFO_BIASCOR.SUMWGT_COVINT[idsample][iz][ia][ib][ig] += WGT_POP;

    for(ipar=0; ipar < NLCPAR; ipar++ ) {
      for(ipar2=ipar; ipar2 < NLCPAR; ipar2++ ) {

	tmpVal = 
	  INFO_BIASCOR.TABLEVAR.fitpar_ideal[ipar][ievt] -
	  INFO_BIASCOR.TABLEVAR.SIM_FITPAR[ipar][ievt] ;

	tmpVal2 = 
	  INFO_BIASCOR.TABLEVAR.fitpar_ideal[ipar2][ievt] -
	  INFO_BIASCOR.TABLEVAR.SIM_FITPAR[ipar2][ievt] ;

	/* xxxxxxxxxxxx
	if ( ievt < 100 && ipar==0 && ipar2==0 ) {
	  printf(" xxx diff[%d][%d] = %f, %f \n",
		 ipar, ipar2, tmpVal, tmpVal2 );
	}
	xxxxxxxxxxx*/

	INFO_BIASCOR.COVINT[idsample][iz][ia][ib][ig].VAL[ipar][ipar2] 
	  += WGT_POP * (tmpVal * tmpVal2) ;

	// set symmetric part of COVINT
	INFO_BIASCOR.COVINT[idsample][iz][ia][ib][ig].VAL[ipar2][ipar] =
	  INFO_BIASCOR.COVINT[idsample][iz][ia][ib][ig].VAL[ipar][ipar2] ;
      }
    }

    NBIASCOR_IDEAL++ ;

  } // end ievt loop


  fprintf(FP_STDOUT, "\t %d of %d BiasCor events have IDEAL fit params. \n",
	 NBIASCOR_IDEAL, NBIASCOR_CUTS);
  fflush(FP_STDOUT) ;

  // - - - - - - - - - - - - - - - - - 

  // divide each sum-term by N, and load symmetric part of matrix
  int N, SUMWGT ;
  double XNINV;

  for(idsample=0; idsample < NSAMPLE; idsample++ ) {
    Nz       = CELLINFO_BIASCOR[idsample].BININFO_z.nbin ;
    for(iz=0; iz < Nz; iz++ ) {
      for(ia=0; ia < Na; ia++ ) {
	for(ib=0; ib < Nb; ib++ ) {
	  for(ig=0; ig < Ng; ig++ ) {
	  
	    N      = INFO_BIASCOR.NEVT_COVINT[idsample][iz][ia][ib][ig];
	    SUMWGT = INFO_BIASCOR.SUMWGT_COVINT[idsample][iz][ia][ib][ig]; 
	    if ( N > 0 ) {
	      XNINV = 1.0/SUMWGT;
	      scale_COV( XNINV, INFO_BIASCOR.COVINT[idsample][iz][ia][ib][ig].VAL );
	    }
	    
	    
	    if ( iz < -4 ) { dump_COVINT_biasCor(idsample,iz,ia,ib,ig); }
	  } // end ig
	}
      }
    }
  }

  
  write_COVINT_biasCor();


  return ;

} // end init_COVINT_biasCor


// ======================================================
void  init_sigInt_biasCor_SNRCUT(int IDSAMPLE) {

  // Estimate sigInt for biasCor sample using very high SNR subset.
  // Jun 17 2016: compute sigInt in each alpha & beta bin. 
  // Jan 25,2018
  //   + set SKIPZFLAG_BIASCOR flag
  //   + abort if NUSE[ia][ib] < 10
  // Oct 08 2018: 
  //   + new input IDSAMPLE to allow option of sigint(IDSAMPLE)
  //
  // Jun 2 2019:
  //   MUDIF and MUERSQ are now global instead of local in 
  //   case they can take too much memory for local.
  //
  // Jul 16 2019: add gamma (ig) dimension
  // Dec 11 2019: 
  //   + abort if muErrsq < 0 or if NUSE exceeds bound.
  //   + return immediately of 1D+5DCUT is set.
  //
  // July 25 2021: refactor to use sigint_muresid_list utility.
  //
  // May 30 2023: for fixed INPUTS.sigint_biasCor, remove special treatment
  //              for MUCOVADD option.
  //
  // May 20 2024: apply WGT
  // Apr 07 2025: minor update to avoid duplicate recalculation for each IDSAMPLE

  int  DO_SIGINT_SAMPLE = ( INPUTS.opt_biasCor & MASK_BIASCOR_SIGINT_SAMPLE ) ;
  int  DOCOR_1D5DCUT    = ( INPUTS.opt_biasCor & MASK_BIASCOR_1D5DCUT );
  int  debug_malloc     = INPUTS.debug_malloc ;
  int  MINEVT_SIGINT_COMPUTE = 50; // abort if fewer events in ia,ib,ig bin

  int DOPRINT = ( IDSAMPLE==0 || DO_SIGINT_SAMPLE ) ; 

  int  NROW_malloc, istat_cov, NCOVFIX, MEMD, cutmask ;
  int  i, isp, ia, ib, ig ;

  double muErrsq,  muDif, sigInt ;
  int    NSNRCUT, NTMP, NBINa, NBINb, NBINg, USEMASK;
  int        *ptr_CUTMASK ;
  short int  *ptr_IDSAMPLE ;

  int      NUSE[MXa][MXb][MXg];
  double  *MUDIF[MXa][MXb][MXg];
  double  *MUERRSQ[MXa][MXb][MXg];
  double  *WGT_POP[MXa][MXb][MXg]; 

  double SIGINT_AVG=0.0, SIGINT_ABGRID[MXa][MXb][MXg] ; 

  //  int  LDMP = 0 ;

  char *NAME, callFun[60], str_IDSAMPLE[60];
  char fnam[]   = "init_sigInt_biasCor_SNRCUT" ;

  // ------------------- BEGIN -------------------

  if ( DOCOR_1D5DCUT ) { return ; }

  fprintf(FP_STDOUT,"\n");

  NBINa        = INFO_BIASCOR.BININFO_SIM_ALPHA.nbin ;
  NBINb        = INFO_BIASCOR.BININFO_SIM_BETA.nbin ;
  NBINg        = INFO_BIASCOR.BININFO_SIM_GAMMADM.nbin ;
  ptr_CUTMASK  = INFO_BIASCOR.TABLEVAR.CUTMASK;
  ptr_IDSAMPLE = INFO_BIASCOR.TABLEVAR.IDSAMPLE ;

  // ---------------------------------------
  // check option for user to fix sigmb_biascor
  sigInt = INPUTS.sigint_biasCor ;
  if ( sigInt >= 0.0 ) {
    fprintf(FP_STDOUT,
	    " sigInt -> %.3f from user input sigmb_biascor key IDSAMPLE=%d\n", 
	    sigInt, IDSAMPLE);
    fflush(FP_STDOUT);
    SIGINT_AVG = sigInt ;

    for(ia=0; ia < NBINa; ia++ ) {
      for(ib=0; ib < NBINb; ib++ ) {
    	for(ig=0; ig < NBINg; ig++ ) {
    	  SIGINT_ABGRID[ia][ib][ig] = sigInt ;
   	}  
       }
     }

    goto  LOAD_GLOBALS ;

  }


  // ---------------------------------------
  // check option to compute sigInt for each IDSAMPLE
  sprintf(str_IDSAMPLE,"all IDSAMPLEs"); // default comment string

  if ( DO_SIGINT_SAMPLE ) {
    fprintf(FP_STDOUT," %s for IDSAMPLE=%d (%s): \n",
	   fnam, IDSAMPLE,  SAMPLE_BIASCOR[IDSAMPLE].NAME );
    sprintf(str_IDSAMPLE,"IDSAMPLE=%d", IDSAMPLE); 
  }
  else if ( IDSAMPLE == 0 ) {
    fprintf(FP_STDOUT, " %s for all IDSAMPLEs combined: \n", fnam);
  }
  else { 
    // Apr 7 2025: for IDSAMPLE>0 copy sigint[IDSAMPLE=0] into local array and jump to load
    for(ia=0; ia < NBINa; ia++ ) {
      for(ib=0; ib < NBINb; ib++ ) {
	for(ig=0; ig < NBINg; ig++ ) {
	  SIGINT_ABGRID[ia][ib][ig] = INFO_BIASCOR.SIGINT_ABGRID[0][ia][ib][ig];	    
	}
      }
    }
    goto  LOAD_GLOBALS ;
    
  } 

  // - - - - - - - - - - - - 
  fflush(FP_STDOUT) ;

  NROW_malloc = INFO_BIASCOR.NCUT_SNRMIN_SIGINT ;
  MEMD        = NROW_malloc * sizeof(double) ;
  print_debug_malloc(+1*debug_malloc,fnam);
  for(ia=0; ia < NBINa; ia++ ) {
    for(ib=0; ib < NBINb; ib++ ) {
      for(ig=0; ig < NBINg; ig++ ) {
	MUDIF[ia][ib][ig]    = (double*) malloc ( MEMD );
	MUERRSQ[ia][ib][ig]  = (double*) malloc ( MEMD ) ;
	WGT_POP[ia][ib][ig]  = (double*) malloc ( MEMD ) ;	
	NUSE[ia][ib][ig]     = NCOVFIX = 0 ;
      }
    }
  }

  // skip z-cut to ensure events with SNR>60.
  // This allows, for example, doing BBC fits only at high-z.

  NSNRCUT=0;

  for(isp = 0; isp < INFO_BIASCOR.NCUT_SNRMIN_SIGINT; isp++ ) {

    i = INFO_BIASCOR.IROW_SNRMIN_SIGINT[isp];
          
    // apply selection without BIASCOR-z cut (but keep global z cut)
    cutmask  = ptr_CUTMASK[i] ;
    cutmask -= (cutmask & CUTMASK_LIST[CUTBIT_zBIASCOR]);

    if ( cutmask ) { continue; }

    // check option for IDSAMPLE-dependent sigint (Oct 2018)
    if ( DO_SIGINT_SAMPLE && (IDSAMPLE != ptr_IDSAMPLE[i]) ) 
      { continue ; }

    NSNRCUT++ ;
    NAME   = INFO_BIASCOR.TABLEVAR.name[i] ;
    muDif  = muresid_biasCor(i); 

    // compute error with no intrinsic scatter (just use data COVFIT)
    USEMASK = USEMASK_BIASCOR_COVFIT + USEMASK_BIASCOR_ZMUERR;
    muErrsq = muerrsq_biasCor(i, USEMASK, &istat_cov, fnam) ;

    if ( muErrsq < 0.0 ) {
      sprintf(c1err,"Invalid muErrsq[%d] = %f < 0  SNID=%s",
	      i, muErrsq, NAME );
      sprintf(c2err,"muDif=%le ", muDif);
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);   
    }

    if ( isnan(muErrsq) || isnan(muDif) ) {
      sprintf(c1err,"isnan trap for SNID = %s (irow=%d)", NAME, i);
      sprintf(c2err,"muErrsq=%le, muDif=%le ", muErrsq, muDif);
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);   
    }


    if ( istat_cov < 0 ) { NCOVFIX++ ; }    

    ia = (int)INFO_BIASCOR.IA[i];
    ib = (int)INFO_BIASCOR.IB[i];
    ig = (int)INFO_BIASCOR.IG[i]; 

    NTMP = NUSE[ia][ib][ig];
    MUDIF[ia][ib][ig][NTMP]   = muDif ;
    MUERRSQ[ia][ib][ig][NTMP] = muErrsq ;
    WGT_POP[ia][ib][ig][NTMP] = WGT_biasCor_population(i,fnam);   
    NUSE[ia][ib][ig]++ ;
    
    if ( NUSE[ia][ib][ig] >= NROW_malloc ) {
      sprintf(c1err,"NUSE[ia,ib,ig=%d,%d,%d] = %d exceeds malloc size",
	      ia, ib, ig, NUSE[ia][ib][ig] );
      sprintf(c2err,"NROW_malloc = %d", NROW_malloc);
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);     
    }
  
  } // end loop over biasCor sample


  // -------------------------------------------------

  SIGINT_AVG = 0.0 ;
  int OPTMASK = 2; // 2-> use WGT_POP for sigint_muresid 
  
  for(ia=0; ia < NBINa; ia++ ) {
    for(ib=0; ib < NBINb; ib++ ) {    
      for(ig=0; ig < NBINg; ig++ ) {
	
	NTMP     = NUSE[ia][ib][ig] ;
	if ( NTMP < MINEVT_SIGINT_COMPUTE ) {
	  sprintf(c1err,"NUSE[ia,ib,ig=%d,%d,%d] = %d < %d",
		  ia, ib, ig, NTMP, MINEVT_SIGINT_COMPUTE );
	  sprintf(c2err,"Check biasCor events with SNR> %.1f",
		  INPUTS.snrmin_sigint_biasCor ) ;
	  errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);     
	}
	
	sprintf(callFun,"%s(ia,ib,ig=%d,%d,%d)", fnam, ia, ib, ig);
	sigInt =
	  sigint_muresid_list(NUSE[ia][ib][ig], MUDIF[ia][ib][ig],
			      MUERRSQ[ia][ib][ig], WGT_POP[ia][ib][ig],
			      OPTMASK, callFun );
	
	// load SIGINT value
	SIGINT_ABGRID[ia][ib][ig] = sigInt  ;
	SIGINT_AVG               += sigInt  ;

	if ( DOPRINT ) {
	  fprintf(FP_STDOUT,"    sigInt[ia,ib,ig=%d,%d,%d] = %.4f "
		  "(%d evt with %s & SNR>%.0f) \n", 
		  ia, ib, ig, sigInt, NUSE[ia][ib][ig], 
		  str_IDSAMPLE, INPUTS.snrmin_sigint_biasCor );
	  fflush(FP_STDOUT);
	}
      
      } // ig
    } // ib
  } // ia

 
  SIGINT_AVG /= (double)( NBINa*NBINb*NBINg) ;

  // free memory
  print_debug_malloc(-1*debug_malloc,fnam);
  for(ia=0; ia < NBINa; ia++ ) {
    for(ib=0; ib < NBINb; ib++ ) {
      for(ig=0; ig < NBINg; ig++ ) {
	free(MUDIF[ia][ib][ig] )   ;
	free(MUERRSQ[ia][ib][ig] ) ;  
      }
    }
  } 
 

 LOAD_GLOBALS:

  INFO_BIASCOR.SIGINT_AVG = SIGINT_AVG;
  for(ia=0; ia < NBINa; ia++ ) {
    for(ib=0; ib < NBINb; ib++ ) {
      for(ig=0; ig < NBINg; ig++ ) {
	INFO_BIASCOR.SIGINT_ABGRID[IDSAMPLE][ia][ib][ig] = 
	  SIGINT_ABGRID[ia][ib][ig] ; 
      }
    }
  }
  
  return ;

} // end init_sigInt_biasCor_SNRCUT



// =====================================================
void get_abg_biasCor(int ievt, double *a, double *b, double *g, char *callFun) {

  // Created May 2024 by R.Kessler
  // Utility to return alpha, beta, gamma for biasCor event with index ievt.
  // For BAYESN, return fixed values since alpha, beta, gamma array is not defined.

  char fnam[] = "get_abg_biasCor" ;

  if ( INPUTS.ISMODEL_LCFIT_SALT2 ) {
    *a     = (double)INFO_BIASCOR.TABLEVAR.SIM_ALPHA[ievt] ;
    *b     = (double)INFO_BIASCOR.TABLEVAR.SIM_BETA[ievt] ;
    *g     = (double)INFO_BIASCOR.TABLEVAR.SIM_GAMMADM[ievt] ;
  }
  else if ( INPUTS.ISMODEL_LCFIT_BAYESN) {
    *a = *b = *g = SIM_ABG_BAYESN ;
  }
  else {
    sprintf(c1err,"ISMODEL_LCFIT is undefined (expected SALT2 or BAYESN)");
    sprintf(c2err,"ievt = %d  callFun=%s", ievt, callFun);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }
  
  
} // end get_abg_biasCor

// =====================================================
void LOAD_SIGINT_ABGRID(double sigInt, int IDSAMPLE){

  // Loads the sigInt abgrid with a CONSTANT value only

  int NBINa        = INFO_BIASCOR.BININFO_SIM_ALPHA.nbin ;
  int NBINb        = INFO_BIASCOR.BININFO_SIM_BETA.nbin ;
  int NBINg        = INFO_BIASCOR.BININFO_SIM_GAMMADM.nbin ;
  int ia,ib,ig;

  INFO_BIASCOR.SIGINT_AVG = sigInt;

  for(ia=0; ia < NBINa; ia++ ) {
    for(ib=0; ib < NBINb; ib++ ) {
      for(ig=0; ig < NBINg; ig++ ) {
        INFO_BIASCOR.SIGINT_ABGRID[IDSAMPLE][ia][ib][ig] = sigInt ;
      }
    }
  }
  return ;
} // end LOAD_SIGINT_ABGRID

// ===========================================
void zero_COV(double (*COV)[NLCPAR] ) {
  int j0, j1;  
  for(j0=0; j0<NLCPAR; j0++ )  { 
    for(j1=0;j1<NLCPAR;j1++ ) {  COV[j0][j1] = 0.0 ; }
  }
  return ;
} // end zero_COV

void scale_COV(double scale, double (*COV)[NLCPAR] ) {
  int j0, j1;  
  for(j0=0; j0<NLCPAR; j0++ )  { 
    for(j1=0;j1<NLCPAR;j1++ ) {  COV[j0][j1] *= scale ; }
  }
  return ;
} // end scale_COV



// ==============================================
void  makeSparseList_biasCor(void) {

  // Created Dec 21 2017
  // make sparse BIASCOR list for this IDSAMPLE with cuts,
  // so that later loops are faster.
  //
  // Jul 28 2025: check option to write "CID IDSAMPLE IDSURVEY" to fitres file

  int debug_malloc = INPUTS.debug_malloc ;
  short int *ptr_IDSAMPLE, idsample ;
  int       *ptr_CUTMASK  ;
  int NROW, irow, isp, cutmask, MEMI, NBIASCOR ;
  FILE *fout;
  char fnam[] = "makeSparseList_biasCor" ;

  // ---------- BEGIN ------------

  NROW         = INFO_BIASCOR.TABLEVAR.NSN_ALL ;
  ptr_CUTMASK  = INFO_BIASCOR.TABLEVAR.CUTMASK ; // set pointer
  ptr_IDSAMPLE = INFO_BIASCOR.TABLEVAR.IDSAMPLE ;   

  sprintf(BANNER," %s: make sparse row-list for each biasCor sample.",fnam);
  fprint_banner(FP_STDOUT,BANNER);    

  // allocate memory for sparse irow list
  print_debug_malloc(+1*debug_malloc,fnam);
  for(idsample=0; idsample < NSAMPLE_BIASCOR; idsample++ ) {
    NBIASCOR = SAMPLE_BIASCOR[idsample].NSN[EVENT_TYPE_BIASCOR] ;
    MEMI     = NBIASCOR * sizeof(int); 
    SAMPLE_BIASCOR[idsample].IROW_CUTS = (int*)malloc(MEMI);
    SAMPLE_BIASCOR[idsample].NBIASCOR_CUTS = 0 ;
  }


  if ( INPUTS.write_biascor> 0 ) { update_fitres_passcuts(0, 0, "BIASCOR", &fout);  }

  for(irow=0; irow < NROW; irow++ ) {
    cutmask  = ptr_CUTMASK[irow];
    idsample = ptr_IDSAMPLE[irow] ;

    // apply selection cuts for making biasCor map
    if ( cutmask ) { continue; }

    if ( INPUTS.write_biascor > 0 ) 
      { update_fitres_passcuts(1, irow, "BIASCOR", &fout);   }

    isp = SAMPLE_BIASCOR[idsample].NBIASCOR_CUTS ;
    if ( isp < 0 || isp > NROW ) {
      sprintf(c1err,"Invalid isp=%d (must be 0 to %d)", isp, NROW);
      sprintf(c2err,"Something is messed up.");
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }
    SAMPLE_BIASCOR[idsample].IROW_CUTS[isp] = irow;
    SAMPLE_BIASCOR[idsample].NBIASCOR_CUTS++ ;
  }

  // - - - - -
  for(idsample=0; idsample < NSAMPLE_BIASCOR; idsample++ ) {
    printf("\t NBIASCOR_CUTS = %7d for IDSAMPLE=%d  %s \n",
           SAMPLE_BIASCOR[idsample].NBIASCOR_CUTS, 
	   idsample,
           SAMPLE_BIASCOR[idsample].NAME );
  }
  fflush(stdout);

  if ( INPUTS.write_biascor > 0 ) { fclose(fout); }


  return;

} // end makeSparseList_biasCor


void update_fitres_passcuts(int flag, int isn, char *which, FILE **fp) {

  // Jul 28 2025
  // utility to write list of BIASCOR or CCPRIOR events passing cuts.
  //
  // flag = 0(init), 1(update using isn), 2=close
  // isn = absolute sn index (0 to N-1); isn
  // which = BIASCOR or CCPRIOR

  bool FOUND_FIELD = (INFO_DATA.NFIELD_TOT > 0 );
  int  IDSAMPLE, IDSURVEY;
  char outfile[MXPATHLEN], *NAME, *FIELD, VARLIST[100];
  char fnam[] = "update_fitres_passcuts" ;  (void)fnam;

  // ----------- BEGIN ----------

  if ( flag == 0 ) {
    sprintf(outfile,"%s_%s.FITRES", INPUTS.PREFIX, which);
    sprintf(VARLIST, "CID  IDSAMPLE  IDSURVEY  ");
    if ( FOUND_FIELD ) { strcat(VARLIST,"FIELD"); }

    *fp = fopen(outfile, "wt");
    check_file_pointer(*fp, outfile, "wt", fnam);

    fprintf(*fp, "# list of %s events passing BBC cuts \n\n", which);
    fprintf(*fp, "VARNAMES:  %s\n", VARLIST );
    fflush(*fp);
  }
  else if ( flag == 1 ) {

    if ( strstr(which,"BIASCOR") != NULL ) {
      NAME     = INFO_BIASCOR.TABLEVAR.name[isn];
      IDSAMPLE = INFO_BIASCOR.TABLEVAR.IDSAMPLE[isn];
      IDSURVEY = INFO_BIASCOR.TABLEVAR.IDSURVEY[isn];
      FIELD    = INFO_BIASCOR.TABLEVAR.field[isn];
    }
    else {
      NAME     = INFO_CCPRIOR.TABLEVAR.name[isn];
      IDSAMPLE = INFO_CCPRIOR.TABLEVAR.IDSAMPLE[isn];
      IDSURVEY = INFO_CCPRIOR.TABLEVAR.IDSURVEY[isn];
      FIELD    = INFO_CCPRIOR.TABLEVAR.field[isn];
    }
    sprintf(VARLIST, "%12s  %2d  %3d  ", NAME, IDSAMPLE, IDSURVEY );
    if ( FOUND_FIELD ) { strcat(VARLIST, FIELD); }

    fprintf(*fp,"SN: %s \n", VARLIST);
    fflush(*fp);
  }
  else if ( flag == 2 ) {
    fclose(*fp);
  }

  return;

}  // end update_fitres_passcuts
// ===============================================================
void  makeMap_binavg_biasCor(int IDSAMPLE) {

  // in each 3D cell, compute wgted avg of z,x1,c to use
  // as interpolation nodes. The bin-center is not the
  // right quantity for interpolation.
  //
  // 
  int NCELL   = CELLINFO_BIASCOR[IDSAMPLE].NCELL;
  int NROW    = SAMPLE_BIASCOR[IDSAMPLE].NBIASCOR_CUTS ;
  int MEMD    = NCELL * sizeof(double);
  int MEMI    = NCELL * sizeof(int);
  int debug_malloc = INPUTS.debug_malloc ;

  int irow, isp, J1D, ipar,  *NperCell ;
  double WGT, z, m, fitPar[NLCPAR];
  double *SUM_WGT_5D, *SUM_z_5D,  *SUM_m_5D, *SUM_FITPAR_5D[NLCPAR];
  float *ptr_z, *ptr_m, *ptr_fitPar[NLCPAR];
  int  LDMP = 0; // (IDSAMPLE==0);
  char fnam[] = "makeMap_binavg_biasCor" ;

  // --------------- BEGIN ---------------

  ptr_z  = INFO_BIASCOR.TABLEVAR.zhd ;
  ptr_m  = INFO_BIASCOR.TABLEVAR.host_logmass ; 

  for(ipar=0; ipar < NLCPAR; ipar++ ) 
    { ptr_fitPar[ipar]  = INFO_BIASCOR.TABLEVAR.fitpar[ipar] ; }  

  print_debug_malloc(+1*debug_malloc, fnam);
  NperCell    = (int*)    malloc(MEMI) ;
  SUM_z_5D    = (double*) malloc(MEMD) ;
  SUM_m_5D    = (double*) malloc(MEMD) ;
  SUM_WGT_5D  = (double*) malloc(MEMD) ;

  for(ipar=0; ipar < NLCPAR; ipar++ )
    { SUM_FITPAR_5D[ipar] = (double*) malloc(MEMD) ; }

  for(J1D = 0; J1D < NCELL; J1D++ ) {
    NperCell[J1D] = 0 ;
    SUM_WGT_5D[J1D] = SUM_z_5D[J1D] = SUM_m_5D[J1D] = 0.0 ;
    for(ipar=0; ipar < NLCPAR; ipar++ )  { SUM_FITPAR_5D[ipar][J1D] = 0.0 ; }  

    // init bin avg to nonsense values
    CELLINFO_BIASCOR[IDSAMPLE].AVG_z[J1D] = 9999. ;
    CELLINFO_BIASCOR[IDSAMPLE].AVG_m[J1D] = 9999. ;
    for(ipar=0; ipar < NLCPAR; ipar++ ) 
      { CELLINFO_BIASCOR[IDSAMPLE].AVG_LCFIT[ipar][J1D] = 9999. ;  }  
  }

  if ( LDMP ) {
    printf(" xxx ---------------------------------------------- \n");
    printf(" xxx %s: IDSAMPLE=%d  NBIASCOR_CUTS = %d   NCELL=%d\n", 
	   fnam, IDSAMPLE, NROW, NCELL);
    fflush(stdout);
  }

  // loop over biasCor sample ...
  int NWGT_nonzero = 0 ;

  for(isp=0; isp < NROW; isp++ ) {

    irow = SAMPLE_BIASCOR[IDSAMPLE].IROW_CUTS[isp] ;

    WGT = WGT_biasCor(1,irow,fnam) ;  // WGT = WGT_population * 1/muerr^2
    if ( WGT > 0.0 ) { NWGT_nonzero++ ; }

    J1D = J1D_biasCor(irow,fnam);     // 1D index
    NperCell[J1D]++ ; // not used ??
    SUM_WGT_5D[J1D] += WGT ;

    z   = (double)ptr_z[irow] ;
    m   = (double)ptr_m[irow] ;
    SUM_z_5D[J1D]   += (WGT * z) ;
    SUM_m_5D[J1D]   += (WGT * m) ;

    for(ipar=0; ipar < NLCPAR ; ipar++ ) {
      fitPar[ipar]  = (double)ptr_fitPar[ipar][irow] ;
      SUM_FITPAR_5D[ipar][J1D] += ( WGT * fitPar[ipar] ) ;
    }

  } // end loop over biasCor rows


  if ( NWGT_nonzero == 0 ) {
    sprintf(c1err,"All BiasCor WGT = 0 for IDSAMPLE=%d  %s", 
	    IDSAMPLE, SAMPLE_BIASCOR[IDSAMPLE].NAME );
    sprintf(c2err,"Check SIM_WGT_POP in FITRES and WGT_biasCor(..) in SALT2mu.c");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);         
  }

  // ------------------
  // loop over cells and compute avg
  for(J1D = 0; J1D < NCELL; J1D++ ) {
    WGT = SUM_WGT_5D[J1D] ;
    if ( WGT < 1.0E-9 ) { continue ; }
    CELLINFO_BIASCOR[IDSAMPLE].AVG_z[J1D]  =  SUM_z_5D[J1D] / WGT ;
    CELLINFO_BIASCOR[IDSAMPLE].AVG_m[J1D]  =  SUM_m_5D[J1D] / WGT ;
    for(ipar=0; ipar < NLCPAR; ipar++ ) { 
      CELLINFO_BIASCOR[IDSAMPLE].AVG_LCFIT[ipar][J1D] = SUM_FITPAR_5D[ipar][J1D]/WGT;
    }

    if ( LDMP ) {
      printf(" xxx %s: J1D=%5d  AVG_z = %f \n",
	     fnam, J1D, CELLINFO_BIASCOR[IDSAMPLE].AVG_z[J1D] ); fflush(stdout);
    }

  }


  // ---------------------------------------
  // free temp memory
  print_debug_malloc(-1*debug_malloc, fnam);
  free(NperCell); free(SUM_WGT_5D); free(SUM_z_5D) ; free(SUM_m_5D) ;
  for(ipar=0; ipar < NLCPAR; ipar++ )  { free(SUM_FITPAR_5D[ipar]); }

  return ;

} // end makeMap_binavg_biasCor

// =====================================================
void calc_zM0_biasCor(void) {

  // Created July 2016
  // compute wgted-average z in each user-redshift bin,
  // from total biasCor sample.
  // These averages are used to get model M0.

  int NBINz   = INPUTS.BININFO_z.nbin ;

  int NROW, iz, i, CUTMASK, *ptr_CUTMASK ;
  double SUM_WGT[MXz], SUM_z[MXz];
  double WGT, z, zM0, *ptr_zM0 ;
  float *ptr_z;
  char fnam[] = "calc_zM0_biasCor" ;

  // --------- BEGIN -------------

  NROW        = INFO_BIASCOR.TABLEVAR.NSN_ALL ;
  ptr_CUTMASK = INFO_BIASCOR.TABLEVAR.CUTMASK;
  ptr_z       = INFO_BIASCOR.TABLEVAR.zhd ;
  ptr_zM0     = INFO_BIASCOR.zM0 ; 

  for(iz=0; iz < NBINz; iz++ )  { SUM_WGT[iz] = SUM_z[iz] = 0.0 ; }

  // loop over biasCor sample
  for(i=0; i < NROW; i++ ) {

    // apply selection cuts for making biasCor map
    CUTMASK = ptr_CUTMASK[i] ;
    if ( CUTMASK ) { continue; }

    WGT = WGT_biasCor(1,i,fnam) ;  // WGT = WGT_population * 1/muerr^2
    z   = (double)(ptr_z[i]) ;
    iz  = IBINFUN(z,  &INPUTS.BININFO_z, 0, "" );

    SUM_z[iz]    += (WGT * z) ;
    SUM_WGT[iz]  += WGT ;
  }
  
  // store avg redshift for writing to M0 outFile
  for(iz=0; iz < NBINz; iz++ ) {
    WGT = SUM_WGT[iz] ;
    if ( WGT > 0.0 ) 
      { zM0 = SUM_z[iz] / WGT ; }
    else
      { zM0 = INPUTS.BININFO_z.avg[iz] ; }

    ptr_zM0[iz] = zM0;
  }

  return ;

} // end calc_zM0_biasCor 

// =====================================================
void calc_zM0_data(void) {

  // Created June 2017
  // compute binned redshift from inverting <mumodel> in each bin,
  // where <mumodel> is wgted average MU.
  // Output is used to write M0-vs-<z> to output for data.
  //
  // Jun 27 2017: REFACTOR z bins
  // Dec 21 2017:
  //  + minor refactor to make more clear that <MUMODEL> (not <MU>)
  //    is inverted to get <z>. No change in function outputs.
  //

  int NBINz               = INPUTS.BININFO_z.nbin ;
  TABLEVAR_DEF  *TABLEVAR = &INFO_DATA.TABLEVAR; 

  int iz, i, CUTMASK, NSN_DATA ;
  double SUM_WGT[MXz], SUM_z[MXz];
  double SUM_mu[MXz], SUM_mumodel[MXz];
  double WGT, mu, mumodel, muerr, muerrsq, z, zerr ;
  double *ptr_zM0;
  char *name ;
  char fnam[] = "calc_zM0_data" ;
  int  LDMP   = 0 ;
  // --------- BEGIN -------------
  
  NSN_DATA = TABLEVAR->NSN_ALL ; 
  ptr_zM0  = INFO_BIASCOR.zM0 ;

  for(iz=0; iz < NBINz; iz++ ) { 
    SUM_WGT[iz] = SUM_z[iz] = SUM_mu[iz] = SUM_mumodel[iz] = 0.0 ; 
    FITRESULT.zM0[iz] = ptr_zM0[iz] ;
  }


  // - - - - - 
  for (i=0; i < NSN_DATA; i++ ) {

    CUTMASK  = TABLEVAR->CUTMASK[i] ;
    name     = TABLEVAR->name[i] ;    
    z        = TABLEVAR->zhd[i] ;    
    zerr     = TABLEVAR->zhderr[i] ;  (void)zerr;
    mu       = INFO_DATA.mu[i] - FITRESULT.SNMAG0; 
    mumodel  = INFO_DATA.mumodel[i] ;
    muerr    = INFO_DATA.muerr[i] ;
    muerrsq  = muerr * muerr ;

    if ( CUTMASK ) { continue ; }

    if ( muerr < 1.0E-8 ) {
      print_preAbort_banner(fnam);
      printf("\t CID = %s  (iev=%d)\n", name, i);
      printf("\t IDSAMPLE = %d   IDSURVEY = %d\n",
	     INFO_DATA.TABLEVAR.IDSAMPLE[i], INFO_DATA.TABLEVAR.IDSURVEY[i]);
      printf("\t z = %f +_ %f \n", 
	     TABLEVAR->zhd[i], TABLEVAR->zhderr[i] );
      printf("\t d = %f +_ %f  (x0 or mu)\n", 
	     TABLEVAR->fitpar[INDEX_d][i], TABLEVAR->fitpar_err[INDEX_d][i] );
      printf("\t s = %f +_ %f  (x1 or stretch)\n", 
	     TABLEVAR->fitpar[INDEX_s][i], TABLEVAR->fitpar_err[INDEX_s][i] );
      printf("\t c = %f +_ %f  (color or AV)\n", 
	     TABLEVAR->fitpar[INDEX_c][i], TABLEVAR->fitpar_err[INDEX_c][i] );
      printf("\t mubias = %f \n", INFO_DATA.muBias[i] );

      fflush(stdout);
      sprintf(c1err,"Invalid muerr = %f  (mu=%f)", muerr, mu);
      sprintf(c2err,"Something went horribly wrong. ");
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }

    iz         = IBINFUN(z,  &INPUTS.BININFO_z, 0, "" );
    WGT        = 1.0 / muerrsq ;
    SUM_z[iz]        += (WGT * z) ;
    SUM_mu[iz]       += (WGT * mu);
    SUM_mumodel[iz]  += (WGT * mumodel);
    SUM_WGT[iz]      += WGT ;
  }


  // store avg redshift for writing to M0 outFile

  double muAvg, zM0, zAvg ;

  for(iz=0; iz < NBINz; iz++ ) {
    WGT = SUM_WGT[iz] ;

    if ( WGT < 1.0E-9 ) { continue ; }

    muAvg = SUM_mumodel[iz]/WGT ;
    zM0   = zmu_solve(muAvg,INPUTS.COSPAR); 
    FITRESULT.zM0[iz]      = zM0 ;
    FITRESULT.MUREF_M0[iz] = muAvg;

    if ( LDMP ) {
      zAvg = SUM_z[iz] / WGT ;  // wgted avg redshift (for comparison)
      printf(" xxx iz=%2d (%.3f-%.3f) : "
	     "<z>(data,biasCor)=%.3f,%.3f  zM0 = %.3f  <mu>=%.3f\n", 
	     iz, INPUTS.BININFO_z.lo[iz],INPUTS.BININFO_z.hi[iz],
	     zAvg, ptr_zM0[iz], zM0, muAvg);
      fflush(stdout) ;
    }

  } // end iz loop

  return ;

} // end calc_zM0_data


// =======================================
void test_zmu_solve(void) {
  double zTmp, muTmp = 34.;
  double cosTmp[4] = { 0.7, 0.0, -1.0, 0.0 } ;
  zTmp = zmu_solve(muTmp, cosTmp) ;
  printf(" xxx zmu_solve returns z = %f \n", zTmp);
  debugexit("test_zmu_solve");
}

// =======================================
double zmu_solve(double mu, double *cosPar) {

  // Created Jun 26 2017
  // For input distance modulus (mu) and cosmology parameters (cospar),
  // return redshift.
  // cosPar = OL,ok,w0,wa
  //
  // Dec 1 2023 comment: 
  //   zhel->zhd approx in cosmodl_forFit is forced because this is a z-binned
  //   distance that has undefined zhel. 
  //        

  int    NITER=0;
  double z, dmu, DMU, dl, mutmp ;
  double DMU_CONVERGE = 1.0E-4 ;
  char fnam[] = "zmu_solve" ;
  // -------------- BEGIN ---------------

  DMU = 9999.0 ;
  z   = 0.5 ;
  while ( DMU > DMU_CONVERGE ) {    
    dl     = cosmodl_forFit(z,z,cosPar); // zhel undefined so must do zhel=zhd
    mutmp  = 5.0*log10(dl) + 25.0 ;
    dmu    = mutmp - mu ;
    DMU    = fabs(dmu);
    z     *= (1-dmu/10.0) ;

    NITER++ ;
    if ( NITER > 500 ) {
      sprintf(c1err,"Could not solve for z after NITER=%d", NITER);
      sprintf(c2err,"mu=%f  dmu=%f  ztmp=%f", mu, dmu, z);
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }
  } // end dz

  return(z) ;

} // end zmu_solve

// ======================================================
int  storeBias_data(int n, int DUMPFLAG) {

  // Created Mar 22 2016
  // for data event 'n', store bias for ipar = mB,x1,c.
  // Returns 1 if bias can be determined;
  // returns 0 otherwise (to be rejected)
  //
  // Each bias is a 6D function,
  //    mb-bias = function of (a=alpha,b=beta,g=gammadm z,x1,c)
  //    x1-bias = function of    "
  //    c-bias  = function of    "
  //
  // The data values z,x1,c are known a-prior and thus we
  // do the 3D interp here (before fitting) to get the bias 
  // as a function of the subset: z,x1,c.  Alpha,Beta,GammaDM
  // however, are SALT2mu fit parameters that are floated
  // in the fit,  and thus we store the bias in bins of 
  // alpha+beta+gammadm so that the fit-function (fcn) can 
  // interpolate for each fit-trial in the minimization.
  //
  // July 1 2016: also store muCOVscale[ia][ib]
  // Apr 18 2017: fix aweful index bug ia -> ib for beta
  // Sep 14 2021: check istat for get_muCOVcor
  //
  // May 28 2026: if there is no biasCor, skip get_muCOVcorr and hard-wire muCOVcorr=1;
  //              updated for special option to NOT reject events with invalid biascor.

  //  bool DO_COVSCALE = (INPUTS.opt_biasCor & MASK_BIASCOR_MUCOVSCALE) > 0;
  bool DO_COVADD   = (INPUTS.opt_biasCor & MASK_BIASCOR_MUCOVADD  ) > 0;

  BIASCORLIST_DEF BIASCORLIST ;
  BININFO_DEF *BININFO_SIM_ALPHA, *BININFO_SIM_BETA, *BININFO_SIM_GAMMADM;
  int    NBINa, NBINb, NBINg, ia, ib, ig, ipar, idsample, i1d_cen ;
  int    istat_mubias, istat_muCOVcorr;
  int    ISTAT = 1;
  double z, m, muCOVscale, muCOVadd ;
  char   *name ;
  char   fnam[] = "storeBias_data" ;

  // ------------- BEGIN -------------

  BININFO_SIM_ALPHA   = &INFO_BIASCOR.BININFO_SIM_ALPHA ;
  BININFO_SIM_BETA    = &INFO_BIASCOR.BININFO_SIM_BETA ;
  BININFO_SIM_GAMMADM = &INFO_BIASCOR.BININFO_SIM_GAMMADM ;
  NBINa    = (*BININFO_SIM_ALPHA).nbin ;
  NBINb    = (*BININFO_SIM_BETA).nbin ;
  NBINg    = (*BININFO_SIM_GAMMADM).nbin ;

  name        = INFO_DATA.TABLEVAR.name[n];
  idsample    = (int)INFO_DATA.TABLEVAR.IDSAMPLE[n];
  z           = (double)INFO_DATA.TABLEVAR.zhd[n];
  m           = (double)INFO_DATA.TABLEVAR.host_logmass[n];

  if ( DUMPFLAG ) {
    printf("\n");
    printf(" xxx ======================================== \n");
    printf(" xxx =========== %s DUMP for CID=%s ================ \n", 
	   fnam, name );
    printf(" xxx ======================================== \n");
    fflush(stdout);
  }

  if ( SAMPLE_BIASCOR[idsample].DOFLAG_SELECT == 0 ) { return(0); }

  BIASCORLIST.idsample      = idsample;
  BIASCORLIST.z             = z ;
  BIASCORLIST.host_logmass  = m ;

  for(ipar=0; ipar<NLCPAR; ipar++ ) 
    { BIASCORLIST.FITPAR[ipar] = INFO_DATA.TABLEVAR.fitpar[ipar][n]; }
  
  for(ia = 0; ia < NBINa; ia++ ) {
    for(ib = 0; ib < NBINb; ib++ ) {
      for(ig = 0; ig < NBINg; ig++ ) {

	BIASCORLIST.alpha    = (*BININFO_SIM_ALPHA).avg[ia];
	BIASCORLIST.beta     = (*BININFO_SIM_BETA).avg[ib];
	BIASCORLIST.gammadm  = (*BININFO_SIM_GAMMADM).avg[ig];

	istat_mubias = 
	  get_fitParBias(name, &BIASCORLIST, DUMPFLAG, fnam,            // in
			 &INFO_DATA.FITPARBIAS_ALPHABETA[n][ia][ib][ig]);//out
	if ( istat_mubias <= 0 ) { ISTAT = 0 ; }
	if ( DUMPFLAG ) {
	  printf(" xxx %s: a=%.2f b=%.2f gDM=%5.2f (ia,ib,ig=%d,%d,%d) "
		 "istat_mubias=%d \n",
		 fnam, BIASCORLIST.alpha,BIASCORLIST.beta,BIASCORLIST.gammadm,
		 ia,ib,ig, istat_mubias);
	  fflush(stdout);
	}
	
	// - - - - 
	if ( istat_mubias > 0 ) {
	  istat_muCOVcorr =
	    get_muCOVcorr(name, &BIASCORLIST, DUMPFLAG,         // in
			  &muCOVscale, &muCOVadd, &i1d_cen );   // out
	}
	else {
	  istat_muCOVcorr = -9;
	  muCOVscale = 1.0; muCOVadd = 0.0 ;  i1d_cen = -9 ;
	}
	if ( istat_muCOVcorr <= 0 ) { ISTAT = 0 ; }          

	INFO_DATA.MUCOVSCALE_ALPHABETA[n][ia][ib][ig] = muCOVscale ;
	INFO_DATA.I1D_MUCOVSCALE[n][ia][ib][ig]       = i1d_cen ;

	if ( DO_COVADD ) {
	  INFO_DATA.MUCOVADD_ALPHABETA[n][ia][ib][ig] = muCOVadd ;
	}

	if ( DUMPFLAG ) {
	  printf(" xxx %s: a=%.2f b=%.2f gDM=%.2f (ia,ib,ig=%d,%d,%d) "
		 "istat_muCOVcorr=%d \n",
		 fnam, BIASCORLIST.alpha,BIASCORLIST.beta,BIASCORLIST.gammadm,
		 ia, ib, ig, istat_muCOVcorr);
	  fflush(stdout);
      }
	
	//xxx mark delete May 28 2026  if ( istat_mubias == 0 ) { ISTAT = 0 ; }

      } // end ig
    } // end ib
  }  // end ia



  if ( DUMPFLAG ) { dump_muCOVcorr_event(n); }


  return(ISTAT);

} // end storeBias_data



// ======================================================
int  storeBias_CCprior(int n) {

  // Created Jun 7 2019
  // for CCprior event 'n', store bias for ipar = mB,x1,c.
  // Returns 1 if bias can be determined;
  // returns 0 otherwise (to be rejected)
  //
  // This routine is analagous to storeBias_data for real data.
  //
  // Jan 17 2020: fix index bug setting BIASCORLIST.gammadm.
  // Nov 29 2021: return if idsample < 0

  int  NBINa   = INFO_BIASCOR.BININFO_SIM_ALPHA.nbin ;
  int  NBINb   = INFO_BIASCOR.BININFO_SIM_BETA.nbin ;
  int  NBINg   = INFO_BIASCOR.BININFO_SIM_GAMMADM.nbin ;
  char *name   = INFO_CCPRIOR.TABLEVAR.name[n];

  bool  DOCOR_MU          = ( INPUTS.opt_biasCor & MASK_BIASCOR_MU ) ;
  BIASCORLIST_DEF BIASCORLIST ;

  int    DUMPFLAG = 0; // (strcmp(name,"115872590") == 0 ); 
  int    ia, ib, ig, istat_bias, idsample ;
  char   fnam[] = "storeBias_CCprior" ;

  // ------------- BEGIN -------------

  // load local BIASCORLIST struct
  BIASCORLIST.z = 
    INFO_CCPRIOR.TABLEVAR.zhd[n];

  BIASCORLIST.host_logmass = 
    INFO_CCPRIOR.TABLEVAR.host_logmass[n];

  BIASCORLIST.FITPAR[INDEX_d] = 
    INFO_CCPRIOR.TABLEVAR.fitpar[INDEX_d][n];

  BIASCORLIST.FITPAR[INDEX_s] =
    INFO_CCPRIOR.TABLEVAR.fitpar[INDEX_s][n];

  BIASCORLIST.FITPAR[INDEX_c] =
    INFO_CCPRIOR.TABLEVAR.fitpar[INDEX_c][n];

  if ( DOCOR_MU &&  !INPUTS.restore_des5yr ) { 
    BIASCORLIST.FITPAR[INDEX_mu] =
      INFO_CCPRIOR.TABLEVAR.fitpar[INDEX_mu][n];
  }

  BIASCORLIST.idsample =
    INFO_CCPRIOR.TABLEVAR.IDSAMPLE[n];

  idsample = BIASCORLIST.idsample ;
  if ( SAMPLE_BIASCOR[idsample].DOFLAG_SELECT == 0 ) { return(0); }

  if ( idsample < 0 ) {
    sprintf(c1err,"Undefined IDSAMPLE for CID=%s", name);
    sprintf(c2err," ");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }

 
  if ( DUMPFLAG ) {
    printf(" xxx --------------------------------- \n");
    printf(" xxx %s: CID=%s   mB,x1,c = %.3f, %.3f, %.3f \n", fnam, name, 
	   BIASCORLIST.FITPAR[INDEX_d],
	   BIASCORLIST.FITPAR[INDEX_s], 
	   BIASCORLIST.FITPAR[INDEX_c] );
    printf(" xxx %s: zhd=%.3f  idsample=%d \n",
	   fnam, BIASCORLIST.z, BIASCORLIST.idsample );
    fflush(stdout);
  }

  for(ia = 0; ia < NBINa; ia++ ) {
    for(ib = 0; ib < NBINb; ib++ ) {
      for(ig = 0; ig < NBINg; ig++ ) {
      
      BIASCORLIST.alpha    = INFO_BIASCOR.BININFO_SIM_ALPHA.avg[ia];
      BIASCORLIST.beta     = INFO_BIASCOR.BININFO_SIM_BETA.avg[ib];
      BIASCORLIST.gammadm  = INFO_BIASCOR.BININFO_SIM_GAMMADM.avg[ig];

      istat_bias =
	get_fitParBias(name, &BIASCORLIST, DUMPFLAG, fnam, 
		       &INFO_CCPRIOR.FITPARBIAS_ALPHABETA[n][ia][ib][ig] );
      
      if ( istat_bias < 0 ) { return 0 ; }

      } // end ig
    } // end ib
  }  // end ia
  
  return(1);

} // end storeBias_CCPrior


// ======================================================
int get_fitParBias(char *cid, 
		   BIASCORLIST_DEF *BIASCORLIST, int DUMPFLAG, char *callFun,
		   FITPARBIAS_DEF  *FITPARBIAS) {

  // Created May 2016
  // For input BIASCORLIST = { mB,x1,c, z, alpha, beta, gammadm },
  // return FITPARBIAS[VAL,ERR,RMS] for  mB, x1, c.
  // CID is the SN name used only for error message.
  //
  // Function returns 1 if bias is found; 
  // returns negative error code if no bias found.
  //
  // Apr 18 2017: enhance dump output.
  //
  // Nov 18 2019: check option to interpolate biasCor vs. logMass.
  //
  // Sep 29 2020:
  //   + pass callFun for error message
  //   + requier central cell is used; see USE_CENTER_CELL
  //
  // Dec 21 2020: return negative number on error to flag error type
  //              Still return 1 for success.
  // 
  // Jun 2022: improve dump output
  //
  // -----------------------------------------
  
  // strip BIASCORLIST inputs into local variables
  double z   = BIASCORLIST->z ;
  double m   = BIASCORLIST->host_logmass ;
  double mB  = BIASCORLIST->FITPAR[INDEX_d];
  double s   = BIASCORLIST->FITPAR[INDEX_s];
  double c   = BIASCORLIST->FITPAR[INDEX_c];
  double a   = BIASCORLIST->alpha ;
  double b   = BIASCORLIST->beta ;
  double gDM = BIASCORLIST->gammadm ;
  int IDSAMPLE = BIASCORLIST->idsample ;
  int ID = IDSAMPLE;

  bool DO_BIASCOR_MU         = (INPUTS.opt_biasCor & MASK_BIASCOR_MU );
  bool REQUIRE_VALID_BIASCOR = (INPUTS.opt_biasCor & MASK_BIASCOR_noCUT)==0;

  int  ILCPAR_MIN = INFO_BIASCOR.ILCPAR_MIN ;
  int  ILCPAR_MAX = INFO_BIASCOR.ILCPAR_MAX ;

  // get bin info into local variables
  int  NBINz   = CELLINFO_BIASCOR[ID].BININFO_z.nbin ;
  int  NBINm   = CELLINFO_BIASCOR[ID].BININFO_m.nbin ;
  int  NBINs   = CELLINFO_BIASCOR[ID].BININFO_LCFIT[INDEX_s].nbin ;
  int  NBINc   = CELLINFO_BIASCOR[ID].BININFO_LCFIT[INDEX_c].nbin ;

  double BINSIZE_z  = CELLINFO_BIASCOR[ID].BININFO_z.binSize ;
  double BINSIZE_m  = CELLINFO_BIASCOR[ID].BININFO_m.binSize ;
  double BINSIZE_s  = CELLINFO_BIASCOR[ID].BININFO_LCFIT[INDEX_s].binSize ;
  double BINSIZE_c  = CELLINFO_BIASCOR[ID].BININFO_LCFIT[INDEX_c].binSize ;
    
  int BADBIAS = 0 ;

  int J1D, IZ, IM, IS, IC, OK, USEZ[MXz];
  int IZMIN, IZMAX, IMMIN, IMMAX, ICMIN, ICMAX, ISMIN, ISMAX ;
  int j1d, ia, ib, ig, iz, im, is, ic, ipar ;
  int NperCell, NSUM_Cell, NCELL_INTERP_TOT, NCELL_INTERP_USE ;
  int BAD_BINSIZE=0 ;
  bool USE_CENTER_CELL;

  double WGT, SUM_WGT, BINSIZE;
  double AVG_z, AVG_m, AVG_s, AVG_c, avg_z, avg_m, avg_s, avg_c ;
  double SUM_VAL[NLCPAR+1], SUM_ERR[NLCPAR+1];
  double SUM_SQERRINV[NLCPAR], SUM_SQRMS[NLCPAR+1] ;
  double VAL, ERR, RMS, dif, Dc, Dz, Dm, Ds, VAL_DEFAULT ;

  double DEBUG_LIST_DIF[4][50];
  int    DEBUG_LIST_INDX[4][50], DEBUG_LIST_NPERCELL[50];
  double DEBUG_LIST_WGT[50];
  BININFO_DEF *BININFO_SIM_ALPHA, *BININFO_SIM_BETA, *BININFO_SIM_GAMMADM ; 
  char fnam[] = "get_fitParBias" ;

  // ------------- BEGIN ----------------

  int LDMP = DUMPFLAG ;  
 
  BININFO_SIM_ALPHA   = &INFO_BIASCOR.BININFO_SIM_ALPHA ;
  BININFO_SIM_BETA    = &INFO_BIASCOR.BININFO_SIM_BETA ;
  BININFO_SIM_GAMMADM = &INFO_BIASCOR.BININFO_SIM_GAMMADM ;

 START:

  // init output structure
  zero_FITPARBIAS(FITPARBIAS);

  // check "noBiasCor" option for this sample 
  if  ( SAMPLE_BIASCOR[IDSAMPLE].DOFLAG_BIASCOR == 0 ) { return(1); }

  // init output
  if (REQUIRE_VALID_BIASCOR) {VAL_DEFAULT=666.0;}  else{VAL_DEFAULT=0.0;}
  for(ipar = ILCPAR_MIN; ipar <= ILCPAR_MAX; ipar++ ) 
    {  FITPARBIAS->VAL[ipar]  = VAL_DEFAULT ;  }

  // strip off local indices
  ia  = IBINFUN(a,   BININFO_SIM_ALPHA,    0, fnam );
  ib  = IBINFUN(b,   BININFO_SIM_BETA,     0, fnam );
  ig  = IBINFUN(gDM, BININFO_SIM_GAMMADM,  0, fnam );
  IZ  = IBINFUN(z,  &CELLINFO_BIASCOR[ID].BININFO_z,         0, fnam );
  IM  = IBINFUN(m,  &CELLINFO_BIASCOR[ID].BININFO_m,         0, fnam );
  IS  = IBINFUN(s,  &CELLINFO_BIASCOR[ID].BININFO_LCFIT[INDEX_s], 0, fnam);
  IC  = IBINFUN(c,  &CELLINFO_BIASCOR[ID].BININFO_LCFIT[INDEX_c], 0, fnam);

  if ( IZ  < 0 ) { return -1 ; }
  if ( IM  < 0 ) { return -2 ; }
  if ( IS  < 0 ) { return -3 ; }
  if ( IC  < 0 ) { return -4 ; }

  J1D = CELLINFO_BIASCOR[IDSAMPLE].MAPCELL[ia][ib][ig][IZ][IM][IS][IC] ;

  // reset counters and weight for this a,b cell
  SUM_WGT = 0.0 ;
  NCELL_INTERP_TOT = NCELL_INTERP_USE  = NSUM_Cell = 0 ;
  
  for(ipar = ILCPAR_MIN; ipar <= ILCPAR_MAX; ipar++ ) {	    
    SUM_VAL[ipar]      = SUM_ERR[ipar]   = 0.0 ;
    SUM_SQERRINV[ipar] = SUM_SQRMS[ipar] = 0.0  ;
  }

  for(iz=0; iz < MXz; iz++ ) { USEZ[iz] = 0; }
  
  // ------------------------------------------
  // determine bins to interpolate such that current value
  // is between biasCor nodes (i.e., no extrapolation allowed)
  
  IZMIN=IZMAX=IZ;  ICMIN=ICMAX=IC ;    ISMIN=ISMAX=IS ;
  IMMIN=IMMAX=IM;

  AVG_z = CELLINFO_BIASCOR[IDSAMPLE].AVG_z[J1D] ;
  if ( z >= AVG_z ) { IZMAX++ ; } else { IZMIN--; }
  if (IZMIN<0){IZMIN=0;}  if(IZMAX>=NBINz){IZMAX = NBINz-1;}

  AVG_m = CELLINFO_BIASCOR[IDSAMPLE].AVG_m[J1D] ;
  if ( m >= AVG_m ) { IMMAX++ ; } else { IMMIN--; }
  if (IMMIN<0){IMMIN=0;}  if(IMMAX>=NBINm){IMMAX = NBINm-1;}
  if ( !INPUTS.interp_biascor_logmass ) { IMMIN = IMMAX = IM; }
  
  AVG_s = CELLINFO_BIASCOR[IDSAMPLE].AVG_LCFIT[INDEX_s][J1D] ;
  if ( s >= AVG_s ) { ISMAX++; } else { ISMIN--; }
  if (ISMIN<0){ISMIN=0;}  if(ISMAX>=NBINs){ISMAX = NBINs-1;}

  AVG_c = CELLINFO_BIASCOR[IDSAMPLE].AVG_LCFIT[INDEX_c][J1D] ;
  if ( c >= AVG_c ) { ICMAX++ ;} else { ICMIN--; }
  if (ICMIN<0){ICMIN=0;}  if(ICMAX>=NBINc){ICMAX = NBINc-1;}


  if ( LDMP ) {  
    printf("\n") ;
    printf(" xxx ---------------------------------------------------- \n") ;
    if ( BADBIAS ) { printf("\t !!!!! BAD BIAS DETECTED !!!!! \n"); }
    printf(" xxx %s DUMP for CID=%s  BIASCOR(alpha,beta) = %.2f, %.2f\n", 
	   fnam, cid, a, b );
    printf(" xxx  input: z=%.4f m=%.2f  mb,s,c = %.2f, %.3f, %.3f \n",
	   z, m, mB, s, c ); 

    printf(" xxx \t IZ,IM,IS,IC=%d,%d,%d,%d   "
	   "NBIN(z,m,s,c)=%d,%d,%d,%d \n",
	   IZ, IM, IS, IC,     NBINz, NBINm, NBINs, NBINc );

    printf(" xxx \t min/max = %d/%d(IZ) %d/%d(IM) %d/%d(IS) %d/%d(IC) \n",
	   IZMIN,IZMAX, IMMIN,IMMAX, ISMIN,ISMAX, ICMIN,ICMAX);

    printf(" xxx  IDSAMPLE=%d -> %s(%s) \n", IDSAMPLE,
	   SAMPLE_BIASCOR[ID].NAME_SURVEYGROUP, 
	   SAMPLE_BIASCOR[ID].NAME_FIELDGROUP );
    fflush(stdout);
  }



  // determine max possible binsize in each dimension,
  // to use below for interpolation. 
  
  for(iz = IZMIN; iz <= IZMAX; iz++ ) {    
    for(im = IMMIN; im <= IMMAX; im++ ) {    
      for(is = ISMIN; is <= ISMAX; is++ ) {
	for(ic = ICMIN; ic <= ICMAX; ic++ ) {
	
	  if( iz == IZ && im==IM && is==IS && ic==IC ) { continue ; }
	
	  j1d = CELLINFO_BIASCOR[ID].MAPCELL[ia][ib][ig][iz][im][is][ic];
	  NperCell = CELLINFO_BIASCOR[ID].NperCell[j1d] ;
	  if ( NperCell < INPUTS.min_per_cell_biasCor  ) { continue; }

	  avg_z  = CELLINFO_BIASCOR[IDSAMPLE].AVG_z[j1d] ;
	  avg_m  = CELLINFO_BIASCOR[IDSAMPLE].AVG_m[j1d] ;
	  avg_s  = CELLINFO_BIASCOR[IDSAMPLE].AVG_LCFIT[INDEX_s][j1d] ;
	  avg_c  = CELLINFO_BIASCOR[IDSAMPLE].AVG_LCFIT[INDEX_c][j1d] ;

	  if ( avg_z  > 9000.0 ) { continue; }
	  if ( avg_m  > 9000.0 ) { continue; }
	  if ( avg_s  > 9000.0 ) { continue; }
	  if ( avg_c  > 9000.0 ) { continue; }
	  
	  BINSIZE = fabs(AVG_z - avg_z);
	  if( BINSIZE > BINSIZE_z && iz!=IZ) { BINSIZE_z = BINSIZE; }

	  BINSIZE = fabs(AVG_m - avg_m);
	  if( BINSIZE > BINSIZE_m && im!=IM) { BINSIZE_m = BINSIZE; }
	  
	  BINSIZE = fabs(AVG_s - avg_s);
	  if( BINSIZE > BINSIZE_s && is!=IS) { BINSIZE_s = BINSIZE; }
	  
	  BINSIZE = fabs(AVG_c - avg_c);
	  if( BINSIZE > BINSIZE_c && ic!=IC) { BINSIZE_c = BINSIZE; }	
	}      
      }
    }
  }


  if ( LDMP ) {
    printf(" xxx  AVGCELL(z,m,s,c) = %7.3f, %7.3f, %7.3f, %7.3f \n",
	   AVG_z, AVG_m, AVG_s, AVG_c);
    printf(" xxx  BINSIZE(z,m,s,c) = %7.3f, %7.3f, %7.3f, %7.3f \n",
	   BINSIZE_z, BINSIZE_m, BINSIZE_s, BINSIZE_c ); fflush(stdout);

    printf(" xxx \n");
    printf(" xxx iz,im,is,ic    <z>   <m>   <s>   <c>       "
	   "d%s    ds     dc  Ncell WGT\n", BIASCOR_NAME_LCFIT[INDEX_d]);  
    fflush(stdout);
  }

  // return if any binSize is not defined
  if ( BINSIZE_z  == 0.0 || BINSIZE_z  > 9000. ) { BAD_BINSIZE = -5; }
  if ( BINSIZE_m  == 0.0 || BINSIZE_m  > 9000. ) { BAD_BINSIZE = -6; }
  if ( BINSIZE_s  == 0.0 || BINSIZE_s  > 9000. ) { BAD_BINSIZE = -7; }
  if ( BINSIZE_c  == 0.0 || BINSIZE_c  > 9000. ) { BAD_BINSIZE = -8; }

  if ( BAD_BINSIZE < 0 ) {
    if ( LDMP ) { printf(" xxx\t BAD BINSIZE --> FAIL\n"); fflush(stdout);  }
    return BAD_BINSIZE ;
  }

  
  // ----------------------------------------------
  // -------- start 4D loop over cells -------------
  
  USE_CENTER_CELL = false;

  for(iz = IZMIN; iz <= IZMAX; iz++ ) {    
    for(im = IMMIN; im <= IMMAX; im++ ) {    
      for(is = ISMIN; is <= ISMAX; is++ ) {
	for(ic = ICMIN; ic <= ICMAX; ic++ ) {
	  
	  NCELL_INTERP_TOT++ ;
	
	  j1d = CELLINFO_BIASCOR[ID].MAPCELL[ia][ib][ig][iz][im][is][ic] ;
	  
	  if ( j1d >= CELLINFO_BIASCOR[ID].NCELL || j1d < 0 ) {
	    sprintf(c1err,"Invalid j1d=%d ", j1d);
	    sprintf(c2err,"ia=%d ib=%d ig=%d iz=%d im=%d is=%d ic=%d (cid=%s)",
		    ia, ib, ig, iz, im, is, ic, cid);
	    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
	  }
	
	  // require something in a cell to use the bias estimate
	  NperCell = CELLINFO_BIASCOR[ID].NperCell[j1d] ;
	  if ( NperCell < INPUTS.min_per_cell_biasCor  ) { continue; }
	  
	  if ( iz==IZ && im==IM && is==IS && ic==IC ) 
	    { USE_CENTER_CELL = true ; }

	  // get distance between current data value and wgted-avg in bin
	  dif = z - CELLINFO_BIASCOR[ID].AVG_z[j1d] ;
	  Dz  = fabs(dif/BINSIZE_z) ;

	  if ( INPUTS.interp_biascor_logmass ) {
	    dif = m - CELLINFO_BIASCOR[ID].AVG_m[j1d] ;
	    Dm  = fabs(dif/BINSIZE_m) ;
	  }
	  else
	    { Dm = 0.0 ; }
	  
	  dif = s - CELLINFO_BIASCOR[ID].AVG_LCFIT[INDEX_s][j1d] ;
	  Ds = fabs(dif/BINSIZE_s);
	  
	  dif = c - CELLINFO_BIASCOR[ID].AVG_LCFIT[INDEX_c][j1d] ;
	  Dc  = fabs(dif/BINSIZE_c);
	  
	  WGT = (1.0 - Dz) * (1.0 - Ds) * (1.0 - Dc) * ( 1.0 - Dm); 
	  
	  // prepare DEBUG_LISTs in case of abort
	  DEBUG_LIST_DIF[0][NCELL_INTERP_USE]  = Dz;
	  DEBUG_LIST_DIF[1][NCELL_INTERP_USE]  = Dm;
	  DEBUG_LIST_DIF[2][NCELL_INTERP_USE]  = Ds;
	  DEBUG_LIST_DIF[3][NCELL_INTERP_USE]  = Dc; 
	  DEBUG_LIST_INDX[0][NCELL_INTERP_USE] = iz ;
	  DEBUG_LIST_INDX[1][NCELL_INTERP_USE] = im ;
	  DEBUG_LIST_INDX[2][NCELL_INTERP_USE] = is ;
	  DEBUG_LIST_INDX[3][NCELL_INTERP_USE] = ic ;
	  DEBUG_LIST_WGT[NCELL_INTERP_USE]     = WGT ;
	  DEBUG_LIST_NPERCELL[NCELL_INTERP_USE] = NperCell ;

	  if ( WGT < 0.0 ) { WGT = 0.0 ; }
	
	  SUM_WGT   += WGT ;
	  NSUM_Cell += NperCell ; // sum Nevt in nbr cells
	  NCELL_INTERP_USE++ ;
	  USEZ[iz]++ ;
	
	  // now loop over the data fit params (mB,s,c) or MU to update bias sums
	  for(ipar = ILCPAR_MIN; ipar <= ILCPAR_MAX; ipar++ ) {	    
	    VAL  = INFO_BIASCOR.FITPARBIAS[IDSAMPLE][j1d].VAL[ipar] ; 
	    ERR  = INFO_BIASCOR.FITPARBIAS[IDSAMPLE][j1d].ERR[ipar] ; 
	    RMS  = INFO_BIASCOR.FITPARBIAS[IDSAMPLE][j1d].RMS[ipar] ; 
	    
	    SUM_VAL[ipar]      += (WGT * VAL );
	    SUM_SQRMS[ipar]    += (WGT * RMS*RMS );
	    SUM_SQERRINV[ipar] += (WGT / (ERR*ERR) );
	    SUM_ERR[ipar]      += (WGT * ERR ) ;	 
	  } // end ipar
	  
	  if ( LDMP ) {
	    printf( " xxx %2d,%2d,%2d,%2d  %5.4f %5.2f %5.2f %6.3f  ",
		    iz, im, is, ic,  
		    CELLINFO_BIASCOR[IDSAMPLE].AVG_z[j1d],
		    CELLINFO_BIASCOR[IDSAMPLE].AVG_m[j1d],
		    CELLINFO_BIASCOR[IDSAMPLE].AVG_LCFIT[INDEX_s][j1d],
		    CELLINFO_BIASCOR[IDSAMPLE].AVG_LCFIT[INDEX_c ][j1d] ) ;
	    
	    printf("  %6.3f %5.2f %6.3f  %3d %.2f ",
		   INFO_BIASCOR.FITPARBIAS[IDSAMPLE][j1d].VAL[INDEX_d],
		   INFO_BIASCOR.FITPARBIAS[IDSAMPLE][j1d].VAL[INDEX_s],
		   INFO_BIASCOR.FITPARBIAS[IDSAMPLE][j1d].VAL[INDEX_c],
		   NperCell, WGT );	  
	    printf("\n");  fflush(stdout);
	  }
	  
	} // end ic
      } // end is
    }  // end im
  } // end iz
  
  
  int  NCELL_INTERP_MIN = 3;
  bool PASSCUT_NCELL_INTERP = ( NCELL_INTERP_USE >= NCELL_INTERP_MIN );

  if ( LDMP ) {
    char passfail[] = "PASS";
    if ( !PASSCUT_NCELL_INTERP ) { sprintf(passfail,"FAIL"); }
    
    printf("\n") ;
    printf(" xxx\t SUM_WGT = %le  \n", 	SUM_WGT );
    printf(" xxx\t NCELL_INTERP_USE=%d of %d --> %s CUT>=%d\n", 
	   NCELL_INTERP_USE, NCELL_INTERP_TOT, 
	   passfail, NCELL_INTERP_MIN );
    fflush(stdout);
  }

   // require enough cells for interpolation (July 2016)
   if ( !PASSCUT_NCELL_INTERP ) { return(-9) ; } 
   if ( !USE_CENTER_CELL      ) { return(-10); } // 9.29.2020

   // require both z-bins to be used.
   int ISKIP = 0 ; 
   if ( IZMIN >=  0 ) { ISKIP = (USEZ[IZMIN]==0) ; }
   if ( IZMAX >=  0 ) { ISKIP = (USEZ[IZMAX]==0) ; }

   if ( LDMP ) {
     printf(" xxx IZMIN=%d IZMAX=%d  USEZ=%d,%d  ISKIP=%d\n",
	    IZMIN, IZMAX, USEZ[IZMIN], USEZ[IZMAX], ISKIP );
     fflush(stdout);
   }
   if ( ISKIP ) { return(-11); } 

   
   OK = 0 ;
   int NTMP = NSUM_Cell ;
   if ( NTMP >= BIASCOR_MINSUM ) { OK = 1; }
   if ( NTMP >= 2 &&  z > INPUTS.zmax ) { OK = 1; }

   if ( LDMP ) {
     printf(" xxx NSUM_Cell=%d  (cut=%d) OK=%d \n",
	    NSUM_Cell, BIASCOR_MINSUM, OK); fflush(stdout);
     fflush(stdout);
   }

   if ( OK == 0 ) { return(-12); }   

  // - - - - - - - - - - 
  // make sure that SUMWGT > 0 
  if ( SUM_WGT <= 1.0E-9 ) {
    int icell ;
    print_preAbort_banner(fnam);
    printf("  Called by function: %s \n", callFun );
    printf("  IZMIN/MAX=%d/%d   IMMIN/MAX=%d,%d  "
	   "ISMIN/MAX=%d/%d   ICMIN/MAX=%d/%d\n",	   
	   IZMIN,IZMAX,  IMMIN, IMMAX, ISMIN,ISMAX,   ICMIN, ICMAX);
    printf("  VALUE(z,m,s,c)   = %.4f, %.4f, %.4f, %.4f \n",
	   z, m, s, c );
    printf("  BINSIZE(z,m,s,c) = %.4f, %.4f, %.4f, %.4f \n",
	   BINSIZE_z, BINSIZE_m, BINSIZE_s, BINSIZE_c );
    
    printf("\n");
    printf("   cell   iz im is ic    Dz     Dm     Ds      Dc  "
	   "Ncell  WGT \n");
    
    for(icell=0; icell < NCELL_INTERP_USE; icell++ ) {
      printf("    %3d   %2d %2d %2d %2d   %6.3f %6.3f %6.3f %6.3f  %2d  %.3le\n"
	     ,icell
	     ,DEBUG_LIST_INDX[0][icell]
	     ,DEBUG_LIST_INDX[1][icell]
	     ,DEBUG_LIST_INDX[2][icell]
	     ,DEBUG_LIST_INDX[3][icell]
	     ,DEBUG_LIST_DIF[0][icell]
	     ,DEBUG_LIST_DIF[1][icell]
	     ,DEBUG_LIST_DIF[2][icell]
	     ,DEBUG_LIST_DIF[3][icell]
	     ,DEBUG_LIST_NPERCELL[icell]
	     ,DEBUG_LIST_WGT[icell] );
    }
    sprintf(c1err,"SUM_WGT=%le for  CID=%s", SUM_WGT, cid) ;
    sprintf(c2err,"a=%.3f b=%.2f gDM=%.3f  "
	    "z=%.4f  m=%.2f mB=%.4f s=%.4f c=%.4f", 
	    a, b, gDM, z, m, mB, s, c ) ;
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }      
  
  // update bias for each fit param (ipar=mB,s,c)
  for(ipar = ILCPAR_MIN; ipar <= ILCPAR_MAX; ipar++ ) {
    FITPARBIAS->VAL[ipar]  = SUM_VAL[ipar] / SUM_WGT ;
    FITPARBIAS->ERR[ipar]  = sqrt((1.0/SUM_SQERRINV[ipar]) / SUM_WGT);
    FITPARBIAS->RMS[ipar]  = sqrt(SUM_SQRMS[ipar]/SUM_WGT);
    if ( fabs( FITPARBIAS->VAL[ipar]) > 20.0 ) { BADBIAS=1; }
  } 
  FITPARBIAS->NEVT_BIASCOR = NSUM_Cell ; // Mar 31 2023
  //  printf(" xxx %s: cid=%s  NSUM_cell=%d \n", fnam, cid, NSUM_Cell);

  if ( LDMP ) {
    printf("\n") ;
    for(ipar = ILCPAR_MIN; ipar <= ILCPAR_MAX; ipar++ ) {
      printf(" xxx bias(%2.2s) = %7.4f +-  %7.4f   SQERRINV=%le\n"
	     ,BIASCOR_NAME_LCFIT[ipar]
	     ,FITPARBIAS->VAL[ipar], FITPARBIAS->ERR[ipar] 
	     ,SUM_SQERRINV[ipar]  );
    }

    if ( DO_BIASCOR_MU == false ) {
      double bias_mB = FITPARBIAS->VAL[INDEX_d];
      double bias_s  = FITPARBIAS->VAL[INDEX_s];
      double bias_c  = FITPARBIAS->VAL[INDEX_c] ;
      double muBias  = bias_mB + a*bias_s - b*bias_c ;
      if ( LDMP ) 
	{ printf(" xxx bias(mu) = %7.4f \n", muBias ); }
    }
     
    fflush(stdout);
    //    debugexit(fnam);
  }

  if ( BADBIAS ) { LDMP=1; goto START ; }

  return(1) ;

} // end get_fitParBias

// ======================================================
int get_muCOVcorr(char *cid, 
		   BIASCORLIST_DEF *BIASCORLIST, int DUMPFLAG,
		  double *muCOVscale, double *muCOVadd, int *i1d_cen ) {

  // Created July 1 2016: 
  // Analog of get_fitParBias(), but for scale on muCOV.
  // 
  // inputs:
  //   cid          = name of SN (for error message)
  //   BIASCORLIST  = list of input values
  //
  // Output:
  //   muCovScale   # scale for covariance
  //   muCOVadd     # optional additive term for cov
  //   i1d_cen      #  central i1d bin index
  //
  //   Function returns 1 on success; 0 on failure
  //
  // Jun 11 2021: include logmass dependence.
  // Jun 29 2021: check INPUTS.interp_biascor_logmass
  // Sep 14 2021: check CELL_MUCOVSCALE->USE[j1d] and return 0 for
  //              events that have no valid MUSCALE -> bug fix !
  //
  // Sep 27 2021: return i1d_cen for diagnostic/debug/abort-message.

  int ia, ib, ig, iz, im, ic, IZ, IM, IC, j1d, IMMIN, IMMAX ;

  //  bool DO_COVSCALE = (INPUTS.opt_biasCor & MASK_BIASCOR_MUCOVSCALE) > 0;
  bool DO_COVADD   = (INPUTS.opt_biasCor & MASK_BIASCOR_MUCOVADD) > 0;

  // -----------------------------------------
  // strip BIASCORLIST inputs into local variables
  double z  = BIASCORLIST->z ;
  double m  = BIASCORLIST->host_logmass ;
  double c  = BIASCORLIST->FITPAR[INDEX_c];
  double a  = BIASCORLIST->alpha ;
  double b  = BIASCORLIST->beta ;
  double g  = BIASCORLIST->gammadm ;
  int IDSAMPLE = BIASCORLIST->idsample ;  

  // get bin info into local variables
  CELLINFO_DEF *CELL_MUCOVSCALE = &CELLINFO_MUCOVSCALE[IDSAMPLE];
  //  CELLINFO_DEF *CELL_MUCOVADD   = &CELLINFO_MUCOVADD[IDSAMPLE];
  int  NBINz   = CELL_MUCOVSCALE->BININFO_z.nbin ;
  int  NBINm   = CELL_MUCOVSCALE->BININFO_m.nbin ;
  int  NBINc   = CELL_MUCOVSCALE->BININFO_LCFIT[INDEX_c].nbin ;
 
  double BINSIZE_z = CELL_MUCOVSCALE->BININFO_z.binSize ;
  double BINSIZE_m = CELL_MUCOVSCALE->BININFO_m.binSize ;
  double BINSIZE_c = CELL_MUCOVSCALE->BININFO_LCFIT[INDEX_c].binSize ;
  
  BININFO_DEF *BININFO_SIM_ALPHA, *BININFO_SIM_BETA, *BININFO_SIM_GAMMADM ;
  float FDUMMY[10];
  float *ptr_MUCOVSCALE = FDUMMY ;
  float *ptr_MUCOVADD   = FDUMMY ; // avoid -Wall warnings

  double dif, Dz, Dm, Dc, WGT, SUM_WGT, SUM_muCOVscale, SUM_muCOVadd; 
  double muCOVscale_biascor=0.0, muCOVadd_biascor=0.0 ;
  double muCOVscale_local, muCOVadd_local  ;
  bool USEBIN_CENTER ;
  char fnam[] = "get_muCOVcorr" ;

  // -------------- BEGIN --------------

  BININFO_SIM_ALPHA    = &INFO_BIASCOR.BININFO_SIM_ALPHA;
  BININFO_SIM_BETA     = &INFO_BIASCOR.BININFO_SIM_BETA ;
  BININFO_SIM_GAMMADM  = &INFO_BIASCOR.BININFO_SIM_GAMMADM ;
  ptr_MUCOVSCALE       = INFO_BIASCOR.MUCOVSCALE[IDSAMPLE] ;
  if ( DO_COVADD ) { ptr_MUCOVADD = INFO_BIASCOR.MUCOVADD[IDSAMPLE]; }

  // init output
  muCOVscale_local = 1.0 ;
  *muCOVscale = muCOVscale_local ;

  muCOVadd_local = 0.0 ;
  *muCOVadd = muCOVadd_local ;

  *i1d_cen = -9;

  if ( (INPUTS.opt_biasCor & MASK_BIASCOR_MUCOVSCALE)==0   ) { return(1); }

  // check "noBiasCor" option (Aug 20 2016)
  if  ( SAMPLE_BIASCOR[IDSAMPLE].DOFLAG_BIASCOR == 0 ) { return(1); }

  // get indices
  ia  = IBINFUN(a,  BININFO_SIM_ALPHA,   0, "" );
  ib  = IBINFUN(b,  BININFO_SIM_BETA,    0, "" );
  ig  = IBINFUN(g,  BININFO_SIM_GAMMADM, 0, "" );
  IZ  = IBINFUN(z,  &CELL_MUCOVSCALE->BININFO_z,  0, "" );

  // for color & logmass bin, use OPT=2 to allow values outside BININFO 
  // range to be pulled into edge bin.
  IM  = IBINFUN(m, &CELL_MUCOVSCALE->BININFO_m,              2, "");
  IC  = IBINFUN(c, &CELL_MUCOVSCALE->BININFO_LCFIT[INDEX_c], 2, ""); 
  
  SUM_WGT = SUM_muCOVscale = SUM_muCOVadd = 0.0 ;

  if ( INPUTS.interp_biascor_logmass ) 
    { IMMIN = IM-1; IMMAX = IM+1;}
  else
    { IMMIN = IMMAX = IM; }  // do NOT interp logmass dimension

  USEBIN_CENTER = false;

  // - - - - - - 

  for(iz = IZ-1; iz <= IZ+1; iz++ ) {
    if ( iz < 0 )      { continue ; }
    if ( iz >= NBINz ) { continue ; }

    for(im = IMMIN; im <= IMMAX; im++ ) {
      if ( im < 0 )      { continue ; }
      if ( im >= NBINm ) { continue ; }
          
      for(ic = IC-1; ic <= IC+1; ic++ ) {
	if ( ic < 0      ) { continue ; } 
	if ( ic >= NBINc ) { continue ; }  

	j1d = CELL_MUCOVSCALE->MAPCELL[ia][ib][ig][iz][im][0][ic] ;

	if ( !CELL_MUCOVSCALE->USE[j1d] ) { continue; } // 9 2021

	if ( j1d >= CELL_MUCOVSCALE->NCELL || j1d < 0 ) {
	  sprintf(c1err,"Invalid j1d=%d ", j1d);
	  sprintf(c2err,"ia=%d ib=%d iz=%d im=%d ic=%d",
		  ia, ib, iz, im, ic);
	  errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
	}
       
	if ( iz==IZ && ic==IC && im==IM ) 
	  { USEBIN_CENTER = true; *i1d_cen = j1d; }

	// get distance between current data value and bin-center  
	dif = z - CELL_MUCOVSCALE->AVG_z[j1d];
	Dz  = fabs(dif/BINSIZE_z) ;

	dif = m - CELL_MUCOVSCALE->AVG_m[j1d];	
	if ( INPUTS.interp_biascor_logmass ) 
	  { Dm  = fabs(dif/BINSIZE_m) ;  }
	else 
	  { Dm  = 0.0 ; } // Jun 2021	
	
	dif = c - CELL_MUCOVSCALE->AVG_LCFIT[INDEX_c][j1d];
	Dc  = fabs(dif/BINSIZE_c);
	
	// only keep closest bins to interpolate
	if ( Dz  > 0.99 ) { continue ; }
	if ( Dc  > 0.99 ) { continue ; }
	if ( Dm  > 0.99 ) { continue ; }
	
	WGT        = (1.0 - Dz) * (1.0 - Dm) * (1.0 - Dc) ;
	SUM_WGT   += WGT ;
	
	muCOVscale_biascor = (double)ptr_MUCOVSCALE[j1d];
	SUM_muCOVscale    += ( WGT * muCOVscale_biascor );
	
	if ( DO_COVADD ) {
	  muCOVadd_biascor = (double)ptr_MUCOVADD[j1d];
	  SUM_muCOVadd += ( WGT * muCOVadd_biascor );
	}

	if ( DUMPFLAG) {
	  printf(" xxx %s: j1d=%d, ic=%d im=%d iz=%d "
		 "muCOVscale/add = %.3f/%.5f WGT=%f\n", 
		 fnam, j1d, ic,im,iz, 
		 muCOVscale_biascor, muCOVadd_biascor, WGT);
	  
	  fflush(stdout);
	}

      } // ic
    }  // im
  } // iz
  
  // - - - - -
  if( SUM_WGT > 0.01 && USEBIN_CENTER ) {
    muCOVscale_local = SUM_muCOVscale / SUM_WGT ;
    if ( DO_COVADD ) {
      muCOVadd_local = SUM_muCOVadd / SUM_WGT ;
    }
  }
  else {
    return(0);
  }


  // - - - - - - - -
  if ( DUMPFLAG) {
    printf(" xxx %s: IC=%d IM=%d IZ=%d muCOVscale = %f/%f = %f \n", 
	   fnam,IC,IM,IZ, SUM_muCOVscale, SUM_WGT, muCOVscale_local);
    if ( DO_COVADD ) {
      printf(" xxx %s: IC=%d IM=%d IZ=%d muCOVadd = %f/%f = %f \n", 
	     fnam,IC,IM,IZ, SUM_muCOVadd, SUM_WGT, muCOVadd_local);
    }
    fflush(stdout);
  }

  // load output arg.
  *muCOVscale = muCOVscale_local ;
  *muCOVadd   = muCOVadd_local ;

  return(1);

} // end get_muCOVcorr



// ======================================================
void write_debug_mucovcorr(int IDSAMPLE, double *muDif_list, double *muBias_list,
			   double *muErr_list, double *muErr_raw_list ) {

  // if debug_mucovscale is set, write two files:
  // Info per I1D mucov bin
  // Info per biasCor event.
  //
  // May 26 2023: include SNRMAX column
  // Jun 02 2026: add muBias and muErr_raw to 2nd BIASCOR.DAT file

  CELLINFO_DEF *CELL_MUCOVSCALE = &CELLINFO_MUCOVSCALE[IDSAMPLE];
  //CELLINFO_DEF *CELL_MUCOVADD   = &CELLINFO_MUCOVADD[IDSAMPLE];

  int NCELL  = CELLINFO_MUCOVSCALE[IDSAMPLE].NCELL ;
  FILE *fp;
  int  i1d, NperCell;
  bool USE;
  char outfile[200], line[200], *name; 
  char fnam[] = "write_debug_mucovcorr";

  // --------- BEGIN ----------

  // start with muCOV[add,scale] per bin

  sprintf(outfile,"%s_IDSAMPLE%d_MUCOVCORR.DAT", INPUTS.PREFIX, IDSAMPLE); 
  printf("DEBUG: Create diagnostic file %s\n", outfile);
  fp = fopen(outfile,"wt");
  check_file_pointer(fp, outfile, "wt", fnam);

  fprintf(fp,"VARNAMES: ROW BIN_MUCOV Ncell  zMEAN cMEAN mMEAN "
	  "MUCOVSCALE MUCOVADD\n");

  for(i1d=0; i1d < NCELL ; i1d++ ) {

      // check if there is valid biasCor for this event
    NperCell = CELLINFO_MUCOVSCALE[IDSAMPLE].NperCell[i1d];
    USE      = CELLINFO_MUCOVSCALE[IDSAMPLE].USE[i1d] ;

    if ( NperCell < INPUTS.min_per_cell_biasCor )  { continue ; }
    if ( !USE ) { continue; }

    sprintf(line,"SN: "
	    "%4d %4d %5d  "       // ROW bin Ncell
	    "%5.3f %6.3f %6.3f "    // zMEAN cMEAN mMEAN
	    "%7.3f %7.4f"              // MUCOVSCALE MUCOVADD
	    ,i1d, i1d
	    ,CELL_MUCOVSCALE->NperCell[i1d]
	    ,CELL_MUCOVSCALE->AVG_z[i1d]
	    ,CELL_MUCOVSCALE->AVG_LCFIT[INDEX_c][i1d]
	    ,CELL_MUCOVSCALE->AVG_m[i1d]
	    ,INFO_BIASCOR.MUCOVSCALE[IDSAMPLE][i1d]
	    ,INFO_BIASCOR.MUCOVADD[IDSAMPLE][i1d]
	    );

    fprintf(fp, "%s\n", line);
  }  // end i1d loop over cells

  fclose(fp);

  // - - - - - - - - - -  -
  // 2nd file is each biasCor event for this IDSAMPLE

  sprintf(outfile,"%s_IDSAMPLE%d_BIASCOR.DAT", INPUTS.PREFIX, IDSAMPLE); 
  printf("DEBUG: Create diagnostic file %s\n", outfile);
  fp = fopen(outfile,"wt");
  check_file_pointer(fp, outfile, "wt", fnam);

  fprintf(fp, "# each CID is biasCor event for IDSAMPLE=%d\n", IDSAMPLE);

  fprintf(fp,"VARNAMES: CID  BIN_MUCOV  zHD c SNRMAX "
	    "MUDIF MUBIAS  MUERR MUERR_RAW MUCOVSCALE MUCOVADD\n");

  CELLINFO_DEF *CELL_BIASCOR  = &CELLINFO_BIASCOR[IDSAMPLE];
  int NBIASCOR_CUTS    = SAMPLE_BIASCOR[IDSAMPLE].NBIASCOR_CUTS ;
  int isp, ievt, J1D;

  for(isp=0; isp < NBIASCOR_CUTS; isp++ ) {
      ievt = SAMPLE_BIASCOR[IDSAMPLE].IROW_CUTS[isp] ;

      // check if there is valid biasCor for this event
      J1D = J1D_biasCor(ievt,fnam);
      NperCell = CELL_BIASCOR->NperCell[J1D];
      if ( NperCell < INPUTS.min_per_cell_biasCor )  { continue ; }

      // check for valid muCov correction
      i1d      = INFO_BIASCOR.TABLEVAR.IMUCOV[ievt] ;
      if ( i1d < 0 )                          { continue ; }
      if ( !CELL_MUCOVSCALE->USE[i1d] )       { continue; }

      name = INFO_BIASCOR.TABLEVAR.name[ievt];  (void)name;
      sprintf(line,"SN: "
	      "%8s %4d  "         // name bin 
	      "%5.3f %6.3f %5.1f "   // zHD, c, SNRMAX
	      "%6.3f %6.3f "         // MUDIF  MUBIAS
	      "%.3f %.3f "          // MUERR  MUERR_RAW  (added Jun 2026)
	      "%7.3f %7.4f"         // MUCOVSCALE MUCOVADD	      
      	      ,INFO_BIASCOR.TABLEVAR.name[ievt]
	      ,INFO_BIASCOR.TABLEVAR.IMUCOV[ievt]
	      ,INFO_BIASCOR.TABLEVAR.zhd[ievt]
	      ,INFO_BIASCOR.TABLEVAR.fitpar[INDEX_c][ievt]
	      ,INFO_BIASCOR.TABLEVAR.snrmax[ievt]
	      ,muDif_list[ievt]
	      ,muBias_list[ievt]
	      ,muErr_list[ievt]
	      ,muErr_raw_list[ievt]
	      ,INFO_BIASCOR.MUCOVSCALE[IDSAMPLE][i1d]
	      ,INFO_BIASCOR.MUCOVADD[IDSAMPLE][i1d]
      	      );
      fprintf(fp, "%s\n", line);
    }  // end isp loop over sparse events

    fclose(fp);

  return;

} // end write_debug_mucovcorr


// ==========================================================
void dump_muCOVcorr_izbin(int iz_dump, int mxevt_dump, char *callFun ) {

  // Created May 29 2026
  // dump muCOVscale & add for first 'mxevt_dump' data events in iz_dump bin

  int  NSN_DATA  = INFO_DATA.TABLEVAR.NSN_ALL ;
  int  iz, isn, nevt_dump = 0;
  char fnam[100];
  concat_callfun_plus_fnam(callFun, "dump_muCOVcorr_izbin", fnam);  (void)fnam;

  // ----------- BEGIN ------------- 

  printf(" xxx --------------------------------------------- \n");
  printf(" xxx %s for %d events in IZBIN=%d \n", fnam, mxevt_dump, iz_dump );

  for ( isn=0; isn < NSN_DATA; isn++ ) {
    if ( INFO_DATA.TABLEVAR.CUTMASK[isn] > 0 ) { continue; }
    iz   = INFO_DATA.TABLEVAR.IZBIN[isn];
    if ( iz != iz_dump    ) { continue ; }
    dump_muCOVcorr_event(isn);

    nevt_dump++ ;
    if ( nevt_dump > mxevt_dump ) { return; }
  }

  return;
} // end dump_muCOVcorr_izbin


// ======================================================
void dump_muCOVcorr_event(int n) {

  int NBINa     = INFO_BIASCOR.BININFO_SIM_ALPHA.nbin;
  int NBINb     = INFO_BIASCOR.BININFO_SIM_BETA.nbin;
  int NBINg     = INFO_BIASCOR.BININFO_SIM_GAMMADM.nbin;
  char *name    = INFO_DATA.TABLEVAR.name[n];
  int IDSURVEY  = INFO_DATA.TABLEVAR.IDSURVEY[n];
  int IZBIN     = INFO_DATA.TABLEVAR.IZBIN[n];

  int ia, ib, ig, i1d;
  double MUCOVSCALE, MUCOVADD;
  char fnam[] = "dump_muCOVcorr_event" ;

  // -----------BEGIN ------------

  //  printf(" xxx - - - - - - - - - - - - - - - - - - - - - - -  - \n");
  printf(" xxx %s: CID=%s  IDSURVEY=%d  IZBIN=%d: \n", fnam, name, IDSURVEY, IZBIN );
  for(ia=0; ia < NBINa; ia++ ) {
    for(ib=0; ib < NBINb; ib++ ) {
      for(ig=0; ig < NBINg; ig++ ) {

        MUCOVSCALE = INFO_DATA.MUCOVSCALE_ALPHABETA[n][ia][ib][ig];
	MUCOVADD   = INFO_DATA.MUCOVADD_ALPHABETA[n][ia][ib][ig];
	i1d        = INFO_DATA.I1D_MUCOVSCALE[n][ia][ib][ig];
	printf(" xxx %s:    ia,ib,ig=%d,%d,%d | i1d=%d | "
	       "MUCOV[SCALE,ADD]=%.3f, %.4f\n",
	       fnam, ia,ib,ig, i1d, MUCOVSCALE, MUCOVADD );	
      }
    }
  }

  fflush(stdout);

  return;

} // end dump_muCOVcorr_event

// ======================================================
void setup_CELLINFO_biasCor(int IDSAMPLE) {

  // Created Aug 23 2016
  // Setup 5D biasCor cells for input IDSAMPLE

  int NSAMPLE   = NSAMPLE_BIASCOR ;
  int MEMCELL   = NSAMPLE * sizeof(CELLINFO_DEF);
  int INDX;
  int debug_malloc = INPUTS.debug_malloc ;
  char fnam[] = "setup_CELLINFO_biasCor" ;

  // ------------ BEGIN -----------

  // on first call, allocate CELLINFO structures
  if ( IDSAMPLE == 0 ) {

    fprintf(FP_STDOUT, "\n# ============== %s ================= \n", fnam);

    print_debug_malloc(+1*debug_malloc,fnam);
    CELLINFO_BIASCOR    = (CELLINFO_DEF*) malloc ( MEMCELL );
    CELLINFO_MUCOVSCALE = (CELLINFO_DEF*) malloc ( MEMCELL );
    CELLINFO_MUCOVADD   = (CELLINFO_DEF*) malloc ( MEMCELL );

    // setup bining for SIMalpha,beta; note storage in different structure
    // since alpha,beta,gammaDM binning is fixed for all IDSAMPLEs
    fprintf(FP_STDOUT, "\n\t\t Global Alpha,Beta Binning \n"); 
    fflush(FP_STDOUT);

    setup_BININFO_biasCor(IDSAMPLE, 100, MXa,  
			  &INFO_BIASCOR.BININFO_SIM_ALPHA );    
    setup_BININFO_biasCor(IDSAMPLE, 200, MXb,
			  &INFO_BIASCOR.BININFO_SIM_BETA );   
    setup_BININFO_biasCor(IDSAMPLE, 300, MXg,			    
			  &INFO_BIASCOR.BININFO_SIM_GAMMADM ); 
  }


  CELLINFO_BIASCOR[IDSAMPLE].BININFO_z.nbin  = 0 ; 
  CELLINFO_BIASCOR[IDSAMPLE].NCELL           = 0 ;

  if ( SAMPLE_BIASCOR[IDSAMPLE].DOFLAG_BIASCOR==0 ) { return ; }

  fprintf(FP_STDOUT, "\n\t Setup biasCor bins for SAMPLE = %s \n",
	 SAMPLE_BIASCOR[IDSAMPLE].NAME ); fflush(FP_STDOUT);

  // setup binning for redshift
  setup_BININFO_biasCor(IDSAMPLE, -1, MXz, 
			&CELLINFO_BIASCOR[IDSAMPLE].BININFO_z ); 

  // setup binning for logmass (Aug 2019)
  setup_BININFO_biasCor(IDSAMPLE, -2, MXm, 
			&CELLINFO_BIASCOR[IDSAMPLE].BININFO_m ); 

  // setup binning for mB,x1,c
  for(INDX=1; INDX<NLCPAR ; INDX++ ) { // skip mB
    setup_BININFO_biasCor(IDSAMPLE, INDX, MAXBIN_BIASCOR_FITPAR,
			  &CELLINFO_BIASCOR[IDSAMPLE].BININFO_LCFIT[INDX] );
  }
  fflush(FP_STDOUT);

  // make map between 5D indices and 1D index
  set_MAPCELL_biasCor(IDSAMPLE);

  return ;

} // end setup_CELLINFO_biasCor

// ======================================================
void setup_BININFO_biasCor(int IDSAMPLE, int ipar_LCFIT, int MAXBIN, 
			   BININFO_DEF *BININFO) {

  // 
  // ipar_LCFIT = -1    --> redshift
  // ipar_LCFIT = -2    --> logmass
  // ipar_LCFIT = 0,1,2 --> mB, x1, c    (fitted)
  // ipar_LCFIT = 100   --> SIM_ALPHA    (generated)
  // ipar_LCFIT = 200   --> SIM_BETA     (generated)
  // ipar_LCFIT = 300   --> SIM_GAMMADM  (generated)
  // Output: *BININFO
  // 
  // Oct 8 2016: adjust LO_MAX calc to allow for TEXT truncation
  //
  // Apr 30 2017: change "nbin>=MAXBIN" -> "nbin>MAXBIN" for abort trap.
  // Jul 16 2019: process SIM_gammaDM
  // Mar 31 2020: allow 1 bin for beta as well as gamma; see OK1BIN
  // May 08 2024: adapt for BAYESN

  bool ISMODEL_BAYESN = INPUTS.ISMODEL_LCFIT_BAYESN;
  bool ISMODEL_SALT2  = INPUTS.ISMODEL_LCFIT_SALT2;
  double val_lo, val_hi, VAL_MIN, VAL_MAX, VAL_BIN;
  int nbin ;
  char NAME[20];
  char fnam[] = "setup_BININFO_biasCor" ;

  // ------------- BEGIN ----------------

  VAL_BIN = -9.0 ;
  
  if ( ISMODEL_BAYESN && ipar_LCFIT >= 100)   {
    VAL_MIN = SIM_ABG_BAYESN;
    VAL_MAX = SIM_ABG_BAYESN;
    VAL_BIN = 0.0;
  } 
  

  if ( ipar_LCFIT >= 0 && ipar_LCFIT < 10 ) {
    // mb, x1, c
    VAL_MIN  = BIASCOR_MINVAL_LCFIT[ipar_LCFIT] ; 
    VAL_MAX  = BIASCOR_MAXVAL_LCFIT[ipar_LCFIT] ;
    VAL_BIN  = SAMPLE_BIASCOR[IDSAMPLE].BINSIZE_FITPAR[ipar_LCFIT] ;
    sprintf(NAME,"%s", BIASCOR_NAME_LCFIT[ipar_LCFIT] );
  }
  else if ( ipar_LCFIT == -1 ) {  
    // redshift
    VAL_MIN = SAMPLE_BIASCOR[IDSAMPLE].RANGE_REDSHIFT[0];
    VAL_MAX = SAMPLE_BIASCOR[IDSAMPLE].RANGE_REDSHIFT[1];
    VAL_BIN = SAMPLE_BIASCOR[IDSAMPLE].BINSIZE_REDSHIFT ;
    sprintf(NAME,"z");

    // add one more z bin on the high-z side to get better
    // interpolation in last z-bin
    VAL_MAX += VAL_BIN ;    
  }
  else if ( ipar_LCFIT == -2 ) {  
    // logmass
    VAL_MIN = SAMPLE_BIASCOR[IDSAMPLE].RANGE_LOGMASS[0];
    VAL_MAX = SAMPLE_BIASCOR[IDSAMPLE].RANGE_LOGMASS[1];
    VAL_BIN = SAMPLE_BIASCOR[IDSAMPLE].BINSIZE_LOGMASS ;
    sprintf(NAME,"m");
  }
  else if ( ISMODEL_SALT2 && ipar_LCFIT == 100*INDEX_s ) {
    // get info for SIMalpha binning
    get_BININFO_biasCor_abg("SIM_alpha", 
			    &VAL_MIN, &VAL_MAX, &VAL_BIN );
    sprintf(NAME,"SIM_alpha");
  }
  else if ( ISMODEL_SALT2 && ipar_LCFIT == 100*INDEX_c ) {
    // get info for SIM_beta binning
    get_BININFO_biasCor_abg("SIM_beta", 
			    &VAL_MIN, &VAL_MAX, &VAL_BIN );
    sprintf(NAME,"SIM_beta");
  }
  else if ( ISMODEL_SALT2 && ipar_LCFIT == 300 ) {
    // get info for SIM_gammaDM binning (Jul 2019)
    get_BININFO_biasCor_abg("SIM_gammaDM", 
			    &VAL_MIN, &VAL_MAX, &VAL_BIN );
    sprintf(NAME,"SIM_gammaDM");
    INFO_BIASCOR.GAMMADM_OFFSET = (VAL_MIN + VAL_MAX)/2.0;

    /*
    printf(" xxx %s: VAL_MIN/MAX=%.3f/%.3f VAL_BIN=%.3f  "
	   "OFFSET = %.3f \n", 
	   fnam, VAL_MIN, VAL_MAX, VAL_BIN, INFO_BIASCOR.GAMMADM_OFFSET);
    */
  }

  
  // - - - - -
  if ( VAL_BIN < 0.0 ) {
    sprintf(c1err,"Invalid ipar_LCFIT=%d for IDSAMPLE=%d", ipar_LCFIT, IDSAMPLE );    
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, ""); 
  }


  // allow 1 bin for alpha, beta, gamma; but not for other params
  bool ONEBIN = (VAL_MAX == VAL_MIN) ;
  bool OK1BIN = ( ONEBIN && (ipar_LCFIT >= 100) ) ;
  if ( VAL_MAX <= VAL_MIN  && !OK1BIN ) {
    sprintf(c1err,"%s VAL_MAX=%f  <=  VAL_MIN=%f", 
	    NAME, VAL_MAX, VAL_MIN);
    sprintf(c2err,"VAL_BIN = %f \n", VAL_BIN);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  // -----------------------------
  nbin=0 ;
  double LO_MIN = VAL_MIN;
  double LO_MAX = VAL_MAX - 0.99*VAL_BIN ;

  for(val_lo = LO_MIN; val_lo <= LO_MAX; val_lo += VAL_BIN ) {   
    val_hi = val_lo + VAL_BIN ;

    if ( nbin < MAXBIN ) {
      BININFO->lo[nbin]  = val_lo ;
      BININFO->hi[nbin]  = val_hi ;
      BININFO->avg[nbin] = 0.5 * (val_lo + val_hi) ;
    }
    nbin++  ;
    if ( VAL_BIN == 0.0 ) { val_lo += 0.00001; }
  } // end val_lo loop

  BININFO->nbin    = nbin ;
  BININFO->binSize = VAL_BIN ;
  sprintf(BININFO->varName, "%s", NAME);

  fprintf(FP_STDOUT, "  %s: define %2d %2s bins from %6.3f to %6.3f \n",
	 fnam, nbin, NAME, BININFO->lo[0], BININFO->hi[nbin-1] );

  
  if ( nbin > MAXBIN ) {
    sprintf(c1err,"nbin = %d exceeds MAXBIN=%d or MXpar=%d", 
	    nbin, MAXBIN, MXpar );
    sprintf(c2err,"Check %s binning.", NAME);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);       
  }

  fflush(FP_STDOUT);

  return ;

} // end setup_BININFO_biasCor


// ==================================================
void  get_BININFO_biasCor_abg(char *varName, 
			      double *VAL_MIN, double *VAL_MAX, 
			      double *VAL_BIN ) {

  // Return binning for SIM_alpha or SIM_beta or SIM_gammaDM.
  // This is tricky because there are two ways to define
  // alpha,beta bins:
  //
  // 1) alpha,beta,gammaDM are defined on a grid
  //      --> use native grid from sim file
  // 2) alpha,beta,gammaDM are continuous
  //      --> force 2x2 grid
  //
  // Apr 28 2017: abort if NVAL > NBMAX
  // Jul 16 2019: allow for gammaDM
  // Mar 31 2020: store min/max per IDSURVEY (since IDSAMPLE not yet known)
  // Jul 03 2020: if ipar[IPAR_ABG] == 3, force one bin
  // Feb 09 2022: fix to work for fixed param; e.g. ipar[IPAR_ABG]=0
  //
  double valmin_loc, valmax_loc, valbin_loc;
  double val, val_last, val1st, val2nd ;
  double valmin_sample[MXIDSURVEY], valmax_sample[MXIDSURVEY];
  float  *ptrVal_f = NULL;
  short int *ptrVal_index, *ptr_IDSURVEY ;
  bool   FORCE_ONEBIN = false ; 
  int    irow, unsort, NVAL, NBMAX, ipar, IPAR_ABG=-9 ;
  int    NROW, IDSURVEY, NONIA_INDEX ;
  int debug_malloc = INPUTS.debug_malloc ;
  char fnam[] = "get_BININFO_biasCor_abg" ;

  // ------------- BEGIN --------------

  *VAL_MIN = *VAL_MAX = *VAL_BIN = 0.0 ;

  valmin_loc = +1.0E8 ;
  valmax_loc = -1.0E8 ;
  valbin_loc =  0.0 ;

  NROW         = INFO_BIASCOR.TABLEVAR.NSN_ALL ;
  ptrVal_index = INFO_BIASCOR.TABLEVAR.SIM_TEMPLATE_INDEX;
  ptr_IDSURVEY = INFO_BIASCOR.TABLEVAR.IDSURVEY ;   
  if ( strcmp(varName,"SIM_alpha") == 0 ) { 
    ptrVal_f = INFO_BIASCOR.TABLEVAR.SIM_ALPHA ; NBMAX=MXa; 
    IPAR_ABG = IPAR_ALPHA0;
  }
  else if ( strcmp(varName,"SIM_beta") == 0 ) { 
    ptrVal_f = INFO_BIASCOR.TABLEVAR.SIM_BETA ;  NBMAX=MXb; 
    IPAR_ABG = IPAR_BETA0;
  }
  else if ( strcmp(varName,"SIM_gammaDM") == 0 ) { 
    ptrVal_f = INFO_BIASCOR.TABLEVAR.SIM_GAMMADM ; NBMAX=MXg; 
    IPAR_ABG = IPAR_GAMMA0;
  }
  else {
    sprintf(c1err,"Invalid varName = '%s' ", varName);
    sprintf(c2err,"Must be SIMalpha or SIMbeta");  
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);    
  }
  

  for(IDSURVEY=0; IDSURVEY < MXIDSURVEY; IDSURVEY++ ) {
    valmin_sample[IDSURVEY] = +1000.0 + IDSURVEY ;
    valmax_sample[IDSURVEY] = -1000.0 - IDSURVEY ;
  }


  print_debug_malloc(+1*debug_malloc, fnam);
  int  ORDER_SORT   = +1 ; // increasing order
  int *INDEX_UNSORT = (int*)malloc( NROW * sizeof(int) );
  sortFloat( NROW, ptrVal_f, ORDER_SORT, INDEX_UNSORT ) ;

  val1st = val2nd = -99999. ;
  NVAL = 0;  val_last = -99999. ;
  for ( irow=0; irow < NROW; irow++ ) {
    unsort      = INDEX_UNSORT[irow];
    val         = (double)ptrVal_f[unsort];
    NONIA_INDEX = ptrVal_index[unsort];
    IDSURVEY    = (int)ptr_IDSURVEY[unsort];

    if ( NONIA_INDEX != 0 ) { continue ; }

    if ( val > val_last ) { 
      NVAL++ ; 
      // store 1st and send value to get binsize in case of grid
      if ( NVAL == 1 ) { val1st = val2nd = val ; }
      if ( NVAL == 2 ) { val2nd = val ; }
    }
    val_last = val ;

    if ( val < valmin_sample[IDSURVEY] ) { valmin_sample[IDSURVEY]=val; }
    if ( val > valmax_sample[IDSURVEY] ) { valmax_sample[IDSURVEY]=val; }
  }

  // if there is continuous gamma distribution, force 1 bing
  if ( IPAR_ABG==IPAR_GAMMA0 && NVAL > 5 ) { FORCE_ONEBIN = true ; }

  // if user input u[#] = 0 or 3, then force 1 bin (any parameter)
  ipar = INPUTS.ipar[IPAR_ABG];
  if ( ipar==0 || ipar == 3 )  { FORCE_ONEBIN = true ; }

  // implement FORCE_ONEBIN
  if ( FORCE_ONEBIN ) { NVAL = 1; val2nd = val_last; }

  // if floated param, add error check on number bins
  if ( NVAL > NBMAX && ipar > 0 ) {
    sprintf(c1err,"%d %s values exceeds bound of %d",
	    NVAL, varName, NBMAX);
    sprintf(c2err,"Check biasCor sample.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);   
  }

  // ---------------------------
  if ( NVAL < 3 ) { 
    valbin_loc = val2nd - val1st ;
    valmin_loc = val1st   - 0.5*valbin_loc ;
    valmax_loc = val_last + 0.5*valbin_loc ;
      
    if ( FORCE_ONEBIN ) { valbin_loc = valmax_loc - valmin_loc; }

    // check that GRID min & max is the same for each IDSAMPLE
    if ( !FORCE_ONEBIN ) 
      { check_abg_minmax_biasCor(varName,valmin_sample,valmax_sample); }

  }
  else {
    sprintf(c1err,"Invalid NVAL=%d for %s", NVAL, varName);
    sprintf(c2err,"val(1st,2nd) = %f, %f", val1st, val2nd);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);   
  }

  /* xxxx
  printf(" xxx ------------------------------------------ \n");
  printf(" xxx %s: Found %d distinct %s values \n",
	 fnam, NVAL, varName  );
  printf(" xxx %s val[min,max,bin]_loc = %.4f to %.4f, bin=%.4f\n",
	 varName, valmin_loc, valmax_loc, valbin_loc );
  printf(" xxx va1st=%.3f  val2nd=%.3f  val_last=%.3f\n", 
	 val1st, val2nd, val_last );
  printf(" xxx %s: IPAR_ABG=%d  FORCE_ONEBIN = %d \n", 
	 fnam, IPAR_ABG, FORCE_ONEBIN);
  fflush(stdout);
  xxxxxx */

  print_debug_malloc(-1*debug_malloc,fnam);
  free(INDEX_UNSORT); // free memory
  
  // --------------------------
  // load function args
  *VAL_MIN = valmin_loc ;
  *VAL_MAX = valmax_loc ;
  *VAL_BIN = valbin_loc ;

  return ;

} // end get_BININFO_biasCor_abg


// ================================================
void check_abg_minmax_biasCor(char *varName, double *valmin_list,
			      double *valmax_list) {

  // Created Mar 31 2020
  // If min or max is different for any IDSAMPLE, abort.
  // This enforces requirement that alpha, beta, and gamma
  // grid must be the same for each biasCor sub-sample.
  //

  int idsurvey ;
  int NERR=0;
  double valmin, valmax, valmin_ref, valmax_ref;
  char fnam[] = "check_abg_minmax_biasCor" ;
  // ----------- BEGIN ------------

  valmin_ref = -9.0 ;
  valmax_ref = -9.0 ;

  for(idsurvey=0; idsurvey < MXIDSURVEY; idsurvey++ ) {
    valmin = valmin_list[idsurvey];
    valmax = valmax_list[idsurvey];

    if ( valmax < -900.0 ) { continue; }
    if ( valmin_ref == -9.0 ) { valmin_ref = valmin; }
    if ( valmax_ref == -9.0 ) { valmax_ref = valmax; }

    if ( valmin != valmin_ref ) { NERR++ ; }
    if ( valmax != valmax_ref ) { NERR++ ; } 

  }

  if ( NERR > 0 ) {
    print_preAbort_banner(fnam);        
    printf("   IDSURVEY   SURVEY    min(%s)  max(%s) \n", varName, varName);   
    for(idsurvey=0; idsurvey < MXIDSURVEY; idsurvey++ ) {
      char *SURVEY = SURVEY_INFO.SURVEYDEF_LIST[idsurvey] ;
      valmin = valmin_list[idsurvey];
      valmax = valmax_list[idsurvey];
      if ( valmax < -900.0 ) { continue; }
      printf("     %2d %12s     %8.4f       %8.4f \n",  
	     idsurvey, SURVEY, valmin, valmax);
      fflush(stdout);
    }

    sprintf(c1err,"%d min/max errors in alpha,beta,gamma grid",	NERR);
    sprintf(c2err,"Check min & max vs. IDSAMPLE above.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);   
  }

  return ;
} // end check_abg_minmax_biasCor

// ================================================
void get_muBias(char *NAME,
		BIASCORLIST_DEF *BIASCORLIST, 
		FITPARBIAS_DEF (*FITPARBIAS_ABGRID)[MXb][MXg],
		double         (*MUCOVSCALE_ABGRID)[MXb][MXg],
		double         (*MUCOVADD_ABGRID)[MXb][MXg],
		INTERPWGT_AlphaBetaGammaDM *INTERPWGT,  
		char *callFun, 
		double *fitParBias,
		double *muBias, double *muBiasErr, 
		double *muCOVscale, double *muCOVadd, int *nevt_biascor ) { 

  
  // Created Jan 2016
  // Inputs:
  //   NAME        = name of SN (for err msg only)
  //   BIASCORLIST = z,logmass,a,b,g,mB,x1,c 
  //   FITPARBIAS  = pre-computed bias for {mB,x1,c} on grid of {a,b}
  //   INTERPWGT   = wgt at each ia,ib
  //
  // Ouptuts:
  // *fitParBias  = bias on mB,x1,c, interpolated over alpha & beta
  //  muBias      = bias on distance
  //  muBiasErr   = error on above (based on biasCor sim stats)
  //  muCOVscale  = scale bias to apply to muErr 
  //  muCOVadd    = floor to apply to muErr Aug 2 2021 Dillon
  //  nevt_biascor = number of sim-biascor events used to make correction
  //
  // Mar 31 2023: add nevt_biascor arg.
  // Oct 26 2023: 
  //  + add protection for nevt_biascor=0, and avoid division by WGTpar_SUM[ipar]=0
  //  + fix subtle bug where WGTabg is incremented for bin with no biasCor;
  //    see INPUTS.restore_bug_WGTabg to restore bug.
  //
  // Aug 29 2025: add internal LDMP flag
  // May 28 2026: if invalid BCOR events are kept and nevt_bcor_sum=0,
  //              make sure that muCOVscale=1
  //
  double alpha    = BIASCORLIST->alpha ;
  double beta     = BIASCORLIST->beta  ;
  double gammadm  = BIASCORLIST->gammadm  ;
  double z        = BIASCORLIST->z  ;
  double d        = BIASCORLIST->FITPAR[INDEX_d] ;
  double s        = BIASCORLIST->FITPAR[INDEX_s] ;
  double c        = BIASCORLIST->FITPAR[INDEX_c] ;

  double muBias_local       = 0.0 ;
  double muBiasErr_local    = 0.0 ;
  double muCOVscale_local   = 0.0 ;
  double muCOVadd_local     = 0.0 ;
  int    nevt_biascor_local = 0 ;
  int    nevt_biascor_sum   = 0 ;

  //  bool DO_COVSCALE = (INPUTS.opt_biasCor & MASK_BIASCOR_MUCOVSCALE) > 0;
  bool DO_COVADD   = (INPUTS.opt_biasCor & MASK_BIASCOR_MUCOVADD  ) > 0;

  double VAL, ERR, SQERR ;
  double WGTabg, WGTpar, WGTpar_SUM[NLCPAR+1];
  double biasVal[NLCPAR+1], biasErr[NLCPAR+1] ;
  double MUCOEF[NLCPAR+1];

  int  ILCPAR_MIN = INFO_BIASCOR.ILCPAR_MIN ;
  int  ILCPAR_MAX = INFO_BIASCOR.ILCPAR_MAX ;

  int LDMP = 0 ; // ( strcmp(NAME,"115872590") == 0 );
  int  ia, ib, ig, ipar ;

  char fnam[200];
  concat_callfun_plus_fnam(callFun, "get_muBias", fnam);

  // --------------- BEGIN ------------

  if ( LDMP ) {
    printf(" xxx -------------------------------------------- \n");
    printf(" xxx %s DUMP for CID = %s \n", fnam, NAME );
    printf(" xxx %s: z=%.3f  d=%.3f s=%.2f c=%.3f  a=%.3f b=%.3f \n",
	   fnam, z, d, s, c, alpha, beta );
    printf(" xxx %s: ia = %d/%d  ib=%d/%d  ig=%d/%d \n", fnam, 
	   INTERPWGT->ia_min, INTERPWGT->ia_max,
	   INTERPWGT->ib_min, INTERPWGT->ib_max,
	   INTERPWGT->ig_min, INTERPWGT->ig_max );
    fflush(stdout);         
  }

  for(ipar=0; ipar < NLCPAR+1; ipar++ )  { 
    biasVal[ipar] = biasErr[ipar] = 0.0 ;
    fitParBias[ipar] = 0.0 ;
    WGTpar_SUM[ipar] = 0.0 ;
  }

  MUCOEF[INDEX_d]  = +1.0 ;
  MUCOEF[INDEX_s]  = +alpha ;
  MUCOEF[INDEX_c ] = -beta ;
  MUCOEF[INDEX_mu] = +1.0 ;
 

  // interpolate bias on grid of alpha,beta,gammadm
  // The WGT at each corner was computed earlier.
  for(ia=INTERPWGT->ia_min; ia <= INTERPWGT->ia_max; ia++ ) {
    for(ib=INTERPWGT->ib_min; ib <= INTERPWGT->ib_max; ib++ ) {
      for(ig=INTERPWGT->ig_min; ig <= INTERPWGT->ig_max; ig++ ) {
      
	WGTabg = INTERPWGT->WGT[ia][ib][ig] ; // weight for this a,b,g
	if ( WGTabg < -1.0E-12 || WGTabg > 1.0000001 ) {
	  sprintf(c1err,"Undefined WGTabg=%le for CID=%s", WGTabg, NAME);
	  sprintf(c2err,"ia,ib,ig=%d,%d,%d  a,b,g=%.3f,%.2f,%.3f  z=%.3f",
		  ia, ib, ig, alpha, beta, gammadm, z );
	  errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);   
	}

	nevt_biascor_local = FITPARBIAS_ABGRID[ia][ib][ig].NEVT_BIASCOR;
	nevt_biascor_sum  += nevt_biascor_local;


	if ( LDMP ) {
	  printf(" xxx %s: ia,ib,ig=%d,%d,%d  WGTabg=%f  nevt_bcor=%d \n",
		 fnam, ia, ib, ig, WGTabg, nevt_biascor_local ) ; fflush(stdout);
	}

	if ( nevt_biascor_local == 0 ) { continue ; }

	for(ipar = ILCPAR_MIN; ipar <= ILCPAR_MAX ; ipar++ ) {
	  VAL = FITPARBIAS_ABGRID[ia][ib][ig].VAL[ipar];
	  ERR = FITPARBIAS_ABGRID[ia][ib][ig].ERR[ipar];

	  if ( VAL > 600.0 || isnan(ERR) ) {  
	    int IDSAMPLE = BIASCORLIST->idsample ;
	    print_preAbort_banner(fnam);
	    printf(" BiasCor IDSAMPLE = %d   %s\n",
		   IDSAMPLE, SAMPLE_BIASCOR[IDSAMPLE].NAME );
	    printf(" BiasCor CID      = %s \n", NAME); 
	    sprintf(c1err,"Undefined %s-bias = %.3f +- %.3f  (ipar=%d)", 
		    BIASCOR_NAME_LCFIT[ipar], VAL, ERR, ipar);
	    sprintf(c2err,"ia,ib,ig=%d,%d,%d  a,b,g=%.3f,%.2f,%.3f",
		    ia, ib, ig, alpha, beta, gammadm );
	    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);   
	  }
	  
	  WGTpar = WGTabg ;
	  WGTpar_SUM[ipar] += WGTpar;
	  biasVal[ipar] += ( WGTpar * VAL );
	  biasErr[ipar] += ( WGTpar * ERR ); 
	} // end ipar
	
	// now the COV scale (Jul 1 2016)
	VAL = MUCOVSCALE_ABGRID[ia][ib][ig] ;
	muCOVscale_local += ( WGTabg * VAL ) ;

	if ( DO_COVADD ) {
	  VAL = MUCOVADD_ABGRID[ia][ib][ig] ;
	  muCOVadd_local += ( WGTabg * VAL ) ;
	}
	
      } // end ig
    } // end ib
  } // end ia


  // May 28 2026: set valid muCOVsacle for diagnostic option 
  //        in which events with invalid BCOR are kept                          
  bool REQUIRE_VALID_BIASCOR = (INPUTS.opt_biasCor & MASK_BIASCOR_noCUT)==0;
  if ( !REQUIRE_VALID_BIASCOR && nevt_biascor_sum == 0 ) {
    muCOVscale_local = 1.0; muCOVadd_local = 0.0 ;
  }

  // - - - - - -
  // Note that sum(WGT) is already normalized to 1.000,
  // so no need to divide by SUMWGT here.

  muBias_local = SQERR = 0.0 ;
  
  for(ipar = ILCPAR_MIN; ipar <= ILCPAR_MAX ; ipar++ ) {

    if ( LDMP ) {
      printf(" xxx %s ipar=%d(%s)  biasVal=%f  WGTpar_SUM = %f \n", 
	     fnam, ipar, BIASCOR_NAME_LCFIT[ipar], biasVal[ipar], WGTpar_SUM[ipar]);

      if ( ipar == ILCPAR_MAX ) {
	printf(" xxx %s muCOV[scale,add] = %f %f   nevt_bcor_sum=%d\n",
               fnam, muCOVscale_local,  muCOVadd_local, nevt_biascor_sum);
      }

      fflush(stdout);
    }

    if( WGTpar_SUM[ipar] == 0.0 ) { continue; }

    biasVal[ipar] /= WGTpar_SUM[ipar] ;
    biasErr[ipar] /= WGTpar_SUM[ipar] ;


    fitParBias[ipar]   = biasVal[ipar] ;     //store output array
    muBias_local += ( MUCOEF[ipar] * biasVal[ipar] ) ;
    ERR           = ( MUCOEF[ipar] * biasErr[ipar] ) ;
    SQERR        += (ERR * ERR);
  } 

  // check for NaN on SQERR
  if ( isnan(SQERR) ) {
    print_preAbort_banner(fnam);
    for(ipar = ILCPAR_MIN; ipar <= ILCPAR_MAX ; ipar++ ) {
      printf("\t %2s = %.3f: bias = %.3f +- %.3f \n",
	     BIASCOR_NAME_LCFIT[ipar], BIASCORLIST->FITPAR[ipar],
	     biasVal[ipar], biasErr[ipar] );
    }    
    sprintf(c1err,"isnan(SQERR) for CID = %s", NAME);
    sprintf(c2err,"z=%.3f", z );
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);   
  }
  
  muBiasErr_local = sqrt(SQERR);

  // ---------------------------------

  if ( fabs(muBias_local) > 5.0 ) {

    print_preAbort_banner(fnam);
    printf(" xxx alpha=%f  beta=%f \n", alpha, beta);

    for(ipar = ILCPAR_MIN; ipar <= ILCPAR_MAX ; ipar++ ) {
      printf(" xxx bias(%2s) = %7.3f +- %.3f  \n"
	     ,BIASCOR_NAME_LCFIT[ipar],biasVal[ipar], biasErr[ipar]  );
    }
    sprintf(c1err,"Crazy muBias=%f for CID = %s",  muBias_local, NAME);
    sprintf(c2err,"z=%.3f  d=%.3f  s=%.3f  c=%.4f", z, d, s, c );
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);  
  }

  *muBias     = muBias_local ;
  *muBiasErr  = muBiasErr_local ;
  *muCOVscale = muCOVscale_local ;
  *muCOVadd   = muCOVadd_local ;
  *nevt_biascor = nevt_biascor_sum ;

  return ;

} // end get_muBias


// ==================================================
double get_gammadm_host(double z, double logmass, double *hostPar) {

  // return SN mag offset based on host mass;
  // Brighter in massive hosts.
  //ur
  // Inputs:
  //  z        = redshift
  //  logmass  = logmass, or whatever host property is used
  //  hostPar   [see below]
  //
  // strip off host properties into local variables
  // These are floated (or fixed) in the fit.
  //
  // Jan 18 2020:
  //  Holy crapola, just noticed bug that returned mag is
  //  fainter on bright hosts, not brighter. This bug was 
  //  canclled in fcn (chi2 function) that had wrong sign
  //  for gamma in Tripp equation.

  double gamma0      = hostPar[0]; // magSPlit at z=0
  double gamma1      = hostPar[1]; // dgamma/dz
  double logmass_cen = hostPar[2]; // Prob=0.5 at this logmass
  double logmass_tau = hostPar[3]; // tau param in transition function

  double gamma, FermiFun, arg ;
  double magoff = 0.0 ;

  //  char   fnam[] = "get_gammadm_host" ;

  // ------------ BEGIN ---------------

  if ( !INPUTS.USE_GAMMA0 ) { return(magoff); }

  gamma      = gamma0 + z*gamma1 ;
  arg        = -( logmass - logmass_cen ) / logmass_tau ;
  FermiFun   = 1.0/(1.0 + exp(arg)) ; 
  magoff     = gamma * ( 0.5 - FermiFun ) ;
  magoff -= INFO_BIASCOR.GAMMADM_OFFSET ;

  /*
  printf(" xxx xval=%.2f cen=%.1f tau=%.3f Fun=%.3f magoff=%.3f \n",
	 XVAL_GAMMA, logmass_cen, logmass_tau, FermiFun, magoff);
  debugexit(fnam); 
  */

  return(magoff);

} // end get_gammadm_host


// ==================================================
void prepare_CCprior(void) {

  // Created Jan 2016
  // If simFile is not null, then prepare CC prior for BEAMS-like
  // usage in fit likelihood.
  //
  // Jun 20 2018: abort on 1D biasCor.
  // Sep 28 2020: check option to use "same" file(s) as for biasCor
  // Feb 25 2021: for H11, set NPASS_CUTMASK_POINTER so that writing
  //              YAML file later doesn't crash.
  //
  // Jul 29 2025: major refacctor to pre-compute DMU and PROB_CCPRIOR
  //   so that fitting goes faster and we can use more sophisticated
  //   PDF-interp methods during init stage.

  int  EVENT_TYPE   = EVENT_TYPE_CCPRIOR ;
  int  NSAMPLE      = NSAMPLE_BIASCOR ;
  int  NDIM_BIASCOR = INFO_BIASCOR.NDIM ;
  int  opt_ccprior  = INPUTS.opt_ccprior ;

  int idsample, USE_CCPRIOR_H11 ;
  
  char fnam[] = "prepare_CCprior" ;

  // ------------- BEGIN -------------

  // check for H11 polynomial prior that does use sim files
  USE_CCPRIOR_H11 = INFO_CCPRIOR.USEH11;

  if ( INPUTS.nfile_CCprior == 0 ) { return; }

  if ( ( opt_ccprior & MASK_CCPRIOR_FUNDMU_LEGACY ) > 0 ) {
    //implement legacy BBC using refactored code.
    opt_ccprior = MASK_CCPRIOR_FUNDMU_GAUSS + MASK_CCPRIOR_FUNDMU_UPDATE + MASK_CCPRIOR_FUNDMU_LEGACY;

    INPUTS.nsbin_ccprior = INPUTS.ncbin_ccprior = 1;
    INPUTS.opt_ccprior = opt_ccprior ;
  }
  
  // Aug 2025: set global logicals based on opt_ccprior:
  INPUTS.DO_CCPRIOR_GAUSS   = (opt_ccprior & MASK_CCPRIOR_FUNDMU_GAUSS)  > 0 ; // Gauss prior
  INPUTS.DO_CCPRIOR_INTERP  = (opt_ccprior & MASK_CCPRIOR_FUNDMU_INTERP) > 0 ; // interp prior
  INPUTS.DO_CCPRIOR_UPDATE  = (opt_ccprior & MASK_CCPRIOR_FUNDMU_UPDATE) > 0 ; // update each fit-iter
  INPUTS.DO_CCPRIOR_LEGACY  = (opt_ccprior & MASK_CCPRIOR_FUNDMU_LEGACY) > 0 ; // legacy mode

  USE_EVENT_TYPE[EVENT_TYPE_CCPRIOR] = true;
  SNTABLE_VERSION_PHOTOMETRY[0] = 0 ; // reset list of phot versions

  if ( NDIM_BIASCOR == 1 ) {
    sprintf(c1err,"Cannot use 1D biasCor with CC likelihood.");
    sprintf(c2err,"Either remove CC term, or use 5D biasCor.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);  
  }

  if ( USE_CCPRIOR_H11 ) { 
    sprintf(BANNER,"%s: use CC mu-vs-z prior from Hlozek 2011", fnam);
    fprint_banner(FP_STDOUT,BANNER);    
    NPASS_CUTMASK_POINTER[EVENT_TYPE] = &INFO_CCPRIOR.TABLEVAR.NSN_PASSCUTS ;
    INFO_CCPRIOR.TABLEVAR.NSN_PASSCUTS = 0;
    sprintf(VERSION_PHOTOMETRY_EVENT_TYPE[EVENT_TYPE_CCPRIOR], "H11" ); //10.01.2026
    return ;
  }

  sprintf(BANNER,"%s: read simulated CC events and compute mures-prior vs. z,c,x1", fnam);
  fprint_banner(FP_STDOUT,BANNER);

  print_ccprior_options();

  // allocate memory and read simFile
  read_simFile_CCprior(); 
  print_eventStats(EVENT_TYPE,fnam); // call this before store_INFO_CCPRIOR
  store_INFO_CCPRIOR_CUTS();         // transfer TABLEVAR to sparse TABLEVAR_CUTS 

  MUZMAP_DEF   *MUZMAP             = &INFO_CCPRIOR.MUZMAP;
  TABLEVAR_DEF *TABLEVAR_CCPRIOR   = &INFO_CCPRIOR.TABLEVAR_CUTS ;
  PROB_CCPRIOR_DEF *PROB_CCPRIOR   = &INFO_CCPRIOR.PROB_CCPRIOR ;
  TABLEVAR_DEF *TABLEVAR_DATA      = &INFO_DATA.TABLEVAR ;
  PROB_CCPRIOR_DEF *PROB_DATA      = &INFO_DATA.PROB_CCPRIOR ;
  
  // - - - - 

  printf("\t %s: call refactored setup_MUMZAP*CCPRIOR functions\n", fnam); fflush(stdout);
  setup_MUZMAP_INFO_CCPRIOR(TABLEVAR_CCPRIOR, MUZMAP);
  

  double ABGM[4] = { MUZMAP->alpha, MUZMAP->beta, MUZMAP->gammadm, MUZMAP->M0 } ;
  malloc_PROB_CCprior(TABLEVAR_CCPRIOR, MUZMAP, PROB_CCPRIOR);
  load_DMU_CCprior(TABLEVAR_CCPRIOR, ABGM, PROB_CCPRIOR);
  
  bool PRINT_TABLE = true ;
  for(idsample=0; idsample < NSAMPLE; idsample++ ) {
    setup_MUZMAP_DMUPDF_CCPRIOR(idsample, TABLEVAR_CCPRIOR, MUZMAP, 
				PROB_CCPRIOR, PRINT_TABLE );
  }
  
  malloc_PROB_CCprior(TABLEVAR_DATA, MUZMAP, PROB_DATA);
  if ( !INPUTS.DO_CCPRIOR_UPDATE ) {
    // data prior is fixed during init
    load_DMU_CCprior(TABLEVAR_DATA, ABGM, PROB_DATA);
    load_PROBDMU_CCprior(TABLEVAR_DATA, MUZMAP, PROB_DATA); 
  } 

  // - - - - - - - -
  // Call dump util to call prob_CCprior_sim and print tables
  char comment[3][40] = { "", "Gaussian approx", "linear interp" } ;
  int  icomment = (INPUTS.opt_ccprior & 3);
  fprintf(FP_STDOUT,"\n");
  fprintf(FP_STDOUT,"\t\t Print PDF(DMU) in {z,c,s}-bin with max NEVT:\n");
  fprintf(FP_STDOUT,"\t\t PDF_BBC uses %s method. \n", comment[icomment] );

  for(idsample=0; idsample < NSAMPLE; idsample++ )
    { dump_DMUPDF_CCprior(idsample, INFO_CCPRIOR.I3D_NEVTMAX, &INFO_CCPRIOR.MUZMAP) ; }

  if ( INFO_CCPRIOR.I3D_FLAT >= 0 ) {
    fprintf(FP_STDOUT,"\n");
    fprintf(FP_STDOUT,"\t\t Print PDF(DMU) in {z,c,s}-bin with flat prior:\n");

    for(idsample=0; idsample < NSAMPLE; idsample++ )
      { dump_DMUPDF_CCprior(idsample, INFO_CCPRIOR.I3D_FLAT, &INFO_CCPRIOR.MUZMAP) ; }
  }

  // ----------------------------------------------
  fprintf(FP_STDOUT, "\n Finished preparing CC prior. \n");
  fflush(FP_STDOUT);
  

  return ;

} // end prepare_CCprior



// =========================================
void  read_simFile_CCprior(void) {

  // Created June 2019
  // Read simFile(s) and load INFO_CCPRIOR struct.
  //

  int  EVENT_TYPE = EVENT_TYPE_CCPRIOR ;
  int  NFILE      = INPUTS.nfile_CCprior;
  int  NEVT[MXFILE_CCPRIOR], NEVT_TOT;
  int  LEN_MALLOC, NROW, ifile, ISTART, isn, IFILETYPE, NVAR_ORIG ;
  char *simFile ;
  char fnam[] = "read_simFile_CCprior" ; (void)fnam;

  // -------------------- BEGIN --------------------

  // do quick read of each file get NEVT count for each file
  NEVT_TOT = 0 ;
  for(ifile=0; ifile < NFILE; ifile++ ) {
    simFile = INPUTS.simFile_CCprior[ifile];
    NEVT[ifile] = SNTABLE_NEVT(simFile,TABLENAME_FITRES); 
    NEVT_TOT += NEVT[ifile];
    fprintf(FP_STDOUT, "\t Found %d events in %s. \n", NEVT[ifile], simFile) ;
  }


  // malloc enough memory to read all files
  LEN_MALLOC = NEVT_TOT + 10;
  INFO_CCPRIOR.TABLEVAR.LEN_MALLOC = LEN_MALLOC ; ;
  malloc_INFO_CCPRIOR(+1, LEN_MALLOC, 0);

  CUTMASK_POINTER[EVENT_TYPE]       = &INFO_CCPRIOR.TABLEVAR.CUTMASK[0];
  IDSAMPLE_POINTER[EVENT_TYPE]      = &INFO_CCPRIOR.TABLEVAR.IDSAMPLE[0];
  NALL_CUTMASK_POINTER[EVENT_TYPE]  = &INFO_CCPRIOR.TABLEVAR.NSN_ALL;
  NPASS_CUTMASK_POINTER[EVENT_TYPE] = &INFO_CCPRIOR.TABLEVAR.NSN_PASSCUTS ;
  NREJECT_CUTMASK_POINTER[EVENT_TYPE] = &INFO_CCPRIOR.TABLEVAR.NSN_REJECT ;

  // loop again over each file and read them

  for(ifile=0; ifile < NFILE; ifile++ ) {
    simFile   = INPUTS.simFile_CCprior[ifile];

    IFILETYPE = TABLEFILE_OPEN(simFile,"read", fnam);
    NVAR_ORIG = SNTABLE_READPREP(IFILETYPE,"FITRES"); (void)NVAR_ORIG;
    ISTART = INFO_CCPRIOR.TABLEVAR.NSN_ALL;

    SNTABLE_READPREP_TABLEVAR(ifile, ISTART, NEVT[ifile], 
			      &INFO_CCPRIOR.TABLEVAR);

    NROW = SNTABLE_READ_EXEC(0);

    INFO_CCPRIOR.TABLEVAR.NSN_ALL += NROW ;

    INFO_CCPRIOR.TABLEVAR.EVENT_RANGE[ifile][0] = ISTART ;
    INFO_CCPRIOR.TABLEVAR.EVENT_RANGE[ifile][1] = ISTART + NROW - 1;
    sprintf(INFO_CCPRIOR.TABLEVAR.INPUT_FILE[ifile],"%s", simFile);
    store_input_varnames(ifile, &INFO_CCPRIOR.TABLEVAR) ;
  }


  sprintf(VERSION_PHOTOMETRY_EVENT_TYPE[EVENT_TYPE_CCPRIOR],"%s",
	  SNTABLE_VERSION_PHOTOMETRY);
  
  for(isn=0; isn < INFO_CCPRIOR.TABLEVAR.NSN_ALL; isn++ )  { 
    compute_more_TABLEVAR(isn, &INFO_CCPRIOR.TABLEVAR ); 
    compute_CUTMASK(isn, &INFO_CCPRIOR.TABLEVAR ); 
  }


  return ;

} // end  read_simFile_CCprior


// ===================================================
void store_INFO_CCPRIOR_CUTS(void) {


  // Created Jan 2016
  // 
  // Apply cuts to CCPRIOR sample, then copy CC-subset
  // to separate structures so that large (ALL) arrays 
  // can be de-alloated.
  //
  // Aug 29 2025: fix index bug for using INFO_CCPRIOR.TABLEVAR.name
  // Aug 20 2025: for DOCOR_MU, loop over NLCPAR+1 instead of NLCLPAR to catch mu for BS21 mubias

  //  bool ISMODEL_BAYESN = INPUTS.ISMODEL_LCFIT_BAYESN;
  //  bool ISMODEL_SALT2  = INPUTS.ISMODEL_LCFIT_SALT2;
  int  NSN_ALL      = INFO_CCPRIOR.TABLEVAR.NSN_ALL ;
  int  NSN_PASS     = INFO_CCPRIOR.TABLEVAR.NSN_PASSCUTS ;
  int  EVENT_TYPE   = INFO_CCPRIOR.TABLEVAR.EVENT_TYPE ;
  int  NBINa        = INFO_BIASCOR.BININFO_SIM_ALPHA.nbin ;
  int  NBINb        = INFO_BIASCOR.BININFO_SIM_BETA.nbin ;
  int  NBINg        = INFO_BIASCOR.BININFO_SIM_GAMMADM.nbin ;

  bool DOCOR_MU          = ( INPUTS.opt_biasCor & MASK_BIASCOR_MU ) ;
  int  NFITPAR_LOCAL     = NLCPAR;  
  if ( DOCOR_MU && !INPUTS.restore_des5yr ) { NFITPAR_LOCAL+=1; }

  int LDMP ;
  int  isn, icc, ia, ib, ig, ipar, cutmask;
  char *name ;
  char fnam[] = "store_INFO_CCPRIOR_CUTS" ;

  // ------------- BEGIN -------------

  fprintf(FP_STDOUT, "  %s: %d(ALL) -> %d(CUTS) \n", fnam, NSN_ALL, NSN_PASS);
  fflush(FP_STDOUT);

  // allocate memory to hold events with cuts
  malloc_INFO_CCPRIOR(+1, 0, NSN_PASS);

  INFO_CCPRIOR.TABLEVAR_CUTS.NSN_ALL      = NSN_PASS ;
  INFO_CCPRIOR.TABLEVAR_CUTS.NSN_PASSCUTS = NSN_PASS ;
  INFO_CCPRIOR.TABLEVAR_CUTS.EVENT_TYPE   = EVENT_TYPE ;

  // count number of true CC with cuts
  icc=0;
  for(isn=0; isn < NSN_ALL; isn++ ) {

    cutmask  = INFO_CCPRIOR.TABLEVAR.CUTMASK[isn];
    if ( cutmask ) { continue; }

    name = INFO_CCPRIOR.TABLEVAR.name[isn];
    sprintf(INFO_CCPRIOR.TABLEVAR_CUTS.name[icc],"%s", name);

    INFO_CCPRIOR.TABLEVAR_CUTS.zhd[icc] = 
      INFO_CCPRIOR.TABLEVAR.zhd[isn];

    for(ipar=0; ipar < NFITPAR_LOCAL; ipar++ ) { 
      INFO_CCPRIOR.TABLEVAR_CUTS.fitpar[ipar][icc] = 
	INFO_CCPRIOR.TABLEVAR.fitpar[ipar][isn];
    }

    INFO_CCPRIOR.TABLEVAR_CUTS.SIM_TEMPLATE_INDEX[icc]  = 
      INFO_CCPRIOR.TABLEVAR.SIM_TEMPLATE_INDEX[isn];

    INFO_CCPRIOR.TABLEVAR_CUTS.IDSURVEY[icc] = 
      INFO_CCPRIOR.TABLEVAR.IDSURVEY[isn];

    INFO_CCPRIOR.TABLEVAR_CUTS.IDSAMPLE[icc] = 
      INFO_CCPRIOR.TABLEVAR.IDSAMPLE[isn];

    LDMP = 0 ; // ( strcmp(name,"115872590") == 0 ) ;
    if ( LDMP ) {
      printf(" xxx %s: CID=%s  isn=%d  icc=%d  z=%.3f  mB/x1/c/mu = %.3f/%.3f/%.3f/%.3f \n",
	     fnam, name, isn, icc,  
	     INFO_CCPRIOR.TABLEVAR.zhd[isn],
	     INFO_CCPRIOR.TABLEVAR.fitpar[0][isn] , 
	     INFO_CCPRIOR.TABLEVAR.fitpar[1][isn] ,
	     INFO_CCPRIOR.TABLEVAR.fitpar[2][isn] ,
	     INFO_CCPRIOR.TABLEVAR.fitpar[3][isn]   ) ;
      fflush(stdout);
    }


    sprintf(INFO_CCPRIOR.TABLEVAR_CUTS.field[icc], "%s", INFO_CCPRIOR.TABLEVAR.field[isn]);

    for(ia = 0; ia < NBINa; ia++ ) {
      for(ib = 0; ib < NBINb; ib++ ) {
	for(ig = 0; ig < NBINg; ig++ ) {
	  for(ipar=0; ipar < NFITPAR_LOCAL; ipar++ ) { 

	    INFO_CCPRIOR.FITPARBIAS_ALPHABETA_CUTS[icc][ia][ib][ig].VAL[ipar] =
	      INFO_CCPRIOR.FITPARBIAS_ALPHABETA[isn][ia][ib][ig].VAL[ipar] ;
	    
	    INFO_CCPRIOR.FITPARBIAS_ALPHABETA_CUTS[icc][ia][ib][ig].ERR[ipar] =
	      INFO_CCPRIOR.FITPARBIAS_ALPHABETA[isn][ia][ib][ig].ERR[ipar] ;

	    INFO_CCPRIOR.FITPARBIAS_ALPHABETA_CUTS[icc][ia][ib][ig].RMS[ipar] =
	      INFO_CCPRIOR.FITPARBIAS_ALPHABETA[isn][ia][ib][ig].RMS[ipar] ;

	    // xxxxxxxxxxx
	    if ( LDMP ) {
	      printf(" xxx %s: ia,ib,ig=%d,%d,%d  ipar=%d  VAL=%f \n",
		     fnam, ia, ib, ig, ipar, INFO_CCPRIOR.FITPARBIAS_ALPHABETA[isn][ia][ib][ig].VAL[ipar] );
	      fflush(stdout);
	    } // xxxxxxxx

	  } //end ipar
	  
	  if ( !INPUTS.restore_des5yr ) {
	    INFO_CCPRIOR.FITPARBIAS_ALPHABETA_CUTS[icc][ia][ib][ig].NEVT_BIASCOR =
	      INFO_CCPRIOR.FITPARBIAS_ALPHABETA[isn][ia][ib][ig].NEVT_BIASCOR ; // Aug 29 2025
	  }

	} // end ig
      } // end ib
    }  // end ia
    
    icc++ ;
  }    // end isn loop over all events
  
  
  // free ALL memory
  fprintf(FP_STDOUT, "  %s: free memory for ALL \n", fnam); 
  fflush(FP_STDOUT);
  malloc_INFO_CCPRIOR(-1,INFO_CCPRIOR.TABLEVAR.LEN_MALLOC,0);

  return ;
  
} // end store_INFO_CCPRIOR_CUTS


// =================================================
void setup_MUZMAP_INFO_CCPRIOR(TABLEVAR_DEF *TABLEVAR, MUZMAP_DEF *MUZMAP ) {

  // Created Jul 29 2025
  // Load MUZMAP_INFO need later to determine PROB(DMU).


  bool ISMODEL_BAYESN = INPUTS.ISMODEL_LCFIT_BAYESN;
  bool ISMODEL_SALT2  = INPUTS.ISMODEL_LCFIT_SALT2;

  BININFO_DEF *ZBIN   = &MUZMAP->ZBIN ;
  BININFO_DEF *CBIN   = &MUZMAP->CBIN ;
  BININFO_DEF *SBIN   = &MUZMAP->SBIN ;
  BININFO_DEF *DMUBIN = &MUZMAP->DMUBIN ;

  double z; 
  int  icc, iz, ic, is, j, i3d, i3list[3] ;
  char MSGERR[100],  string_ab_source[40];
  char fnam[] = "setup_MUZMAP_INFO_CCPRIOR" ;

  // ------------- BEGIN -------------

  fprintf(FP_STDOUT,"\n  %s: prepare MUZMAP info\n", fnam); fflush(FP_STDOUT);

  // - - - - - -
  setup_BININFO_CCPRIOR(VARNAME_zHD, ZBIN);
  setup_BININFO_CCPRIOR(VARNAME_dmu, DMUBIN);


  if ( ISMODEL_SALT2 ) {
    setup_BININFO_CCPRIOR(VARNAME_SALT2_c,  CBIN);
    setup_BININFO_CCPRIOR(VARNAME_SALT2_x1, SBIN);
  }
  else if ( ISMODEL_BAYESN ) {
    setup_BININFO_CCPRIOR(VARNAME_BAYESN_AV,    CBIN);
    setup_BININFO_CCPRIOR(VARNAME_BAYESN_theta, SBIN);
  }

  int NZBIN = ZBIN->nbin;
  int NCBIN = CBIN->nbin;
  int NSBIN = SBIN->nbin;

  // diagnostic; count and print nevt per redshift bin
  for(icc=0; icc < TABLEVAR->NSN_ALL; icc++ ) {
    z = TABLEVAR->zhd[icc];
    sprintf(MSGERR,"%s: z=%f", fnam, z);
    iz = IBINFUN(z, ZBIN, 1, MSGERR );
    ZBIN->n_perbin[iz]++ ;
  }

  fprintf(FP_STDOUT, "\n\t   iz  zmin   zmax     N(NONIA) \n" );
  for(iz=0; iz < ZBIN->nbin; iz++ ) {
    fprintf(FP_STDOUT, "\t  %3d  %.3f  %.3f  %5d  \n",
	   iz, ZBIN->lo[iz], ZBIN->hi[iz], ZBIN->n_perbin[iz] );
  }

  fflush(FP_STDOUT);

  // - - - - - -
  // Init 1D index to represent 3D {z,c,s} indices
  MUZMAP->IDMAP3D = 20;
  MUZMAP->NBIN3D  = NZBIN * NCBIN * NSBIN ;
  if (MUZMAP->NBIN3D >= MX3DMAP_CCPRIOR){
    sprintf(c1err,"NBIN3D = %d exceeds bound of %d ", MUZMAP->NBIN3D, MX3DMAP_CCPRIOR);
    sprintf(c2err,"NBIN[z,c,s] = %d, %d, %d", NZBIN, NCBIN, NSBIN );
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }
  MUZMAP->NBIN_PER_VAR[0]  = NZBIN;
  MUZMAP->NBIN_PER_VAR[1]  = NCBIN;
  MUZMAP->NBIN_PER_VAR[2]  = NSBIN;
  init_1DINDEX(MUZMAP->IDMAP3D, 3, MUZMAP->NBIN_PER_VAR);
  
  // construct inverse i3d -> iz, ic, is
  for(iz=0; iz < NZBIN; iz++ ) {
    for(ic=0; ic < NCBIN; ic++ ) {
      for(is=0; is < NSBIN; is++ ) {
	i3list[0] = iz;	  i3list[1] = ic;    i3list[2] = is;
	i3d = get_1DINDEX(MUZMAP->IDMAP3D, 3, i3list);
	MUZMAP->IZ3D[i3d] = iz;
	MUZMAP->IC3D[i3d] = ic;
	MUZMAP->IS3D[i3d] = is;
      }
    }
  }

  // - - - - -


  for ( j=0; j < 4; j++ ) { 
    MUZMAP->cosPar[j] = INPUTS.COSPAR_UNBLIND[j] ;  
  }

  // setup alpha, beta stuff; default is user input p1 & p2
  sprintf(string_ab_source, "bbc-input p1 and p2");
  MUZMAP->alpha   = INPUTS.parval[IPAR_ALPHA0] ;
  MUZMAP->beta    = INPUTS.parval[IPAR_BETA0] ;
  MUZMAP->gammadm = 0.0  ;
  MUZMAP->M0      = M0_DEFAULT ;
  
  // if there is a biasCor map, set alpha,beta to the average
  // since that should be a better estimate in case user input
  // starts alpha,beta way off.
  bool USE_BIASCOR = (INFO_BIASCOR.TABLEVAR.NSN_ALL > 0) ;
  BININFO_DEF *BININFO_SIM_ALPHA = &INFO_BIASCOR.BININFO_SIM_ALPHA;
  BININFO_DEF *BININFO_SIM_BETA  = &INFO_BIASCOR.BININFO_SIM_BETA ;
  int NBINa, NBINb, ia, ib ;
  double SUMa=0.0, SUMb=0.0 ;

  if ( USE_BIASCOR  ) {  
    NBINa   = (*BININFO_SIM_ALPHA).nbin ;
    NBINb   = (*BININFO_SIM_BETA).nbin ;

    for(ia=0; ia<NBINa; ia++ )
      { SUMa += (*BININFO_SIM_ALPHA).avg[ia]; }
    for(ib=0; ib<NBINb; ib++ )
      { SUMb += (*BININFO_SIM_BETA).avg[ib]; } 

    if ( NBINa>0  && NBINb>0 ) {
      sprintf(string_ab_source,"biascor");
      MUZMAP->alpha = SUMa / (double)NBINa ;
      MUZMAP->beta  = SUMb / (double)NBINb ;
    }
  }

  // - - - - - - - - - 
  fprintf(FP_STDOUT,"\t a=%.3f  b=%.3f from %s;  M0=%.3f \n", 
	  MUZMAP->alpha, MUZMAP->beta, string_ab_source, MUZMAP->M0 );
  fprintf(FP_STDOUT,"\t OL, Ok, w0, wa = %.3f, %.3f, %.3f, %.3f \n",
	  MUZMAP->cosPar[0], MUZMAP->cosPar[1], MUZMAP->cosPar[2], MUZMAP->cosPar[3] );
  fflush(FP_STDOUT);

  return ;

} // end setup_MUZMAP_INFO_CCPRIOR


void setup_BININFO_CCPRIOR(char *VARNAME, BININFO_DEF *BININFO) {

  // For input *VARNAME, define bins used for CC prior.

  int nbin=0 ;
  double xbin=0.0, xmin=-9.0, xmax=-9.0; // generic variables for any VARNAME
  char fnam[] = "setup_BININFO_CCPRIOR" ;  

  // ----------- BEGIN -----------

  if ( strcmp(VARNAME,VARNAME_zHD) == 0 ) {

    double zrange        = INPUTS.zmax - INPUTS.zmin ;
    if ( INPUTS.nzbin_ccprior > 0 ) {  
      nbin = INPUTS.nzbin_ccprior ;  
    }
    else {
      double DZBIN_CCPRIOR = 0.10 ;  // fragile alert for hard-wired z-bin size
      double d_nbz         = zrange/DZBIN_CCPRIOR ;
      nbin                 = (int)d_nbz;
      if ( d_nbz > (double)nbin ) { nbin++ ; }
      INPUTS.nzbin_ccprior = nbin;
    }
    xbin = zrange/(double)nbin ;
    xmin = INPUTS.zmin ;
    xmax = INPUTS.zmax ;
  }
  else if ( strcmp(VARNAME,VARNAME_dmu) == 0 ) {

    double DMUMIN_CCPRIOR = -3.0;  // add buffer bin to allow for interp
    double DMUMAX_CCPRIOR = +4.0;  // add buffer bin to allow for interp
    double DMUBIN_CCPRIOR = INPUTS.dmubin_ccprior ;

    xmin = DMUMIN_CCPRIOR ;
    xmax = DMUMAX_CCPRIOR ;
    xbin = DMUBIN_CCPRIOR ;
    nbin = (int)( (xmax-xmin+1.0e-8) / xbin) ;
  }
  else if ( strcmp(VARNAME,VARNAME_SALT2_c) == 0 ) {
    xmin = INPUTS.cmin ;
    xmax = INPUTS.cmax ;
    nbin = INPUTS.ncbin_ccprior ;  
    xbin = (xmax-xmin) / (double)nbin ;
  }
  else if ( strcmp(VARNAME,VARNAME_SALT2_x1) == 0 ) {
    xmin = INPUTS.x1min ;
    xmax = INPUTS.x1max ;
    nbin = INPUTS.nsbin_ccprior ;      
    xbin = (xmax-xmin) / (double)nbin ;
  }
  else if ( strcmp(VARNAME,VARNAME_BAYESN_AV) == 0 ) {
    xmin = INPUTS.avmin ;
    xmax = INPUTS.avmax ;
    nbin = INPUTS.ncbin_ccprior ;  // re-use generic ncbin for number of color bins
    xbin = (xmax-xmin) / (double)nbin ;
  }
  else if ( strcmp(VARNAME,VARNAME_BAYESN_theta) == 0 ) {
    xmin = INPUTS.thetamin;
    xmax = INPUTS.thetamax;
    nbin = INPUTS.nsbin_ccprior ;  // re-use generic nsbin for number of stretch bins
    xbin = (xmax-xmin) / (double)nbin ;
  }
  else {
    sprintf(c1err,"Invalid VARNAME = %s", VARNAME);
    sprintf(c2err,"Valid VARNAMES are %s  %s  %s  %s  %s ",
	    VARNAME_zHD, VARNAME_SALT2_c, VARNAME_SALT2_x1, 
	    VARNAME_BAYESN_AV, VARNAME_BAYESN_theta);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);  
  }

  // make uniform z-grid, although a non-uniform grid is allowed.
  int ibin  = 0;
  double x0 = xmin ;
  double x1 = xmax - xbin + 1.0E-5*(xmax-xmin);
  double x, lo, hi;

  sprintf( BININFO->varName,"%s(CCprior)", VARNAME );

  for ( x=x0; x < x1; x +=xbin ) {
    lo = x;
    hi = x + xbin;
    BININFO->lo[ibin]  = lo ;
    BININFO->hi[ibin]  = hi ;
    BININFO->avg[ibin] = 0.5*(lo+hi);
    BININFO->n_perbin[ibin] = 0 ;
    ibin++ ;  
  }
  BININFO->nbin    = ibin;
  BININFO->binSize = xbin;

  nbin = BININFO->nbin ;
  fprintf(FP_STDOUT, "  %-14.14s has %2d bins from %6.3f to %6.3f (binsize=%.4f)\n", 
	  BININFO->varName, BININFO->nbin, BININFO->lo[0],  BININFO->hi[nbin-1],
	  BININFO->binSize);
  fflush(FP_STDOUT);

  return;

} // end setup_BININFO_CCPRIOR




void setup_MUZMAP_DMUPDF_CCPRIOR(int IDSAMPLE, TABLEVAR_DEF *TABLEVAR, MUZMAP_DEF *MUZMAP, 
				 PROB_CCPRIOR_DEF *PROB, bool PRINT_TABLE ) {

  // Created Jul 29 2025
  // Compute DMUPDF in each redshift bin for input IDSAMPLE. 
  // TABLEVAR is for SIM CC events.
  // Use precomputed PROB(DMU) un *PROB input.
  //
  // Input structures MUZMAP and PROB are updated.
  //
  // Nov 2026: do not divide prob /= DMUBIN

  int NBIN3D          = MUZMAP->NBIN3D;
  int NMUBIN  	      = MUZMAP->DMUBIN.nbin;
  int NSN_ALL         = TABLEVAR->NSN_ALL;
  // xxx mark   int EVENT_TYPE      = TABLEVAR->EVENT_TYPE ;
  int MINEVT_PER_CELL = 5; // switch to user input?
 
  int imu, iz, ic, is, icc, i3d, idsample ;
  int NCC[MX3DMAP_CCPRIOR][MAXMUBIN], NCC_SUM[MX3DMAP_CCPRIOR]; 
  double SUM_DMU[MX3DMAP_CCPRIOR], SUMSQ_DMU[MX3DMAP_CCPRIOR];
  double z, c, s, dmu, mubias ;
  double XMU, XCC, XCC_SUM, DMUBIN ;
  char *name, *field ;

  // define diagnostic CCprior output if user requests it and PRINT_TABLE=true
  bool WRITE_CCPRIOR = ( INPUTS.write_ccprior > 0 && PRINT_TABLE ); 
  FILE *fcc;
  char outfile_cc[MXPATHLEN];
  char fnam[] = "setup_MUZMAP_DMUPDF_CCPRIOR" ;
    
  // ----------------- BEGIN ---------------

  if ( INFO_CCPRIOR.USEH11 ) { return ; }

  // number of DMU bins to make PDF
  XMU    = (double)NMUBIN ;
  DMUBIN = MUZMAP->DMUBIN.hi[0] - MUZMAP->DMUBIN.lo[0];  // assumes uniform bin size
  
  // init default PDF to flat in case there are not enough CC sim stats  
  for(i3d=0; i3d < NBIN3D; i3d++ ) {
    NCC_SUM[i3d]   = 0 ;
    SUM_DMU[i3d]   = 0.0 ;
    SUMSQ_DMU[i3d] = 0.0 ;

    MUZMAP->NCC3D[IDSAMPLE][i3d]  = 0;
    MUZMAP->DMUAVG[IDSAMPLE][i3d] = 0.0 ;
    MUZMAP->DMURMS[IDSAMPLE][i3d] = 9999.0 ;    // --> flat distribution
    MUZMAP->ISPRIOR_FLAT[IDSAMPLE][i3d] = true; // default = flat prior

    for(imu=0; imu < NMUBIN; imu++ ) { 
      NCC[i3d][imu] = 0 ;
      MUZMAP->NDMUPDF[IDSAMPLE][i3d][imu] = 0 ;
      // xxx mark delete MUZMAP->DMUPDF[IDSAMPLE][i3d][imu]  = (1.0/XMU) / DMUBIN ;
      MUZMAP->DMUPDF[IDSAMPLE][i3d][imu]  = (1.0/XMU)  ; // init to flat prior
    }
  }
  
   

  // Oct 26 2023: bail if there is nothing here to process
  //  (e.g.., spec-confirmed subset)
  if ( SAMPLE_BIASCOR[IDSAMPLE].NSN[EVENT_TYPE_CCPRIOR] == 0 ) { return; }

  bool DO_INTEGRAL_CHECK = false;  // internal diagnostic
  double *INTEGRAL_CHECK;
  if ( DO_INTEGRAL_CHECK ) {
    INTEGRAL_CHECK = (double* ) malloc ( NBIN3D * sizeof(double) ) ;
    for(i3d=0; i3d < NBIN3D; i3d++ ) { INTEGRAL_CHECK[i3d] = 0.0 ; }
  }

  // if value is outside grid range,
  // ABORT_IBINFUN =  0 -> return -9;  1 = Abort; 2=shift to edge of bin 
  int ABORT_IBINFUN = 0 ;  // 2 -> 0 Sep 11 2025
  for(icc=0; icc < NSN_ALL ; icc++ ) {  

    // require correct IDSAMPLE to continue
    idsample = TABLEVAR->IDSAMPLE[icc] ;
    name     = TABLEVAR->name[icc];
    if( idsample != IDSAMPLE ) { continue ; }

    i3d        = PROB->I3D[icc] ;
    dmu        = PROB->DMU[icc] ; // already computed in load_DMU_CCprior
    mubias     = PROB->MUBIAS[icc];
    imu        = IBINFUN(dmu, &MUZMAP->DMUBIN, ABORT_IBINFUN, fnam);

    
    PROB->IMU[icc] = imu; 

    if ( imu >= 0 && imu < NMUBIN ) {
      NCC_SUM[i3d]++ ;
      NCC[i3d][imu]++ ;
      // increment sums for AVG & RMS in each 3D cell
      SUM_DMU[i3d]   += dmu ;
      SUMSQ_DMU[i3d] += (dmu*dmu) ; 
    }
  

    int  LDMP_MUBIAS = 0; // strcmp(name,"105524485")==0  ;  
    if ( LDMP_MUBIAS ) {
      z  = TABLEVAR->zhd[icc];
      printf(" xxx ------------------------------------------- \n");
      printf(" xxx %s: dump for CID = %s  NCALL_FCN=%d\n", fnam, name, FITRESULT.NCALL_FCN);
      printf(" xxx %s: i3d=%d  imu=%d \n", fnam, i3d, imu );
      printf(" xxx %s: z=%.3f, a, b, g = %.3f %.3f %.3f \n", 
	     fnam, z, MUZMAP->alpha, MUZMAP->beta, MUZMAP->gammadm);      
      printf(" xxx %s: mubias=%.3f  dmu=%.3f \n", fnam, mubias, dmu);
      fflush(stdout);
      //debugexit(fnam) ;                                                                                 
    }

  
  } // end icc loop


  // Normalize each DMU distribution to get PDF in each class,i3d bin.
  // If the stats are too low then leave flat/default PDF.
  double S1TMP, S2TMP, AVG, STD, P ; 
  int NTMP, NTMP_MAX = 0 ;  
  INFO_CCPRIOR.I3D_NEVTMAX = INFO_CCPRIOR.I3D_FLAT = -9;

  for(i3d=0; i3d < NBIN3D; i3d++ ) {

    if ( NCC_SUM[i3d] > MINEVT_PER_CELL ) {
      NTMP    = NCC_SUM[i3d] ;
      XCC_SUM = (double)NTMP;

      if ( NTMP > NTMP_MAX ) { NTMP_MAX = NTMP; INFO_CCPRIOR.I3D_NEVTMAX = i3d; }

      // mean and rms
      S1TMP = SUM_DMU[i3d];
      S2TMP = SUMSQ_DMU[i3d];

      AVG   = S1TMP/XCC_SUM ;
      STD   = STD_from_SUMS(NTMP, S1TMP, S2TMP);

      MUZMAP->DMUAVG[IDSAMPLE][i3d] = AVG ;
      MUZMAP->DMURMS[IDSAMPLE][i3d] = STD ;
      MUZMAP->ISPRIOR_FLAT[IDSAMPLE][i3d] = false; 

      // prob in each bin
      for(imu=0; imu < NMUBIN; imu++ ) { 
	XCC = (double)NCC[i3d][imu];
	// xxx mark delete   = ( XCC / XCC_SUM ) / DMUBIN ;
	P   = ( XCC / XCC_SUM ) ;
	MUZMAP->DMUPDF[IDSAMPLE][i3d][imu]  = P ;
	MUZMAP->NDMUPDF[IDSAMPLE][i3d][imu] = NCC[i3d][imu];
	MUZMAP->NCC3D[IDSAMPLE][i3d]       += NCC[i3d][imu];
	if ( DO_INTEGRAL_CHECK ) { INTEGRAL_CHECK[i3d] += (P * DMUBIN); }

      }

    }  // end MINEVT_PER_CELL check
    else {
      if ( INFO_CCPRIOR.I3D_FLAT < 0 ) { INFO_CCPRIOR.I3D_FLAT = i3d; }
    }
  }   // and iz loop
 

  // - - - -
  /* Need to fix it later to work with 3D
  if ( PRINT_TABLE ) {
    double zmin, zmax ;     
    NZBIN  = MUZMAP->ZBIN.nbin ;
    for(iz=0; iz < NZBIN; iz++ ) {
      zmin = MUZMAP->ZBIN.lo[iz];
      zmax = MUZMAP->ZBIN.hi[iz];
      NTMP = NCC_SUM[iz] ;
      AVG  = MUZMAP->DMUAVG[IDSAMPLE][iz];
      STD  = MUZMAP->DMURMS[IDSAMPLE][iz];
      fprintf(FP_STDOUT,"\t  %3d  %5d   %5.3f %5.3f  %6d    %6.3f  %8.3f\n",
	      IDSAMPLE, iz, zmin, zmax, NTMP, AVG, STD ); fflush(FP_STDOUT);
    }
    fflush(FP_STDOUT);
  } // end print_table
  xxxxxxxxx */

  // - - - - - - - - 
  // diagnostic: write all CCprior events to FITRES file and include PDF_TRUE and PDF_BBC
  if ( WRITE_CCPRIOR ) {
    sprintf(outfile_cc,"%s_CCPRIOR.FITRES", INPUTS.PREFIX);
    if ( INPUTS.write_ccprior_status == 0 ) { 	
      fcc = fopen(outfile_cc, "wt"); 
      check_file_pointer(fcc, outfile_cc, "wt", fnam);

      fprintf(fcc, "#  CCprior events passing BBC cuts.\n");
      fprintf(fcc, "#  Colummn definitions:.\n");
      fprintf(fcc, "#    DMU         : mu - mumodel - mubias(Ia)\n");
      fprintf(fcc, "#    MUBIAS      : bias correctdion applied to DMU\n");
      fprintf(fcc, "#    NBIN(z,c,s) : %d, %d, %d    (%d total 3D bins)\n", 
	      MUZMAP->ZBIN.nbin, MUZMAP->CBIN.nbin, MUZMAP->SBIN.nbin, MUZMAP->NBIN3D);
      fprintf(fcc, "#    IZ, IC, IS  : 1D index for redshift, color, stretch \n");
      fprintf(fcc, "#    I3D         : z,c,s  1D-index from 0 to %d \n", MUZMAP->NBIN3D-1);
      fprintf(fcc, "#    PDF_TRUE    : Exact binned PDF(DMU) evaluated numerically.\n");
      fprintf(fcc, "#    PDF_[GAUSS,INTERP] is for opt_ccprior = [1,2]\n");
      fprintf(fcc, "#  \n");
      fprintf(fcc, "\nVARNAMES: CID  IDSAMPLE  IDSURVEY  FIELD  I3D IZ IC IS IMU  "
	      "zHD c x1  DMU MUBIAS PDF_TRUE PDF_GAUSS  PDF_INTERP\n");
      fflush(fcc);
      INPUTS.write_ccprior_status++ ; // opened
    }
    else {
      fcc = fopen(outfile_cc,"at"); 
      check_file_pointer(fcc, outfile_cc, "at", fnam);
    }

    double PDF_TRUE, PDF_GAUSS, PDF_INTERP;
    for(icc=0; icc < NSN_ALL ; icc++ ) {  
      if( TABLEVAR->IDSAMPLE[icc] != IDSAMPLE ) { continue ; }

      name  = TABLEVAR->name[icc] ;
      field = TABLEVAR->field[icc] ;
      z     = TABLEVAR->zhd[icc] ;     
      c     = TABLEVAR->fitpar[INDEX_c][icc] ;     
      s     = TABLEVAR->fitpar[INDEX_s][icc] ; 
      i3d   = PROB->I3D[icc];  
      iz    = PROB->IZ[icc];
      ic    = PROB->IC[icc];
      is    = PROB->IS[icc];
      imu   = PROB->IMU[icc];
      dmu   = PROB->DMU[icc];
      mubias = PROB->MUBIAS[icc];

      PDF_TRUE     = MUZMAP->DMUPDF[IDSAMPLE][i3d][imu] ;

      PDF_GAUSS    = prob_CCprior_sim(IDSAMPLE, MUZMAP, i3d, z, dmu, 0, fnam );
      PDF_INTERP   = prob_CCprior_sim(IDSAMPLE, MUZMAP, i3d, z, dmu, 0, fnam );

      fprintf(fcc,"SN: %12s %2d %3d  "          // CID IDSAMPLE IDSURVEY 
	      "%8s  %2d %2d %2d %2d %2d  "      // FIELD, i3d, iz, ic, is, imu
	      "%5.3f %6.3f %5.2f  "             // zHD c x1
	      "%6.3f  %6.3f  "                  // DMU MUBIAS
	      "%5.3f  %5.3f  %5.3f \n",          // PDF_[TRUE,GAUSS,INTERP]
	      name, IDSAMPLE, TABLEVAR->IDSURVEY[icc],
	      field, i3d, iz, ic, is, imu,
	      z, c, s, 
	      dmu, mubias,
	      PDF_TRUE, PDF_GAUSS, PDF_INTERP );
      fflush(fcc);
    }
    
    fclose(fcc);
  } // end WRITE_CCPRIOR
  if ( DO_INTEGRAL_CHECK ) {  free(INTEGRAL_CHECK); }

  return ;
  


} // end setup_MUZMAP_DMUPDF_CCPRIOR



void load_DMU_CCprior(TABLEVAR_DEF *TABLEVAR, double *ABGM, PROB_CCPRIOR_DEF *PROB_CCPRIOR) {

  // Created July 29 2025
  // Loop over events in TABLEVAR, compute bias-corrected residual (mu - mumodel - mubias),
  // and store results in PROB_CCPRIOR. 
  // Hopefully this works for BayeSN, but needs explicit testing.
  //
  // Inputs:
  //   TABLEVAR  : contents of FITRES file read earlier
  //   ABGM      : [0,1,2,3] = a, b, gDM, M0 for SALT2; no meaning for BAYESN
  //  
  // Output:
  //   PROB_CCPRIOR:  struct to be malloced and filled.
  //
  // 9.11.2025: change ABG[3] -> ABGM[4] ; pass M0 as last element
  //

  bool ISMODEL_BAYESN = INPUTS.ISMODEL_LCFIT_BAYESN;
  bool ISMODEL_SALT2  = INPUTS.ISMODEL_LCFIT_SALT2;
  bool USE_BIASCOR    = ( INFO_BIASCOR.TABLEVAR.NSN_ALL > 0 ) ;
  int  NDIM_BIASCOR   = INFO_BIASCOR.NDIM ;

  int  EVENT_TYPE     = TABLEVAR->EVENT_TYPE;
  int  NSN_ALL        = TABLEVAR->NSN_ALL ;

  FITPARBIAS_DEF   FITPARBIAS_TMP[MXa][MXb][MXg] ; 
  double           MUCOVSCALE_TMP[MXa][MXb][MXg] ; 
  double           MUCOVADD_TMP[MXa][MXb][MXg] ; 
  BIASCORLIST_DEF  BIASCORLIST ;
  INTERPWGT_AlphaBetaGammaDM INTERPWGT ;
  double fitParBias[NLCPAR];

  char *name ;
  int icc, idsample, nevt_biascor, dumpflag ; 
  double z, c, s, d, mu, mumodel, mumodel_bcor, dmu;
  double a=0.0, b=0.0, gDM=0.0, M0=0.0 ;
  double muBias, muBiasErr, muCOVscale, muCOVadd;
  char fnam[] = "load_DMU_CCprior" ;

  // ------------- BEGIN ----------


  int ia, ib, ig;
  for(ia=0; ia < MXa; ia++ ) {
    for(ib=0; ib < MXb; ib++ ) { 
      for(ig=0; ig < MXg; ig++ ) {
	MUCOVSCALE_TMP[ia][ib][ig] = 1.0 ; 
	MUCOVADD_TMP[ia][ib][ig]   = 0.0 ; 
      }
    }
  }


  // Call get_INTERPWGT_abg for SALT3 or BAYESN
  a    = ABGM[0];
  b    = ABGM[1];
  gDM  = ABGM[2];
  M0   = ABGM[3];
  dumpflag = 0 ;
  if ( NDIM_BIASCOR >= 5 ) 
    { get_INTERPWGT_abg(a, b, gDM, dumpflag , &INTERPWGT, fnam ); } // returns INTERPWGT



  // - - - - - -
  // start loop over events

  for(icc=0; icc < NSN_ALL ; icc++ ) {  

    idsample = TABLEVAR->IDSAMPLE[icc];
    z    = TABLEVAR->zhd[icc] ;     
    c    = TABLEVAR->fitpar[INDEX_c][icc] ; // color (c or AV)
    s    = TABLEVAR->fitpar[INDEX_s][icc] ; // stretch (x1 or theta ...)
    d    = TABLEVAR->fitpar[INDEX_d][icc] ; // distance (mB or mu) 
    name = TABLEVAR->name[icc] ;
    
    if ( ISMODEL_SALT2 ) 
      { mu   = d + a*s - b*c - M0 ;     }
    else if ( ISMODEL_BAYESN ) 
      { mu = d - M0;    }
    else 
      { mu = -9.0;  }
    
    // apply SNIa mu-bias Correction if simfile_bias is given;
    muBias = muBiasErr = 0.0 ;  muCOVscale = 1.0 ;
    if ( USE_BIASCOR ) {    
      BIASCORLIST.idsample         = idsample ;
      BIASCORLIST.z                = z;
      BIASCORLIST.FITPAR[INDEX_d]  = d ;
      BIASCORLIST.FITPAR[INDEX_s]  = s ;
      BIASCORLIST.FITPAR[INDEX_c ] = c ;

      if ( ISMODEL_SALT2 )  {
	BIASCORLIST.alpha       = a ;
	BIASCORLIST.beta        = b ;
	BIASCORLIST.gammadm     = gDM;
      }
      else if ( ISMODEL_BAYESN ) {
	// do nothing ??
      }

      // transfer FITPARBIAS_ALPHABETA to FITPARBIAS_TMP that has
      // the right 2D structure definition for get_muBias
      load_FITPARBIAS(EVENT_TYPE, icc, FITPARBIAS_TMP);

      if ( NDIM_BIASCOR >= 5 ) {
	get_muBias(name, &BIASCORLIST,     // (I) misc inputs
		   FITPARBIAS_TMP,         // (I) bias vs. ia,ib
		   MUCOVSCALE_TMP,         // (I) muCOVscale vs. ia,ib
		   MUCOVADD_TMP,           // (I) muCOVscale vs. ia,ib
		   &INTERPWGT,             // (I) wgt at each a,b grid point
		   fnam,                   // (I) current function name
		   fitParBias,       // (O) interp bias on mB,x1,c
		   &muBias,          // (O) interp bias on mu
		   &muBiasErr,       // (O) stat-error on above
		   &muCOVscale,      // (O) scale bias on muCOV (not used below) 
		   &muCOVadd,        // (O) add bias on muCOV (not used below)
		   &nevt_biascor );
      }
      else if ( NDIM_BIASCOR == 1 ) {
	debugexit("CCPRIOR does NOT WORK WITH BBC-1D");  // Jun 19 2018
	// muBias   =  ??  
      }
	
    } // end biasCor if-block
    

    // compute mucos for each SIM CC event
    
    mumodel      = PROB_CCPRIOR->MUMODEL[icc];
    mumodel_bcor = mumodel + muBias;
    dmu          = mu - mumodel_bcor ;

    if ( icc == -90 ) {
      printf(" xxx %s: icc=%d  d=%f  M0=%f  mu=%f  z = %.3f \n",
	     fnam, icc, d, M0, mu, z );
      printf(" xxx %s: muBias = %.4f  mumodel = %.3f  dmu=%f\n",
	     fnam, muBias, PROB_CCPRIOR->MUMODEL[icc], dmu );
      debugexit(fnam);
    }

    PROB_CCPRIOR->PROB[icc]    = -9.0 ;
    PROB_CCPRIOR->IMU[icc]     = -9.0 ;
    PROB_CCPRIOR->DMU[icc]     = dmu;  // only dmu gets set here
    PROB_CCPRIOR->MUBIAS[icc]  = muBias;  // for diagnostic in CCPRIOR table dump

    int  LDMP_DMU = 0; // strcmp(name,"105524485")==0  ;  
    if ( LDMP_DMU && EVENT_TYPE == EVENT_TYPE_CCPRIOR ) {
      printf(" xxx ------------------------------------------- \n");
      printf(" xxx %s: dump for CID = %s   NCALL_FCN=%d\n", fnam, name, FITRESULT.NCALL_FCN);
      printf(" xxx %s: z=%.3f  a,b,g = %.3f %.3f %.3f \n", fnam, z, a, b, gDM);
      printf(" xxx %s: d=%.3e s=%.3f c=%.4f  M0=%.4f \n", fnam, d, s, c, M0);
      printf(" xxx %s: mu_raw = %.3f  mumodel=%.3f  mubias=%.3f  dmu=%.3f \n", 
	     fnam, mu, mumodel, muBias, dmu );

      double *COSPAR = PROB_CCPRIOR->COSPAR;
      printf(" xxx %s: cospar[OL,Ok,w0,wa] = %.3f %.3f %.3f %.3f \n",
	     fnam, COSPAR[0], COSPAR[1], COSPAR[2], COSPAR[3] );
      fflush(stdout);
      //debugexit(fnam) ;
    }

  } // end icc loop

  return ;
} // end load_DMU_CCprior


void malloc_PROB_CCprior(TABLEVAR_DEF *TABLEVAR, MUZMAP_DEF *MUZMAP,  PROB_CCPRIOR_DEF *PROB_CCPRIOR) {

  // Created Aug 2025
  // Malloc PROB_CCPRIOR and load IZ,IC,IS, I3D indices for each event in TABLEVAR.
  //
  // Inputs:
  //   TABLEVAR  : contents of FITRES file read earlier
  //   MUZMAP    : contains bin info for each z,c,s dimension
  //  
  // Output:
  //   PROB_CCPRIOR:  struct to be malloced and filled.
  //
  // Sep 11 2025: use INPUTS.COSPAR_UNBLIND to set MUZMZP->cospar;
  //         These are user inputs prior to blind offsets.
  //

  int  NSN_ALL     = TABLEVAR->NSN_ALL ;
  int  MEMI        = NSN_ALL * sizeof(int);
  int  MEMD        = NSN_ALL * sizeof(double);

  double z, mumodel, dl ;
  int icc, i3d, i3d_nn, i3list[3], j ;
  char fnam[] = "malloc_PROB_CCprior" ; (void)fnam;

  // ------------- BEGIN ----------
  
  PROB_CCPRIOR->IZ      = (int*) malloc(MEMI);
  PROB_CCPRIOR->IC      = (int*) malloc(MEMI);  // index for color
  PROB_CCPRIOR->IS      = (int*) malloc(MEMI);  // index for stretch
  PROB_CCPRIOR->I3D     = (int*) malloc(MEMI);  // 1D index representing z,c,s
  PROB_CCPRIOR->I3D_NN  = (int*) malloc(MEMI);  // 1D index for "Nearest Neighbor" bin (for interpolation)

  PROB_CCPRIOR->IMU     = (int*) malloc(MEMI);  // index for hubble resid (dmu)
  PROB_CCPRIOR->DMU     = (double*) malloc(MEMD);  // Hubble resid
  PROB_CCPRIOR->MUBIAS  = (double*) malloc(MEMD);  // bias correction use for dmu
  PROB_CCPRIOR->PROB    = (double*) malloc(MEMD);  // prob(dmu)
  PROB_CCPRIOR->MUMODEL = (double*) malloc(MEMD);  // model mu

  // load z,c,x1 indices here since they never change.
  // Note that imu index can change and is computed elsewhere

  for(icc=0; icc < NSN_ALL ; icc++ ) {  

    get_FITPAR_INDICES_CCprior(icc, TABLEVAR, MUZMAP, i3list, &i3d, &i3d_nn);

    // load the goodies into PROB struct
    PROB_CCPRIOR->IZ[icc]  = i3list[0];
    PROB_CCPRIOR->IC[icc]  = i3list[1];
    PROB_CCPRIOR->IS[icc]  = i3list[2];
    PROB_CCPRIOR->I3D[icc]    = i3d; 
    PROB_CCPRIOR->I3D_NN[icc] = i3d_nn; 

    z  = TABLEVAR->zhd[icc];
    dl = cosmodl_forFit(z, z, INPUTS.COSPAR_UNBLIND) ; // zhel approx ok here for CC
    mumodel  = 5.0*log10(dl) + 25.0 ;
    PROB_CCPRIOR->MUMODEL[icc] = mumodel; 
  }

  for(j=0; j<4; j++ )    { PROB_CCPRIOR->COSPAR[j] = INPUTS.COSPAR_UNBLIND[j]; }

  return ;
} // end malloc_PROB_CCprior


void get_FITPAR_INDICES_CCprior(int icc, TABLEVAR_DEF *TABLEVAR, MUZMAP_DEF *MUZMAP, 
				int *i3list, int *i3d, int *i3d_nn) {

  // Created Sep 23 2025 [move code out of malloc_PROB_CCprior]
  // For input event icc, get z,c,x1 indices and I3D index

  int ABORT_IBINFUN = 2 ; // 1 = Abort; 2=shift to edge of bin    
  double z, c, s;
  char fnam[] = "get_FITPAR_INDICES_CCprior" ;

  // -------------- BEGIN -----------

  z  = TABLEVAR->zhd[icc];
  c  = TABLEVAR->fitpar[INDEX_c][icc];
  s  = TABLEVAR->fitpar[INDEX_s][icc];
  i3list[0]  = IBINFUN(z,  &MUZMAP->ZBIN, ABORT_IBINFUN, fnam); // redshift
  i3list[1]  = IBINFUN(c,  &MUZMAP->CBIN, ABORT_IBINFUN, fnam); // colour
  i3list[2]  = IBINFUN(s,  &MUZMAP->SBIN, ABORT_IBINFUN, fnam); // stretch
  *i3d        = get_1DINDEX(MUZMAP->IDMAP3D, 3, i3list);

  *i3d_nn = -9 ;

  return;

} // end get_FITPAR_INDICES_CCprior


void load_PROBDMU_CCprior(TABLEVAR_DEF *TABLEVAR, MUZMAP_DEF *MUZMAP, PROB_CCPRIOR_DEF *PROB_CCPRIOR) {

  // Created July 29 2025
  // Loop over events in TABLEVAR and use MUZMAP and PROB_CCPRIOR to compute
  // PROB(DMU) for each event; store PROB in PROB_CCPRIOR.PROB.

  int NSN_ALL  = TABLEVAR->NSN_ALL;
  double *DMU  = PROB_CCPRIOR->DMU ; // already loaded
  double *PROB = PROB_CCPRIOR->PROB ; // to be loaded below

  double z, dmu ;
  int DUMPFLAG = 0 ;
  int isn, IDSAMPLE, i3d;
  char fnam[] = "load_PROBDMU_CCprior" ;

  // ------------- BEGIN ----------

  for(isn=0; isn < NSN_ALL; isn++ ) {
    if ( TABLEVAR->CUTMASK[isn] ) { continue; }

    z          = TABLEVAR->zhd[isn];
    i3d        = PROB_CCPRIOR->I3D[isn] ;
    dmu        = DMU[isn] ;
    IDSAMPLE   = TABLEVAR->IDSAMPLE[isn];
    PROB[isn]  = prob_CCprior_sim(IDSAMPLE, MUZMAP, i3d, z, dmu, DUMPFLAG, fnam );
  }

  return ;

}  // load_PROBDMU_CCprior


// ============================================
void  dump_DMUPDF_CCprior(int IDSAMPLE, int I3D, MUZMAP_DEF *MUZMAP) {

  // Jul 28 2025: refactor to write more/better info

  int imu, NCC ;
  double PDF_TRUE, PDF_BBC, DMU_LO, DMU_HI, DMU ;

  int IZ = MUZMAP->IZ3D[I3D];  // covnert flattened 3D index to 1D redshift index  
  int IC = MUZMAP->IC3D[I3D];  // get 1D color index
  int IS = MUZMAP->IS3D[I3D];  // get 1D shape index

  double z  = MUZMAP->ZBIN.avg[IZ] ;
  double c  = MUZMAP->CBIN.avg[IC] ;
  double s  = MUZMAP->SBIN.avg[IS] ;
  double a  = MUZMAP->alpha; 
  double b  = MUZMAP->beta ;
  double M0 = MUZMAP->M0 ;
  int    N  = MUZMAP->NCC3D[IDSAMPLE][I3D];
  char fnam[] = "dump_DMUPDF_CCprior" ;

  // -------------- BEGIN ---------------

  if ( SAMPLE_BIASCOR[IDSAMPLE].NSN[EVENT_TYPE_CCPRIOR] == 0 ) { return; } // Feb 2025

  fprintf(FP_STDOUT, "\n %s for %s [IDSAMPLE=%d] and I3D=%d : \n", 
	  fnam, SAMPLE_BIASCOR[IDSAMPLE].NAME, IDSAMPLE, I3D  );
  fprintf(FP_STDOUT, "    z=%.3f c=%.3f s=%.3f  a=%.3f b=%.3f M0=%.3f  NCC=%d\n", 
	  z, c, s, a, b, M0, N );
  fprintf(FP_STDOUT, "    DMU[AVG,RMS] = %.3f, %.3f \n",
	  MUZMAP->DMUAVG[IDSAMPLE][I3D],    MUZMAP->DMURMS[IDSAMPLE][I3D]  );
  

  fprintf(FP_STDOUT, "\t  imu  dMU(min) dMU(max)   NCC   PDF_TRUE  PDF_BBC\n");

  for(imu=0; imu < MUZMAP->DMUBIN.nbin; imu++ ) {
    NCC      = MUZMAP->NDMUPDF[IDSAMPLE][I3D][imu] ; 
    PDF_TRUE = MUZMAP->DMUPDF[IDSAMPLE][I3D][imu] ;

    // get PDF as determined in BBC fit
    DMU_LO = MUZMAP->DMUBIN.lo[imu];
    DMU_HI = MUZMAP->DMUBIN.hi[imu];
    DMU    = 0.5 * ( DMU_LO + DMU_HI );
    PDF_BBC  = prob_CCprior_sim(IDSAMPLE, MUZMAP, I3D, z, DMU, 0, fnam );

    fprintf(FP_STDOUT, "\t  %3d  %6.3f  %6.3f   %5d      %.3f    %.3f\n",
	    imu, DMU_LO, DMU_HI, NCC, PDF_TRUE, PDF_BBC );
  }  
  fflush(FP_STDOUT);

  return ;
  
} // end dump_DMUPDF_CCprior


// =====================================================
void  setup_contam_CCprior(char *which, CONTAM_INFO_DEF *CONTAM_INFO) {

  // Sep 2020
  // setup bins for storing binned contamination info vs. 
  // *which = 'MURES' or *which = 'REDSHIFT'.
  // This information is used to monitor contamination after the fit,
  // but is not used in the fit.

  int nb, i;
  double lo[MXz], hi[MXz];
  double tmp_lo, tmp_hi, tmp_avg, tmp_binsize;
  char fnam[] = "setup_contam_CCprior";

  // -------------- BEGIN ----------------

  zero_contam_CCprior(CONTAM_INFO) ;

  sprintf(CONTAM_INFO->BININFO.varName, "%s", which);  
  nb=0;
  for(i=0; i < MXz; i++ ) { lo[i] = hi[i] = -9.0; } 

  if ( strcmp(which,"MURES") == 0 ) {
    nb=0;
    lo[nb] = -4.0;  hi[nb] = -0.5;  nb++ ; 
    lo[nb] = -0.5;  hi[nb] = +0.5;  nb++ ;
    lo[nb] = +0.5;  hi[nb] = +4.0;  nb++ ;
  }
  else if ( strcmp(which,"REDSHIFT") ==0 ) {
    nb=4;
    double zbin = (INPUTS.zmax - INPUTS.zmin) / (double)nb;
    for(i=0; i < nb; i++  ) {
      lo[i]  = INPUTS.zmin + zbin*(double)i;
      hi[i]  = lo[i] + zbin;
    }
  }
  else {
    sprintf(c1err,"Invalid which = '%s'", which);
    sprintf(c2err,"Valid which options: MURES and REDSHIFT");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);  
  }
  
  for(i=0; i < nb; i++  ) {
    tmp_lo      = lo[i]; tmp_hi=hi[i];  
    tmp_binsize = tmp_hi - tmp_lo;
    tmp_avg = 0.5*(tmp_hi+tmp_lo);
    CONTAM_INFO->BININFO.lo[i]      = tmp_lo;
    CONTAM_INFO->BININFO.hi[i]      = tmp_hi;
    CONTAM_INFO->BININFO.avg[i]     = tmp_avg;
  }
  tmp_binsize = lo[1] - lo[0];
  CONTAM_INFO->BININFO.nbin    = nb;
  CONTAM_INFO->BININFO.binSize = tmp_binsize;

  return ;

} // end setup_contam_CCprior

void zero_contam_CCprior(CONTAM_INFO_DEF *CONTAM_INFO) {

  // Set CONTAM_INFO values to zero.
  // Oct 27 2023: zero sumProb_ratio[i] that was mistakenly left out

  int i;
  int nbin = MXz;

  CONTAM_INFO->SUMPROB_TOT_IA    = 0.0 ;
  CONTAM_INFO->SUMPROB_TOT_CC    = 0.0 ;
  CONTAM_INFO->SUMPROB_TOT_RATIO = 0.0 ;

  CONTAM_INFO->NTRUE_TOT_IA    = 0;
  CONTAM_INFO->NTRUE_TOT_CC    = 0;
  CONTAM_INFO->TRUE_TOT_RATIO  = 0.0 ;

  for(i=0; i < nbin; i++ ) {
    CONTAM_INFO->sumProb_Ia[i] = 0.0 ;
    CONTAM_INFO->sumProb_cc[i] = 0.0 ;
    CONTAM_INFO->sumProb_ratio[i] = 0.0; 
    CONTAM_INFO->ntrue_Ia[i]   = 0 ;
    CONTAM_INFO->ntrue_cc[i]   = 0 ;
    CONTAM_INFO->true_ratio[i] = 0.0 ;
  }

} // end zero_contam_CCprior
	 
void sum_contam_CCprior(CONTAM_INFO_DEF *CONTAM_INFO, double Prob_Ia,
			double xhisto, int SIM_TEMPLATE_INDEX) {

  // Sep 26 2019:
  // Increment histogram of CC contamination vs. xhisto (mures,z, etc ...)
  //
  // Oct 27 2023: protect against divide-by-zero

  int    ibin;
  bool   IS_SIM  =  INFO_DATA.TABLEVAR.IS_SIM ;
  double Prob_CC = 1.0 - Prob_Ia ;
  double sum_Ia, sum_cc, sum, ratio ;
  char fnam[] = "sum_contam_CCprior";

  // -------------- BEGIN ----------------

  // un-binned sumprob 
  CONTAM_INFO->SUMPROB_TOT_IA   += Prob_Ia ;
  CONTAM_INFO->SUMPROB_TOT_CC   += Prob_CC ;
  sum_Ia = CONTAM_INFO->SUMPROB_TOT_IA;
  sum_cc = CONTAM_INFO->SUMPROB_TOT_CC;
  sum    = sum_Ia + sum_cc ;
  if ( sum > 0.0 ) { ratio = sum_cc/sum; }    else { ratio = 0.0 ; }
  CONTAM_INFO->SUMPROB_TOT_RATIO = ratio;

  
  // repeat for binning vs. xhisto
  ibin = IBINFUN(xhisto, &CONTAM_INFO->BININFO, 2, fnam );
  CONTAM_INFO->sumProb_Ia[ibin] += Prob_Ia ;
  CONTAM_INFO->sumProb_cc[ibin] += Prob_CC ;
  sum_Ia = CONTAM_INFO->sumProb_Ia[ibin];
  sum_cc = CONTAM_INFO->sumProb_cc[ibin];
  sum    = sum_Ia + sum_cc ;
  if ( sum > 0.0 ) { ratio = sum_cc/sum; }     else { ratio = 0.0 ; }
  CONTAM_INFO->sumProb_ratio[ibin] = ratio;

  
  // - - - - - - SUM TRUTH for SIM DATA - - - - - 
  if ( IS_SIM ) {    
    if ( SIM_TEMPLATE_INDEX == 0 ) {
      CONTAM_INFO->NTRUE_TOT_IA++ ;
      CONTAM_INFO->ntrue_Ia[ibin]++ ;
    }
    else {
      CONTAM_INFO->NTRUE_TOT_CC++ ;
      CONTAM_INFO->ntrue_cc[ibin]++ ;
    }

    sum_Ia = (double)CONTAM_INFO->NTRUE_TOT_IA;
    sum_cc = (double)CONTAM_INFO->NTRUE_TOT_CC;
    sum    = sum_Ia + sum_cc ;
    if ( sum > 0.0 ) { ratio = sum_cc/sum; }     else { ratio = 0.0 ; }
    CONTAM_INFO->TRUE_TOT_RATIO = ratio;

    sum_Ia = (double)CONTAM_INFO->ntrue_Ia[ibin];
    sum_cc = (double)CONTAM_INFO->ntrue_cc[ibin];
    sum    = sum_Ia + sum_cc ;
    if ( sum > 0.0 ) { ratio = sum_cc/sum; }     else { ratio = 0.0 ; }
    CONTAM_INFO->true_ratio[ibin] = ratio;

  } // end of IS_SIM

  return ;

} // end sum_contam_CCprior


void print_contam_CCprior(FILE *fp) {

  // Created Sep 2020
  // Driver function to compute CC contamination in bins of 
  // MURES and REDSHIFT, and print table to file pointer fp.
  // This info is for diagnostics and was not used in the fit.
  //
  // E.g.
  //   varName Range    CC/TOT(SUMPROB)     CC/TOT(NTRUE)
  //    ALL  
  //   -4.0 to -0.5
  //   -0.5 to +0.5
  //
  // Jan 20 2025: fix denominator to be only photo-id events (ignore spec-confirmed)
  //              (for diagnositic only; has no impact on fit results)
  //
  CONTAM_INFO_DEF CONTAM_MURES_BINS;
  CONTAM_INFO_DEF CONTAM_REDSHIFT_BINS;

  int   NSN_DATA = INFO_DATA.TABLEVAR.NSN_ALL ; 
  int   i, SIM_TEMPLATE_INDEX;
  char fnam[] = "print_contam_CCprior";  (void)fnam;

  // -------------- BEGIN --------------

  setup_contam_CCprior("MURES",    &CONTAM_MURES_BINS);
  setup_contam_CCprior("REDSHIFT", &CONTAM_REDSHIFT_BINS);

  int cutmask;  double zhd, mures, probcc, probIa ;
  for ( i = 0; i < NSN_DATA; i++ ) {
    cutmask  = INFO_DATA.TABLEVAR.CUTMASK[i] ;
    if ( cutmask ) { continue; }

    if ( INFO_DATA.TABLEVAR.IS_SPEC_CONFIRMED[i] ) { continue; }
	
    zhd      = INFO_DATA.TABLEVAR.zhd[i] ;
    mures    = INFO_DATA.mures[i];
    probcc   = INFO_DATA.probcc_beams[i] ;
    probIa   = 1.0 - probcc ;
    SIM_TEMPLATE_INDEX = INFO_DATA.TABLEVAR.SIM_TEMPLATE_INDEX[i];

    sum_contam_CCprior(&CONTAM_MURES_BINS,    probIa, mures,
		       SIM_TEMPLATE_INDEX); 
    sum_contam_CCprior(&CONTAM_REDSHIFT_BINS, probIa, zhd,
		       SIM_TEMPLATE_INDEX); 
  }

  print_table_CONTAM_INFO(fp, &CONTAM_MURES_BINS);
  print_table_CONTAM_INFO(fp, &CONTAM_REDSHIFT_BINS);

} // end print_contam_CCprior 

void print_table_CONTAM_INFO(FILE *fp,  CONTAM_INFO_DEF *CONTAM_INFO) {

  // print contamination info to file *fp.

  bool IS_SIM   = INFO_DATA.TABLEVAR.IS_SIM ;
  int  nbin     = CONTAM_INFO->BININFO.nbin ;
  double lo, hi, xnIa, xncc, ratio=-9.0, true_ratio = -9.0 ;
  int    ntrue_Ia, ntrue_cc, i ;
  char *varName = CONTAM_INFO->BININFO.varName;
  char cRange[40], str_contam_data[80], str_contam_true[80];
  char fnam[] = "print_table_CONTAM_INFO" ;  (void)fnam;

  // - - - - - - BEGIN - - - - - - -

  fprintf(fp,"\n# CC Contamination vs. %s \n", varName);

  fprintf(fp,"#  %8s Range     CC/TOT(SUMPROB)         CC/TOT(TRUE) \n", 
	  varName);
  fprintf(fp,"# %s \n", dashLine);


  for(i=-1; i < nbin; i++ ) {  // -1 ==> all 
    str_contam_data[0]  =  str_contam_true[0] = 0 ;

    if ( i < 0 ) {
      // total sum
      sprintf(cRange, "TOTAL");
      xncc  = CONTAM_INFO->SUMPROB_TOT_CC ;
      xnIa  = CONTAM_INFO->SUMPROB_TOT_IA ;
      ratio = CONTAM_INFO->SUMPROB_TOT_RATIO ;
      ntrue_cc   = CONTAM_INFO->NTRUE_TOT_CC;
      ntrue_Ia   = CONTAM_INFO->NTRUE_TOT_IA;
      true_ratio = CONTAM_INFO->TRUE_TOT_RATIO ;
    } else {
      // specific bin of varName
      lo = CONTAM_INFO->BININFO.lo[i] ;
      hi = CONTAM_INFO->BININFO.hi[i] ;
      sprintf(cRange,"%5.2f to %5.2f", lo, hi); 
      xncc  = CONTAM_INFO->sumProb_cc[i] ;
      xnIa  = CONTAM_INFO->sumProb_Ia[i] ;
      ratio = CONTAM_INFO->sumProb_ratio[i] ;

      ntrue_cc   = CONTAM_INFO->ntrue_cc[i];
      ntrue_Ia   = CONTAM_INFO->ntrue_Ia[i];
      true_ratio = CONTAM_INFO->true_ratio[i] ;
    }

    sprintf(str_contam_data,"%5.1f/%8.1f = %.3f", 
	    xncc, xnIa+xncc, ratio);

    if ( IS_SIM ) {
      sprintf(str_contam_true,"%5d/%8d = %.3f", 
	      ntrue_cc, ntrue_Ia+ntrue_cc, true_ratio);
    }

    fprintf(fp,"#  %14s   %s    %s\n", 
	    cRange, str_contam_data, str_contam_true);

  } // end loop over bins

  fprintf(fp,"# %s \n\n", dashLine);
  fflush(fp);

  return ;

} // print_table_CONTAM_INFO

// ===================================================
void load_FITPARBIAS(int EVENT_TYPE, int isn, FITPARBIAS_DEF (*FITPARBIAS_ABGRID)[MXb][MXg] )
{

  // Created Jun 7, 2016
  // load FITPARBIAS struct from global function of isn = SN index.
  // The global structure does not have the right form to pass
  // to get_muBias, so load FITPARBIAS that can be passed to get_muBias.
  //
  // May 16 2023: fix bug loading FITPARBIAS_ABGRID[ia][ib][ig].NEVT_BIASCOR
  //   inside a,b,g loop instead of outside.
  //
  // Aug 29 2025: load NEVT_BIASCOR (impacts CC prior)

  int  NBINa, NBINb, NBINg, ia, ib, ig, ipar ;

  int  ILCPAR_MIN = INFO_BIASCOR.ILCPAR_MIN ;
  int  ILCPAR_MAX = INFO_BIASCOR.ILCPAR_MAX ;  

  char fnam[] = "load_FITPARBIAS" ;  (void)fnam;

  // -------- BEGIN ------------

  NBINa   = INFO_BIASCOR.BININFO_SIM_ALPHA.nbin ;
  NBINb   = INFO_BIASCOR.BININFO_SIM_BETA.nbin ;
  NBINg   = INFO_BIASCOR.BININFO_SIM_GAMMADM.nbin ; 

  for(ia=0; ia<NBINa; ia++ ) {
    for(ib=0; ib<NBINb; ib++ ) {
      for(ig=0; ig<NBINg; ig++ ) {

	FITPARBIAS_ABGRID[ia][ib][ig].NEVT_BIASCOR = 0 ;

	for(ipar=ILCPAR_MIN; ipar<= ILCPAR_MAX; ipar++ ) {

	  if ( EVENT_TYPE == EVENT_TYPE_CCPRIOR ) {
	    FITPARBIAS_ABGRID[ia][ib][ig].VAL[ipar] =
	      INFO_CCPRIOR.FITPARBIAS_ALPHABETA_CUTS[isn][ia][ib][ig].VAL[ipar] ;
	    FITPARBIAS_ABGRID[ia][ib][ig].ERR[ipar] =
	      INFO_CCPRIOR.FITPARBIAS_ALPHABETA_CUTS[isn][ia][ib][ig].ERR[ipar] ;
	    FITPARBIAS_ABGRID[ia][ib][ig].RMS[ipar] =
	      INFO_CCPRIOR.FITPARBIAS_ALPHABETA_CUTS[isn][ia][ib][ig].RMS[ipar] ;

	    FITPARBIAS_ABGRID[ia][ib][ig].NEVT_BIASCOR =
	      INFO_CCPRIOR.FITPARBIAS_ALPHABETA_CUTS[isn][ia][ib][ig].NEVT_BIASCOR ; // Aug 29 2025
	  }
	  else if ( EVENT_TYPE == EVENT_TYPE_DATA ) {
	    FITPARBIAS_ABGRID[ia][ib][ig].VAL[ipar] =
	      INFO_DATA.FITPARBIAS_ALPHABETA[isn][ia][ib][ig].VAL[ipar] ;
	    FITPARBIAS_ABGRID[ia][ib][ig].ERR[ipar] =
	      INFO_DATA.FITPARBIAS_ALPHABETA[isn][ia][ib][ig].ERR[ipar] ;
	    FITPARBIAS_ABGRID[ia][ib][ig].RMS[ipar] =
	      INFO_DATA.FITPARBIAS_ALPHABETA[isn][ia][ib][ig].RMS[ipar] ;

	    FITPARBIAS_ABGRID[ia][ib][ig].NEVT_BIASCOR =
	      INFO_DATA.FITPARBIAS_ALPHABETA[isn][ia][ib][ig].NEVT_BIASCOR ; // Aug 29 2025
	  }

	  // Aug 29 2025: check option to restore DES5YR bug that results in mubias=0 for CCprior events
	  if ( INPUTS.restore_des5yr ) { FITPARBIAS_ABGRID[ia][ib][ig].NEVT_BIASCOR = 0 ; }

	} //ipar
      } //ig
    } // ib
  } //ia
  
  return ;

} // end load_FITPARBIAS


// ===================================================
double prob_CCprior_H11(int n, double dmu, 
			double *H11_fitpar, 
			double *sqsigCC_out, double *sigCC_chi2penalty ) {

  // Created Jun 19 2018
  // Compute CC prob using Hlozek 2011 formalism.
  // Inputs
  //   n   = index of data event.
  //   dmu = mu-residual
  //   H11_fitpar = H11 fit params
  //
  // Ouput
  //   sqsigCC = square of muerr
  //   sigCC_chi2penalty = penalty chi2 to prevent sigcc<0
  //
  // July 9 2018: 
  //  * sigCC -> 2nd order poly(z) instead of constant
  //  * fix awful bug setting alpha, beta; use INPUTS.PARVAL, not INPUTS.ipar
  //
  // July 17 2018: add sigCC_chi2penalty  output

  double *zPoly_mu  = &H11_fitpar[0];
  double *zPoly_sig = &H11_fitpar[3];
  char  *name;
  double z, zmuerr, zsq ;
  double prob  = 0.0 ;
  double arg, sqsigCC, sigCC, sigintCC, CCpoly, dmuCC ;
  double alpha, beta, gamma, muerrsq_raw, covmat_fit[NLCPAR][NLCPAR] ;
  int i,i2;
  char fnam[] = "prob_CCprior_H11" ;  (void)fnam;

  // ----------- BEGIN ------------

  name    = INFO_DATA.TABLEVAR.name[n];
  z       = INFO_DATA.TABLEVAR.zhd[n];
  zmuerr  = INFO_DATA.TABLEVAR.zmuerr[n];
  for(i=0; i < NLCPAR; i++ ) {
    for(i2=0; i2 < NLCPAR; i2++ )
      { covmat_fit[i][i2] = (double)INFO_DATA.TABLEVAR.covmat_fit[n][i][i2];}
  }
  
  zsq      = z*z ;
  CCpoly   = zPoly_mu[0]  + (zPoly_mu[1]*z)  + (zPoly_mu[2]*zsq) ;
  sigintCC = zPoly_sig[0] + (zPoly_sig[1]*z) + (zPoly_sig[2]*zsq) ;

  // compute muerrsq without intrinsic scatter
  alpha  = INPUTS.parval[IPAR_ALPHA0];  // fix a,b as in Jone 2016
  beta   = INPUTS.parval[IPAR_BETA0] ;
  gamma  = INPUTS.parval[IPAR_GAMMA0] ;

  muerrsq_raw = fcn_muerrsq(name, alpha, beta, gamma, covmat_fit,
			    z,zmuerr, 0);

  sqsigCC = muerrsq_raw + (sigintCC*sigintCC) ;
  dmuCC   = (dmu-CCpoly) ;  // i.e., mucalc -> mucalc+CCpoly
  arg     = 0.5*(dmuCC*dmuCC)/sqsigCC ;
  
  sigCC   = sqrt(sqsigCC);
  prob    = (PIFAC/sigCC) * exp(-arg) ;

  *sqsigCC_out = sqsigCC ;

  // compute penalty chi2
  *sigCC_chi2penalty = 0.0 ;
  /* xxxx
  arg = sigCC/0.01 ;
  *sigCC_chi2penalty = 1.0 - (1.0/( exp(-arg) + 1.0 )) ;
  *sigCC_chi2penalty *= 1000.0 ;
  xxxx */

  return(prob) ;

} // end prob_CCprior_H11


// ===================================================
double prob_CCprior_sim(int IDSAMPLE, MUZMAP_DEF *MUZMAP, 
			int I3D, double z, double dmu, int DUMPFLAG, char *callFun) {

  // Called by fcn function in minuit to return CC prob 
  // for input MUZMAP (includes cosPar) and Hubble resid dmu.
  //
  // Inputs:
  //   IDSAMPLE     idsample to process
  //   MUZMAP       map information'
  //   z            redshift (temp; only for legacy call)
  //   dmu          Hubble resid corrected with SN1A biasCor
  //
  // Jun 18 2018: pass DUMPFLAG argument for debugging
  // Oct 26 2023: check RMS>0 before computing resid and prob
  // Feb 08 2025: use opt_ccprior to decide prior eval method;
  //              speed up DMU interp using known binsize 
  //
  // Nov 18 2026: 
  //   + fix norm bug; prob *= dmubin
  //   + fix bug with Gauss option and flat prior (see ISPRIOR_FLAT)
  //
  int  OPT_CCPRIOR      = INPUTS.opt_ccprior ;
  bool DO_FUNDMU_GAUSS  = INPUTS.DO_CCPRIOR_GAUSS ;
  bool DO_FUNDMU_INTERP = INPUTS.DO_CCPRIOR_INTERP ; 
  bool ISPRIOR_FLAT     = MUZMAP->ISPRIOR_FLAT[IDSAMPLE][I3D];
  double  dmubin        = MUZMAP->DMUBIN.binSize ;

  int NBMU, imu ;
  double dmumin, dmumax, dmu_local=dmu , prob=0.0, frac, *DMUPDF, *DMUAVG;
  double AVG, RMS, resid, arg ;

  char fnam[100] ;
  concat_callfun_plus_fnam(callFun, "prob_CCprior_sim", fnam); // return fnam 

  // ----------------- BEGIN ------------

  if ( I3D < 0 || I3D >= MUZMAP->NBIN3D ) {
    print_preAbort_banner(fnam);
    printf("\t OPT_CCPRIOR = %d \n", OPT_CCPRIOR);
    printf("\t IDSAMPLE = %d \n", IDSAMPLE);
    sprintf(c1err,"Invalid I3D = %d  (expect 0 to %d)", I3D, MUZMAP->NBIN3D-1);
    sprintf(c2err,"3D map is messed up for IDSAMPLE=%d.", IDSAMPLE);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }


  if ( DUMPFLAG ) {
    printf(" xxx --------------------------------------------- \n");
    printf(" xxx %s: NCALL=%d   DO_FUNDMU[GAUSS,INTERP] = %d, %d   ISPRIOR_FLAT=%d \n", 
	   fnam, FITRESULT.NCALL_FCN, DO_FUNDMU_GAUSS, DO_FUNDMU_INTERP, ISPRIOR_FLAT);
    printf(" xxx %s: IDSAM=%d  I3D=%d  DMU=%.4f  PRIOR[AVG,RMS] = %.4f %.4f \n",
	   fnam, IDSAMPLE, I3D, dmu, 
	   MUZMAP->DMUAVG[IDSAMPLE][I3D],
	   MUZMAP->DMURMS[IDSAMPLE][I3D] ); fflush(stdout);
  }

  if ( DO_FUNDMU_GAUSS ) {
    // make Guassian approximation with <DMU> and RMS(DMU).
    AVG    = MUZMAP->DMUAVG[IDSAMPLE][I3D];
    RMS    = MUZMAP->DMURMS[IDSAMPLE][I3D];

    if ( ISPRIOR_FLAT && !INPUTS.restore_bug_ccprior) {
      // since it's a flat prior, prob = prob of any bin, so use prob in 1st bin
      prob     = MUZMAP->DMUPDF[IDSAMPLE][I3D][0] ; // imu=0 is first bin
    }
    else if ( RMS > 0.0000001 ) {      
      resid  = (dmu-AVG)/RMS ; arg=0.5*resid*resid ;
      prob   = (PIFAC/RMS) * exp(-arg);
      prob  *= dmubin ; 
      
      if ( INPUTS.restore_bug_ccprior && prob > 0.0 ) { prob /= dmubin; }
    }

    /* xxxxxxxxxxx
    printf(" xxx %s: AVG=%f  RMS=%f prob=%f\n", fnam, AVG, RMS, prob);
    debugexit(fnam); // xxx
    xxxxxxxxxxx */

  }
  
  // ------------------------------------------
  // if we get here, interpolate in dmu bins

  if ( DO_FUNDMU_INTERP ) {
    NBMU   = MUZMAP->DMUBIN.nbin ;
    dmumin = MUZMAP->DMUBIN.avg[0];
    dmumax = MUZMAP->DMUBIN.avg[NBMU-1];
    DMUPDF = MUZMAP->DMUPDF[IDSAMPLE][I3D] ;
    DMUAVG = MUZMAP->DMUBIN.avg ;

    // make sure dmu is contained withing grid
    if ( dmu < dmumin ) 
      { dmu_local = dmumin + 0.0001 ; }
    else if ( dmu > dmumax ) 
      { dmu_local = dmumax - 0.0001 ; }
    else
      { dmu_local = dmu ; }
    
    imu = (int)((dmu_local - dmumin)/dmubin) ;
    if (imu == NBMU - 1) { imu-- ; }
    frac  = (dmu_local - DMUAVG[imu]) / dmubin ;
    prob  = DMUPDF[imu] + frac * ( DMUPDF[imu+1] - DMUPDF[imu] );  // fast

  }

  if ( DUMPFLAG ) { printf(" xxx %s: prob = %.4f \n", fnam, prob ); fflush(stdout);  } 

  // -------------------------------
  return(prob);

} // end prob_CCprior_sim




// ===========================================
int IBINFUN(double VAL, BININFO_DEF *BIN, int OPT, char *MSG_ABORT ) {

  // Generic function to  return integer bin for VAL
  // and bins defined by struct *BIN.
  // If VAL is outside range, return -9
  // 
  // OPT == 0  -> return -9 if VAL is outside range
  // OPT == 1  -> abort if VAL is outside range
  // OPT == 2  -> if VAL is outside, return edge bin (do not abort)
  // OPT == 7  -> dump
  
  int ibin, IBIN, nbin;
  int LDMP = ( OPT == 7 ) ;
  double lo, hi;  
  char fnam[] = "IBINFUN" ;
  // --------- BEGIN -----------

  IBIN = -9; ibin=0;
  nbin = BIN->nbin ;
  
  if ( LDMP ) {
    printf(" 1. xxx %s DUMP: nbin=%d  VAL(%s)=%f \n",
	   fnam, nbin, BIN->varName, VAL);
    fflush(stdout);
  }
  

  while ( IBIN < 0 && ibin < nbin) {
    lo = BIN->lo[ibin] ;
    hi = BIN->hi[ibin] ;  if ( ibin==nbin-1 ) { hi += 1.0E-10; }

    if ( LDMP ) {
      printf(" 2. xxx %s DUMP: ibin=%d  lo=%.3f  hi=%.3f \n",
	     fnam, ibin, lo, hi);   fflush(stdout);
    }
    
    if ( VAL >= lo  &&  VAL <= hi )
      { IBIN = ibin ;  return(IBIN); }
    
    ibin++ ;
  }

  if ( LDMP ) {
    printf(" 3. xxx %s DUMP: IBIN,ibin=%d,%d \n",
	   fnam, IBIN, ibin );   fflush(stdout);
  }
    
  if ( OPT == 2 ) {
    if ( VAL < BIN->avg[0]      ) { IBIN=0; }
    if ( VAL > BIN->avg[nbin-1] ) { IBIN=nbin-1; }
  }

  if ( OPT == 1 ) {
    sprintf(c1err,"Cannot find IBIN for %s=%f "
	    "(range: %.3f to %.3f)", 
	    BIN->varName, VAL, BIN->lo[0], BIN->hi[BIN->nbin-1] );  
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, MSG_ABORT);   
  }
  
  // xxxx  if ( VAL > BIN-hi[nbin-1] ) { IBIN = 999999 ; }

  return(IBIN);

} // end IBINFUN

void copy_BININFO(BININFO_DEF *BIN1, BININFO_DEF *BIN2) {

  int i, nbin ;
  //  char fnam[] = "copy_BININFO" ;

  // copy contents of BIN1 into BIN2
  BIN2->nbin     = BIN1->nbin ;
  BIN2->binSize  = BIN1->binSize ;
  sprintf(BIN2->varName, "%s", BIN1->varName);

  nbin = BIN1->nbin ;
  
  for(i=0; i < nbin; i++ ) {
    BIN2->lo[i]       = BIN1->lo[i];
    BIN2->hi[i]       = BIN1->hi[i];
    BIN2->avg[i]      = BIN1->avg[i];
    BIN2->n_perbin[i] = 0 ;
  }

} // end copy_BININFO


// =========================================
void print_eventStats(int event_type, char *callFun) {

  // Created Jun 1 2019
  // for input "event_type" (DATA,BIASCOR, or CCPRIOR),
  // Print number of events: total, pass, reject.
  // Note that NPASS is computed and stored here.
  // 
  // Tricky part is counting how many events are rejected by
  // a single cut ... and to to it efficiently.
  //
  // Jul 1 2020: abort if NEVT(biasCor)=0 for any IDSAMPLE
  // Feb 25 2021: abort on missing biasCor only if it is required.
  // Jun 08 2021: refactor to compute NSN_PASS and NSN_REJ here ...
  //              needed for SUBPROCESS iterations.
  //
  // Sep 18 2021: increment NPASS_CUTMASK_BYSAMPLE for YAML print out later.
  // May 02 2025: increment NREJECT_CUTWIN_BYSAMPLE for YAML print

  int  IS_DATA      = (event_type == EVENT_TYPE_DATA);
  int  IS_DATA_SIM  = (event_type == EVENT_TYPE_DATA && INFO_DATA.TABLEVAR.IS_SIM);
  
  int  NSN_TOT      = *NALL_CUTMASK_POINTER[event_type];
  char *STRTYPE     = STRING_EVENT_TYPE[event_type];
  int  NSN_REJ=0, NSN_PASS=0 ;
  int  *NBIT, bit, isn, cutmask, cutmask_noBCOR, idsample, NCUT=0 ;
  int  *CUTMASK_PTR, SIM_TEMPLATE_INDEX=0, NCUT_SOLO[MXCUTBIT];
  bool IS_SPEC;
  short int *IDSAMPLE_PTR ;

  char fnam[200];   (void)fnam;
  concat_callfun_plus_fnam(callFun, "print_eventStats", fnam); 

  // ---------- BEGIN ------------

  CUTMASK_PTR   =  CUTMASK_POINTER[event_type];
  IDSAMPLE_PTR  =  IDSAMPLE_POINTER[event_type];
  NBIT          =  &NSTORE_CUTBIT[event_type][0];
  
  for(idsample=0; idsample < NSAMPLE_BIASCOR; idsample++ )  { 
    NPASS_CUTMASK_BYSAMPLE[event_type][idsample] = 0;  
    NREJECT_CUTWIN_BYSAMPLE[event_type][idsample] = 0;  // May 2025
  }

  // loop over all events and for each cutbit, count how many
  // events were cut by ONLY this one cut (i.e.. passed all other cuts)
  for(bit=0; bit < MXCUTBIT; bit++ ) { NCUT_SOLO[bit]=0; }

  for(isn=0; isn < NSN_TOT; isn++ ) {
    cutmask        = CUTMASK_PTR[isn];
    cutmask_noBCOR = cutmask - ( cutmask & CUTMASK_LIST[CUTBIT_BIASCOR] ) ;

    if ( NSAMPLE_BIASCOR > 0 )
      { idsample = IDSAMPLE_PTR[isn]; }
    else
      { idsample = 0 ; }

    if ( cutmask == 0 ) {       
      NPASS_CUTMASK_BYSAMPLE[event_type][idsample]++ ;
      NSN_PASS++ ;

      if ( IS_DATA_SIM ) {
	SIM_TEMPLATE_INDEX = INFO_DATA.TABLEVAR.SIM_TEMPLATE_INDEX[isn];
	if ( SIM_TEMPLATE_INDEX !=0 ) { INFO_DATA.TABLEVAR.NCONTAM_PASSCUTS++ ; }
      }

      if ( IS_DATA ) {
	IS_SPEC = INFO_DATA.TABLEVAR.IS_SPEC_CONFIRMED[isn];
	if ( IS_SPEC ) { INFO_DATA.TABLEVAR.NSN_SPECIA++; }  // Dec 1 2024
      }
      
      continue; 
    }

    // - - - -
    // check if one and only 1 bit is set
    if ( (cutmask & (cutmask-1) ) == 0 ) {
      for(bit=0; bit < MXCUTBIT; bit++ ) {
	if ( cutmask & CUTMASK_LIST[bit] ) 
	  { NCUT_SOLO[bit]++; bit=MXCUTBIT+1; }
      }
    }

    // May 2025: increment nevt rejected by CUTWIN (not by biascor) 
    if ( cutmask_noBCOR > 0 ) { NREJECT_CUTWIN_BYSAMPLE[event_type][idsample]++ ; }
  }

  // ----------------------------
  NSN_REJ = NSN_TOT - NSN_PASS;
  *NREJECT_CUTMASK_POINTER[event_type] = NSN_REJ;
  *NPASS_CUTMASK_POINTER[event_type]   = NSN_PASS ;

  
  fprintf(FP_STDOUT, 
	  "\n#%s\n", dashLine);
  fprintf(FP_STDOUT, 
	  " %s STAT SUMMARY: %d(TOTAL) = %d(ACCEPT) + %d(REJECT) \n",
	 STRTYPE, NSN_TOT, NSN_PASS, NSN_REJ);

  for(bit=0; bit < MXCUTBIT; bit++ ) {
    NCUT = NBIT[bit] ;
    if ( NCUT > 0 ) {
      fprintf(FP_STDOUT, " %s NCUT[2**%2.2d=%5d] = "
	      "%6d(ALL) %6d(onlyCut)   [%s] \n",
	      STRTYPE, bit, CUTMASK_LIST[bit], 
	      NCUT, NCUT_SOLO[bit], CUTSTRING_LIST[bit] );
    }
  }

  if ( NSN_PASS == 0 ) {
    sprintf(c1err,"All %s events fail cuts.", STRTYPE);
    sprintf(c2err,"Check NCUT vs. cut listed above.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  fprintf(FP_STDOUT, "#%s\n\n", dashLine);
  fflush(FP_STDOUT);


  // July 1 2020:
  // Abort if BIASCOR sample is missing for any IDSAMPLE.
  int NMISSING = 0 ;
  if ( event_type == EVENT_TYPE_BIASCOR ) {
    int  NSAMPLE = NSAMPLE_BIASCOR ;
    int idsample, NSN ;      char *NAME;
    bool IS_PHOTOZ ;
    for(idsample=0 ; idsample < NSAMPLE; idsample++ ) {
      if ( SAMPLE_BIASCOR[idsample].DOFLAG_BIASCOR==0 ) { continue ; } 
      NSN        = SAMPLE_BIASCOR[idsample].NSN[event_type] ;
      IS_PHOTOZ  = SAMPLE_BIASCOR[idsample].IS_PHOTOZ ;
      NAME       = SAMPLE_BIASCOR[idsample].NAME ;

      // xxx mark printf(" xxx %s: BCOR IDSAMPLE=%d(%s)  NSN=%d \n", fnam, idsample, NAME, NSN);

      if ( NSN == 0 ) {
	NMISSING++ ;
	printf(" WARNING: No BIASCOR events for %s [IDSAMPLE=%d]\n", 
	       NAME, idsample);
	printf("\t IS_PHOTOZ(data) = %d for %s \n", IS_PHOTOZ, NAME );
	fflush(stdout);
      }
    }

    if ( NMISSING > 0 ) {
      sprintf(c1err,"%d missing biasCor samples; see WARNINGS above.", 
	      NMISSING);
      sprintf(c2err,"Check data and biasCor samples for mis-match.") ; 
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 	
    }
  }

  return ;

} // end  print_eventStats


// ==================================================
void set_CUTMASK(int isn, TABLEVAR_DEF *TABLEVAR ) {

  // Created June, 2019 by R.Kessler
  // Set 'cutmask'  for this 'isn' and 'event_type'
  // Also check CUTFIELD (May 2020)
  //
  // Inputs: 
  //   isn        -> SN index
  //   event_type -> data, biasCor or CCprior
  //
  // Jun 25 2019: fux bug setting CUTBIT_IDSAMPLE for IS_BIASCOR
  // May 28 2021: fix COV cut bug; cut on cov(mB,X) instead of cov(x0,X)
  // Dec 16 2022: use select_FIELD(field) to apply fieldlist cut
  // Feb 24 2025: always parse field (do not require INPUTS.NFIELD>0)
  // Nov 07 2025: replace x1 with generic 's' (stretch) to work for SALT3 and BAYESN

  int  event_type = TABLEVAR->EVENT_TYPE;
  bool IS_DATA    = ( event_type == EVENT_TYPE_DATA );
  bool IS_BIASCOR = ( event_type == EVENT_TYPE_BIASCOR );
  bool IS_CCPRIOR = ( event_type == EVENT_TYPE_CCPRIOR );  

  bool ISMODEL_LCFIT_SALT2  = INPUTS.ISMODEL_LCFIT_SALT2;
  bool ISMODEL_LCFIT_BAYESN = INPUTS.ISMODEL_LCFIT_BAYESN;

  //  int  LDMP = 0;
  int  DOFLAG_CUTWIN[MXSELECT_VAR], icut, outside ;
  int  CUTMASK, REJECT, ACCEPT, NCUTWIN ;
  int  sntype, SIM_TEMPLATE_INDEX, idsample, idsurvey, IZBIN ;
  bool BADERR=false, BADCOV=false, sel, DUMPFLAG=false ;
  double cutvar_local[MXSELECT_VAR];
  double z, s, c, logmass, x0err, serr, cerr  ;
  double COV_mBx1, COV_mBc, COV_x1c,  mBerr ;
  double smin, smax, cmin, cmax; // generic cuts on stretch and color
  char   *name, field[MXCHAR_FIELDNAME] = "VOID" ;
  char fnam[]=  "set_CUTMASK";

  // ---------- BEGIN ---------

  NCUTWIN          = INPUTS.SELECT_CUTWIN.NVAR ;
  
  // strip off local variables

  for ( icut=0; icut < NCUTWIN; icut++ ) {
    DOFLAG_CUTWIN[icut] = (int)TABLEVAR->DOFLAG_CUTWIN[icut];
    cutvar_local[icut]  = (double)TABLEVAR->CUTVAL[icut][isn] ; 
  }

  //  printf(" 1. xxx %s: isn=%d \n", fnam, isn); fflush(stdout);
    
  name      =  TABLEVAR->name[isn];
  idsample  =  (int)TABLEVAR->IDSAMPLE[isn] ;
  idsurvey  =  (int)TABLEVAR->IDSURVEY[isn] ;
  sntype    =  (int)TABLEVAR->SNTYPE[isn] ;
  
  z         =  (double)TABLEVAR->zhd[isn];
  logmass   =  (double)TABLEVAR->host_logmass[isn];
  // undo temporary bug that wrote logmass values of -9999 (Feb 2022)
  if ( logmass < -9990.0 ) 
    { TABLEVAR->host_logmass[isn] = logmass = -9.0; }


  // get generic stretch and color for either SALT3 or BAYESN
  s         =  (double)TABLEVAR->fitpar[INDEX_s][isn] ;
  c         =  (double)TABLEVAR->fitpar[INDEX_c][isn] ;  
  serr      =  (double)TABLEVAR->fitpar_err[INDEX_s][isn] ;
  cerr      =  (double)TABLEVAR->fitpar_err[INDEX_c ][isn] ;

  if ( ISMODEL_LCFIT_SALT2 ) {
    x0err     =  (double)TABLEVAR->x0err[isn] ;
    mBerr     =  (double)TABLEVAR->fitpar_err[INDEX_d][isn] ;
    COV_mBx1  = (double)TABLEVAR->covmat_fit[isn][INDEX_d][INDEX_s];     
    COV_mBc   = (double)TABLEVAR->covmat_fit[isn][INDEX_d][INDEX_c];
    COV_x1c   = (double)TABLEVAR->covmat_fit[isn][INDEX_s][INDEX_c];
  }

  SIM_TEMPLATE_INDEX = (int)TABLEVAR->SIM_TEMPLATE_INDEX[isn] ;



  if ( ISMODEL_LCFIT_SALT2 ) {
    cmin = INPUTS.cmin;   cmax = INPUTS.cmax;
    smin = INPUTS.x1min;  smax = INPUTS.x1max;
  }
  else if ( ISMODEL_LCFIT_BAYESN ) {
    cmin = INPUTS.avmin;   cmax = INPUTS.avmax;
    smin = INPUTS.thetamin;  smax = INPUTS.thetamax;
  }
  else {
    cmin = smin = cmax = smax = -9.0 ;
  }

  // =======================================
  // check CUTWIN options; reject_CUTWIN returns 
  // 0->accepted, 1->rejected, 2->dweight with large MUERR

  REJECT = reject_CUTWIN(event_type, idsample, idsurvey, 
			 DOFLAG_CUTWIN, cutvar_local, DUMPFLAG );

  if ( REJECT == DOFLAG_SELECT_APPLY ) 
    { setbit_CUTMASK(isn, CUTBIT_CUTWIN, TABLEVAR); }

  else if ( REJECT == DOFLAG_SELECT_FITWGT0 )  {
    // Jan 2021: set flag to set fit wgt ~ 0 by setting MUERR -> large
    INFO_DATA.set_fitwgt0[isn]   = true; 
    // Aug 2026: remember that CUTWIN(FITWGT0), not chi2max(FITWGT0), asked for
    // this de-weight, so that a chi2max re-score (opt_chi2max=2) restores
    // it instead of silently returning the event to full weight.
    if ( INFO_DATA.set_fitwgt0_cutwin != NULL ) 
      { INFO_DATA.set_fitwgt0_cutwin[isn] = true; }
  }

  // -----------------
  // check fieldlist cut. Beware that FIELD column is read/stored
  // only if field is used as cut or biasCor group.
  sprintf(field, "%s", TABLEVAR->field[isn] );

  // xxx mark del   if ( strstr(field,"PRISM") != NULL ) { sprintf(field,"DEEP+DEEP-PRISM");}

  sel = select_FIELD(field);
  if ( !sel ) { setbit_CUTMASK(isn, CUTBIT_FIELD, TABLEVAR); } 

  // -----------------------------------------
  // apply legacy cuts 
  // These cuts are redundant with above LCUTWIN to allow older inputs.
  // (might have to always apply z-cut, even if DISABLE flag is set??)
  // 
  double zmin = INPUTS.zmin ;
  double zmax = INPUTS.zmax ;
  if ( IS_BIASCOR && !INPUTS.restore_bug_zmax_biascor ) 
    { zmax += SAMPLE_BIASCOR[idsample].BINSIZE_REDSHIFT ; }

  if ( (z < zmin) || ( z > zmax) ) 
    { setbit_CUTMASK(isn, CUTBIT_z, TABLEVAR);  }
 
  if ( (logmass<INPUTS.logmass_min) || (logmass>INPUTS.logmass_max) ) 
    { setbit_CUTMASK(isn, CUTBIT_logmass, TABLEVAR);  }


  if ( (s < smin) || (s > smax))   // Nov 7 2025: works for SALT3 or BAYESN
    { setbit_CUTMASK(isn, CUTBIT_s, TABLEVAR); }

  if ( (c < cmin) || ( c > cmax) )  // Nov 7 idem
    { setbit_CUTMASK(isn, CUTBIT_c, TABLEVAR); }


  if ( ISMODEL_LCFIT_SALT2 ) {

    if ( x0err <= INPUTS.maxerr_abort_x0 ) { BADERR = true ; }
    if (  serr <= INPUTS.maxerr_abort_x1 ) { BADERR = true ; }
    if (  cerr <= INPUTS.maxerr_abort_c  ) { BADERR = true ; }

    if ( BADERR ) {
      setbit_CUTMASK(isn, CUTBIT_BADERR, TABLEVAR);
      if ( IS_DATA ) {
	fprintf(FP_STDOUT, " %s WARNING: "
	      "one or more x0,x1,c errors <=0 (SNID=%s)\n", fnam, name );
      }
    }
  
    // May 2016  flag crazy COV and mBerr 
    if ( fabs(COV_mBx1) > 8.0 ) { BADCOV = true ; } 
    if ( fabs(COV_mBc ) > 8.0 ) { BADCOV = true ; } 
    if ( fabs(COV_x1c ) > 8.0 ) { BADCOV = true ; } 
    if ( mBerr > 1.0  )         { BADCOV = true ; }
  
    if ( BADCOV ) {
      setbit_CUTMASK(isn, CUTBIT_BADCOV, TABLEVAR );
      if ( IS_DATA ) {
	fprintf(FP_STDOUT," %s WARNING: one or more crazy COV (SNID=%s). \n",
		fnam, name);
      }
    }

  } // end SALT2


  // - - - - - - - 
  sel = select_IDLIST(sntype, &INPUTS.SNTYPE_SELECT) ;
  if ( !sel ) 
    { setbit_CUTMASK(isn, CUTBIT_sntype, TABLEVAR); }

  sel = select_IDLIST(idsurvey, &INPUTS.IDSURVEY_SELECT) ;
  if ( !sel )
    { setbit_CUTMASK(isn, CUTBIT_IDSURVEY, TABLEVAR); }
    
  // beware that idsample is not yet set here for real data; 
  // the idsample data cut is applied implicitly because 
  // valid-biasCor fails for rejected IDSAMPLE(s).
  if ( idsample >=0 ) {
    sel = select_IDLIST(idsample, &INPUTS.IDSAMPLE_SELECT);
    if ( !sel ) 
      { setbit_CUTMASK(isn, CUTBIT_IDSAMPLE, TABLEVAR); }
  }


     
  // - - - - - - - - - - - - - - - - - - - - - - -  -
  // check cuts specific to event_type

  if ( IS_DATA ) {
    // check pre-scale if data is from a simulation
    REJECT = prescale_reject_simData(isn, TABLEVAR);
    if ( REJECT )
      { setbit_CUTMASK(isn, CUTBIT_SIMPS, TABLEVAR); }

    // djb we only want to apply the cid list for the data (real or sim)
    ACCEPT = selectCID_data(name, idsurvey, field, &IZBIN);
    if ( !ACCEPT )
      { setbit_CUTMASK(isn, CUTBIT_CID, TABLEVAR); } //the mask is in tablevar

    if ( INFO_DATA.USE_IZBIN_from_CIDFILE ) 
      { INFO_DATA.TABLEVAR.IZBIN[isn] = IZBIN; }

  }
  else if ( IS_BIASCOR ) { 
    
    if ( SIM_TEMPLATE_INDEX != 0 ) 
      { setbit_CUTMASK(isn, CUTBIT_TRUESNIa, TABLEVAR); }
        
    if ( idsample < 0 )
      { setbit_CUTMASK(isn, CUTBIT_IDSAMPLE, TABLEVAR); }

    if ( prescale_reject_biasCor(isn,TABLEVAR) ) 
      { setbit_CUTMASK(isn, CUTBIT_SIMPS, TABLEVAR); }

    
    // check biasCor grid-cuts only if cutmask is not already set
    // (to avoid confusion with global cuts on z,x1,c)

    CUTMASK = TABLEVAR->CUTMASK[isn];
    if ( CUTMASK == 0 && ISMODEL_LCFIT_SALT2 ) {
      outside = outside_biasCor_grid(isn);
      if ( outside == INDEX_z )  
	{ setbit_CUTMASK(isn, CUTBIT_zBIASCOR, TABLEVAR); }
      else if ( outside == INDEX_s ) 
	{ setbit_CUTMASK(isn, CUTBIT_sBIASCOR, TABLEVAR); }
      else if ( outside == INDEX_c ) 
	{ setbit_CUTMASK(isn, CUTBIT_cBIASCOR, TABLEVAR); }
    }
    if ( CUTMASK == 0 && ISMODEL_LCFIT_BAYESN ) {
      // ??
    }
    
  }
  else if ( IS_CCPRIOR ) {
   
    if ( SIM_TEMPLATE_INDEX == 0 ) // if true SNIa, set cut-fail bit for TRUE SNCC
      { setbit_CUTMASK(isn, CUTBIT_TRUESNCC, TABLEVAR); }
    
    if ( idsample < 0 )
      { setbit_CUTMASK(isn, CUTBIT_IDSAMPLE, TABLEVAR); }

    if ( !storeBias_CCprior(isn) ) 
      { setbit_CUTMASK(isn, CUTBIT_BIASCOR, TABLEVAR); }    
  }
  
  return ;

} // end of set_CUTMASK 

// ============================================
void setbit_CUTMASK(int isn, int bitnum, TABLEVAR_DEF *TABLEVAR ) {

  // Inputs:
  //   bitnum     : bit to set
  //   TABLEVAR   : structure with arrays and cutmask
  //
  // Apr 2 2025: add CUTWIN_SIMPS to list of exceptions

  int  EVENT_TYPE   = TABLEVAR->EVENT_TYPE ;
  bool IS_DATA      = ( EVENT_TYPE == EVENT_TYPE_DATA );
  int  *CUTMASK     = &TABLEVAR->CUTMASK[isn];
  int  CUTMASK_SET  = CUTMASK_LIST[bitnum] ;
  bool APPLY, LCUTWIN_DISABLE ;
  char fnam[] = "setbit_CUTMASK" ; (void)fnam;

  // ------------- BEGIN -------------

  LCUTWIN_DISABLE  = IS_DATA && INPUTS.SELECT_CUTWIN.L_DISABLE ;

  
  if ( LCUTWIN_DISABLE ) {
    // if cuts are disabled for data, define a few excptions to allow cuts
    // on CID (read from list), biasCor, and few others
    APPLY = 
      (bitnum == CUTBIT_CID     ) || 
      (bitnum == CUTBIT_BIASCOR ) ||
      (bitnum == CUTBIT_z       ) ||
      (bitnum == CUTBIT_BADCOV  ) ||
      (bitnum == CUTBIT_SIMPS  )       // Apr 2 2025
      ;
    if ( !APPLY ) { return; }
  }

  // - - - - -
  if ( ( *CUTMASK & CUTMASK_SET) == 0 ) {

    if ( *CUTMASK == 0 ) { TABLEVAR->NSN_REJECT++ ;  }

    *CUTMASK |= CUTMASK_LIST[bitnum] ;
    TABLEVAR->NSN_CUTBIT[bitnum]++ ;
    NSTORE_CUTBIT[EVENT_TYPE][bitnum]++ ;
  }

  return ;

} // end setbit_CUTMASK 


int unsetbit_CUTMASK(int isn, int bitnum, TABLEVAR_DEF *TABLEVAR ) {
  // Created Jun 2025
  // disable bitnum if it is set in TABLEVAR->CUTMASK[isn].
  // Function returns 1 if bit was already set
  int is_set = 0;
  int CUTMASK = TABLEVAR->CUTMASK[isn] ;
  bool BITSET = (CUTMASK & CUTMASK_LIST[bitnum]) >0  ;
  if ( BITSET ) { CUTMASK -= CUTMASK_LIST[bitnum] ; is_set=1; }
  TABLEVAR->CUTMASK[isn] = CUTMASK;
  return is_set ;

} // end unsetbit_CUTMASK

// ===========================================
int selectCID_data(char *cid, int IDSURVEY, char *FIELD, int *IZBIN) {

  // Created Sep 5 2019 by D.Brout
  //
  // For function input, check if this CID_IDSURVEY_FIELD is in the data set.
  //
  // Sep 2020 RK - Refactor to accept or reject based on user input.
  // Jun 2021 RK - use match_cidlist_exec util based on hash table.
  // Jun 2021 DB - added boolean logic to match on IDSURVERY
  // Apr 2022 RK - return IZBIN if it is part of cid_select table
  // Feb 2425 RK - add FIELD arg for better event matching.
  
  int ncidList   = INPUTS.ncidList_data ;
  int acceptFlag = INPUTS.acceptFlag_cidFile_data ;
  bool match_on_cid_idsurvey_field = INPUTS.match_on_cid_idsurvey_field;
  bool match_on_cid_idsurvey       = INPUTS.match_on_cid_idsurvey;
  bool match_on_cid_only           = INPUTS.match_on_cid_only;
  int ACCEPT = 1, REJECT = 0,   isn_match ;
  bool MATCH ;
  char STRINGID[60], CVAL[MXCHAR_CCID];
  char fnam[] = "selectCID_data";

  // ------- BEGIN -------------

  *IZBIN = -9 ;

  if ( ncidList == 0 ) { return ACCEPT ; }

  if ( match_on_cid_only ) {
      sprintf(STRINGID, "%s", cid);
  }
  else if ( match_on_cid_idsurvey ) {
    sprintf(STRINGID, "%s_%d", cid, IDSURVEY);  // testing only
  }
  else if ( match_on_cid_idsurvey_field ) {
    sprintf(STRINGID, "%s_%d_%s", cid, IDSURVEY, FIELD);
  }
  else {
    sprintf(c1err,"Boolean logic failed, unable to match.");
    sprintf(c2err,"match_on_cid_only=false and match_on_cid_idsurvey_field=false");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }

  isn_match = match_cidlist_exec(STRINGID);
  MATCH     = (isn_match >= 0);
  if ( INFO_DATA.USE_IZBIN_from_CIDFILE && MATCH ) {
    double DVAL;
    match_cidlist_parval(isn_match, VARNAME_IZBIN, 1, &DVAL, CVAL);
    *IZBIN = (int)DVAL ;
  }

  /* xxx
  if ( strstr(STRINGID,"9159") != NULL ) {
    printf(" xxx %s: STRINGID='%s'  MATCH=%d \n", fnam, STRINGID, MATCH);
  }
  xxx */

  // - - - -
  if ( MATCH ) {
    if ( acceptFlag > 0 )  { return ACCEPT; }
    else     	           { return REJECT; }
  }
  else {
    // if there are no cid matches to file:
    //   REJECT if mode is to accept only CIDs in file
    //   ACCEPT if mode is to reject only CIDs in file
    if ( acceptFlag > 0 ) { return REJECT ; }
    else                  { return ACCEPT ; }
  }

} // END selectCID_data

// =============================================
int prescale_reject_simData(int isn, TABLEVAR_DEF *TABLEVAR ) {

  // Created Apr 14 2017 by R.Kessler
  // For simulated data, check prescales to see if this event is rejected:
  //   * prescale_simData pre-scales all sim events randomly
  //   * prescale_simCC   pre-scales only the true CC subset
  //   * prescale_simIa   pre-scales only the true Ia subset
  // Note that real data are always accepted.
  // Function returns 1 to reject, 0 to keep.
  // Prescale can be float, e.g., 2.6.
  //
  // Do not use this function for biasCor or CCprior.
  //
  // Nov 25 2021: check prescale_simIa
  // Aug 13 2025: pass isn index instead of SIM_TEMPLATE_INDEX; check accept_zrate_scale

  int EVENT_TYPE         = TABLEVAR->EVENT_TYPE ;
  int SIM_TEMPLATE_INDEX = (int)TABLEVAR->SIM_TEMPLATE_INDEX[isn] ;
  char *name             = TABLEVAR->name[isn] ;
  double ztrue           = TABLEVAR->SIM_ZCMB[isn] ;

  int REJECT = 0 ;
  float XN, XNPS;
  char fnam[] = "prescale_reject_simData" ; (void)fnam;

  // ------------- BEGIN -----------------

  // return accept for real data
  if ( FOUNDKEY_SIM == 0 ) { return(REJECT); }

  // Increment NSIMDATA counter.
  // Note that prescale_simData can be non-integer
  NSIMDATA++ ;
  XN    = (float)NSIMDATA ;
  XNPS  = (float)INPUTS.prescale_simData ;
  if ( fmodf( XN, XNPS ) != 0 )  { REJECT = 1 ; }

  // increment separate NSIMCC counter
  if ( SIM_TEMPLATE_INDEX != 0 ) {
    // is NOT SNIa
    NSIMCC++ ;
    XN    = (float)NSIMCC ;
    XNPS  = (float)INPUTS.prescale_simCC ;
    if ( fmodf( XN, XNPS ) != 0 ) { REJECT = 1 ; }
    if ( INPUTS.prescale_simCC > 9999.0 ) { REJECT=1 ; }
  }

  if ( SIM_TEMPLATE_INDEX == 0 ) {
    // is SNIa
    NSIMIa++ ;
    XN    = (float)NSIMIa ;
    XNPS  = (float)INPUTS.prescale_simIa ;
    if ( fmodf( XN, XNPS ) != 0 ) { REJECT = 1 ; }

    bool accept_tmp = accept_zrate_scale(0, name, ztrue, EVENT_TYPE);
    if ( !accept_tmp ) { REJECT = 1; }  // Aug 13 2025
  }


  return(REJECT);

} // end prescale_reject_simData

// =============================================
int prescale_reject_biasCor(int isn, TABLEVAR_DEF *TABLEVAR ) {

  // Created Jun 2019 
  //   [coded moved from obsolete biasMapSelect]
  // Returns 1 to reject; returns 0 to keep.
  //

  int  REJECT = 0 ;
  int  PS0, PS1;
  double Xisn, XPS1;
  char fnam[] = "prescale_reject_biasCor" ;  (void)fnam;

  // --------------- BEGIN ------------

  if ( INPUTS.prescale_biasCor[1] > 1 ) {
    PS0  =  INPUTS.prescale_biasCor[0] ;
    PS1  =  INPUTS.prescale_biasCor[1] ;
    Xisn =  (double)isn ;
    XPS1 =  (double)PS1 ;
    if ( fmod(Xisn,XPS1) != PS0 ) { REJECT = 1 ; } 
  }

  
  // Aug 13 2025; check user option to scale z-dependent rate for Ia;
  //   non-SNIa are ignored here.
  if ( INPUTS.ZRATE_SCALE.nzbin > 0 ) {
    int EVENT_TYPE         = TABLEVAR->EVENT_TYPE ;
    int SIM_TEMPLATE_INDEX = (int)TABLEVAR->SIM_TEMPLATE_INDEX[isn] ;
    char *name             = TABLEVAR->name[isn] ;
    double ztrue           = TABLEVAR->SIM_ZCMB[isn] ;
    bool accept            = accept_zrate_scale(0, name, ztrue, EVENT_TYPE );
    bool is_snia           = (SIM_TEMPLATE_INDEX == 0);
    if ( is_snia && !accept ) { REJECT=1; } // scale only SNIa; all nonIa pass here
  }

  return(REJECT) ;

}  // end prescale_reject_biasCor


// ====================================================
int outside_biasCor_grid(int isn) {

  // Created Jun 2019
  // For 5D biasCor grid, 
  //  --> Returns 1 (reject) if z,x1, or c is outside the valid 
  //      grid range of the biasCor.
  // --> Returns 0 --> keep it.

  int  APPLY = 0 ;
  int  idsample, NZ;
  double z, x1, c, zmin, zmax ;
  char *name;
  char fnam[] = "outside_biasCor_grid";

  // -------------- BEGIN -------------

  if (INPUTS.opt_biasCor & MASK_BIASCOR_5D)       { APPLY = 1; }
  if (INPUTS.opt_biasCor & MASK_BIASCOR_1D5DCUT)  { APPLY = 1; }
  if ( APPLY == 0 ) { return(0); }

  z        = INFO_BIASCOR.TABLEVAR.zhd[isn];
  x1       = INFO_BIASCOR.TABLEVAR.fitpar[INDEX_s][isn];
  c        = INFO_BIASCOR.TABLEVAR.fitpar[INDEX_c][isn];
  idsample = INFO_BIASCOR.TABLEVAR.IDSAMPLE[isn];
  name     = INFO_BIASCOR.TABLEVAR.name[isn];
  

  if ( idsample < 0 ) {
    sprintf(c1err,"Invalid idsample = %d ", idsample);
    sprintf(c2err,"isn=%d (SNID=%s)", isn, name);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  // make sure values are within grid
  NZ   = CELLINFO_BIASCOR[idsample].BININFO_z.nbin ;
  zmin = CELLINFO_BIASCOR[idsample].BININFO_z.lo[0] ;
  zmax = CELLINFO_BIASCOR[idsample].BININFO_z.hi[NZ-1] ;
  if ( z  < zmin ) { return INDEX_z ; }
  if ( z  > zmax ) { return INDEX_z ; }

  if ( x1 < BIASCOR_MINVAL_LCFIT[INDEX_s]  ) { return INDEX_s; }
  if ( x1 > BIASCOR_MAXVAL_LCFIT[INDEX_s]  ) { return INDEX_s; }

  if ( c  < BIASCOR_MINVAL_LCFIT[INDEX_c]   ) { return INDEX_c; }
  if ( c  > BIASCOR_MAXVAL_LCFIT[INDEX_c]   ) { return INDEX_c; }

  return(0) ;

} // end outside_biasCor_grid





// ********************************************
void parse_parFile(char *parFile ) {

  // April 19, 2010 RK
  // parse file with SALT2mu parameter options
  // (Note: this is NOT the fitres file with SALT2 fit parameters)
  //
  // Apr 12, 2011 RK - read 120 chars intead of 80
  // Apr 16, 2016 RK - read 400 chars instead of 120 to handle long
  //                   file names after a "FITOPT:" key.
  //
  // Apr 27 2021: remove SKIP on colon to allow colon in comment field
  // Mar 27 2023: call remove_comment(line)

  FILE *fdef;
  bool YAML;  
  char *sptr ;
  char fnam[] = "parse_parFile" ;

  // ------------------ BEGIN --------------

  if ( strstr(parFile,"cat_only") != NULL ) 
    { parse_cat_only(parFile); return; }

#ifdef USE_SUBPROCESS
  if ( strcmp(parFile,"SUBPROCESS_HELP") == 0 )  { SUBPROCESS_HELP(); }
#endif

  // allow for some null options to skip reading file
  if ( strcmp(parFile,"NULL")  == 0 ) return;
  if ( strcmp(parFile,"null")  == 0 ) return;
  if ( strcmp(parFile,"BLANK") == 0 ) return;
  
  if ( strcmp(parFile,STRINGMATCH_KEY_DUMP) == 0 ) {
    // prepare to dump all valid keys and quit.
    uniqueOverlap(STRINGMATCH_KEY_DUMP,"SALT2mu-input file"); 
    sprintf(parFile,"%s/SURVEY.DEF", PATH_SNDATA_ROOT);
    INPUTS.KEYNAME_DUMPFLAG = true ;
  }
  else {
    // normal init to read each key, and to abort on duplicate keys
    uniqueOverlap(STRINGMATCH_INIT,"SALT2mu-input file"); 
  }

  // Look for a file of default options
  fdef = fopen(parFile,"rt");
  check_file_pointer(fdef, parFile, "rt", fnam);


  fprintf(FP_STDOUT,
	  "Reading SALT2mu parameter-input file '%s' : \n",  parFile);

  char line[MXCHAR_LINE];
  YAML = false;

  while (fgets(line,MXCHAR_LINE,fdef)) {

    if ( strlen(line) < 3 )       { continue ; }  
    if ( !YAML && commentchar(line) == 1 ) { continue ; } // see sntools.c

    // remove comment after key/value, but be careful not to remove
    // #ENDYAML by checking hash starting at 3rd char.
    remove_comment(&line[2]); 

    sptr = strtok(line,"\n");
    
    // July 24 2020: skip YAML CONFIG 
    if ( strcmp(sptr,"CONFIG:")    == 0    ) { YAML = true  ; }
    if ( strstr(sptr,"END_YAML")   != NULL ) { YAML = false ; }
    if ( strstr(sptr,"END_CONFIG") != NULL ) { YAML = false ; }
    if ( strstr(sptr,"CONFIG_END") != NULL ) { YAML = false ; }
    if ( YAML ) { continue; }

    ppar(sptr); // pass entire line
  }

  fprintf(FP_STDOUT,"\n");
  fclose(fdef);
  
  if ( INPUTS.KEYNAME_DUMPFLAG ) { happyend(); }

  return ;

} // end  of parse_parFile


// **************************************
void override_parFile(int argc, char **argv) {

  // April 23, 2012 by R.Kessler
  // Moved from MAIN
  //
  // Read command-line arguments and override input file.
  //
  // Jan 15 2018: bug fix to work with CUTWIN; see i+=3
  // May 15 2019: increase item & line size to allow for
  //              comma-separated simfile_biascor
  //
  // Aug 6 2019: item[MXCHAR_LINE] -> *item, and remove obsolete
  //             abort on more than 200 characters.

  int  ntmp, i, found ;
  char *item, tmpLine[256];
  char fnam[] = "override_parFile";

  // ---------- BEGIN ------------

  ntmp = 0;
  fprintf(FP_STDOUT, "\n Parse command-line options: \n");
  uniqueOverlap("INIT","SALT2mu command-line override");
  
  for (i=2; i < argc; ++i) {

    item = argv[i];
    ntmp++;

    if ( !strncmp(item,"CUTWIN",6) ) {  // allow CUTWIN(option)
      bool IS_NONE = ( strcmp(argv[i+1],"NONE")==0 ) ;
      // glue together 4 contiguous words into one string
      if ( IS_NONE ) {
	sprintf(tmpLine,"%s %s", argv[i],argv[i+1] ) ; // do not apply CUTWIN
	i += 1;
      }
      else {
	sprintf(tmpLine,"%s %s %s %s", 
		argv[i],argv[i+1],argv[i+2],argv[i+3] ) ;
	i += 3 ; 
      }
      found = ppar(tmpLine);
    }
    else {
      found = ppar(item);
    }

    if ( found == 0 ) {
      sprintf(c1err,"Invalid command-line override:");
      sprintf(c2err,"%s", item);
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }

  } // end i loop 

  if ( ntmp > 0 ) 
    { fprintf(FP_STDOUT, "\n"); }
  else 
    { fprintf(FP_STDOUT,
	      " None found. Use all options from parameter-input file.\n"); 
    }

} // end of override_parFile


// ********************************************
int ppar(char* item) {
  // Parses command line or input files
  // Dec 08, 2014 - read new zVARNAME
  // Aug 22, 2016 - call remove_quote
  // Apr 17, 2017 - return(1) if item is found; 0 otherwise
  // Jun 18, 2018 - fix INPUTS.ipar for H11 option
  // Apr 10, 2019 - replace !strcmp with uniqueOverlap function
  //                which aborts on duplicate key.
  //
  // Oct 14 2020: refactor to use parse_commaSepList utility
  //
  // Aug 05 2026 TZ Tang: repoint alpha1= alias to p24 (broken alpha) and add
  //              new dalpha_dz= and dbeta_dz= aliases for p3 and p4.
  //
  int  ipar, len, ikey, ntmp, MEMC ;
  char key[MXCHAR_VARNAME], *s, tmpString[60];
  char fnam[] = "ppar" ;

  // --------- BEGIN ----------
  
  if ( !INPUTS.KEYNAME_DUMPFLAG ) 
    { fprintf(FP_STDOUT, " Parse '%s' \n",item);  fflush(FP_STDOUT); }

  if ( uniqueOverlap(item,"prefix=") )
    { sscanf(&item[7],"%s",INPUTS.PREFIX); return(1); }

  // - - - 
  if ( uniqueOverlap(item,"catfile_out=") ) {  // legacy key name
    s = INPUTS.cat_file_out ;
    sscanf(&item[12],"%s",s); remove_quote(s); return(1);
  }
  if ( uniqueOverlap(item,"cat_file_out=") ) {
    s = INPUTS.cat_file_out ;
    sscanf(&item[13],"%s",s); remove_quote(s); return(1);
  }

  if ( uniqueOverlap(item,"cutwin_only") ) {
    INPUTS.cutwin_only = true; return(1);
  }

  // Aug 2020: check for flag to write YAML formatted output; 
  // intended for submit_batch_jobs
  if ( uniqueOverlap(item,"write_yaml=") ) {
    sscanf(&item[11],"%d", &INPUTS.write_yaml);  return(1);
  }

  if ( uniqueOverlap(item,"write_csv=") ) {
    sscanf(&item[10],"%d", &INPUTS.write_csv);  return(1);
  }

  if ( uniqueOverlap(item,"write_chi2grid=") ) {
    sscanf(&item[15],"%d", &INPUTS.write_chi2grid);  return(1);
  }

  // - - - - July 2023: check for model_lcfit that is not SALT2 - - - - - 
  if ( uniqueOverlap(item,"model_lcfit=") ) {
    sscanf(&item[12],"%s", INPUTS.model_lcfit);  return(1);
  }

  // - - - -

#ifdef USE_SUBPROCESS
  if ( uniqueOverlap(item,"SUBPROCESS_HELP") ) {
    SUBPROCESS_HELP();
  }
  if ( uniqueOverlap(item,"SUBPROCESS_FILES=") ) {
    SUBPROCESS_MALLOC_INPUTS(+1);
    s = SUBPROCESS.INPUT_FILES ; // comma-sep list of INPFILE,OUTFILE
    SUBPROCESS.USE = true ;
    sscanf(&item[17],"%s",s); remove_quote(s); return(1);
  }
  if ( uniqueOverlap(item,"SUBPROCESS_VARNAMES_GENPDF=") ) {
    s = SUBPROCESS.INPUT_VARNAMES_GENPDF_STRING ; // comma-sep list of varnames
    sscanf(&item[27],"%s",s); remove_quote(s); return(1);
  }
  if ( uniqueOverlap(item,"SUBPROCESS_SIMREF_FILE=") ) {
    s = SUBPROCESS.INPUT_SIMREF_FILE ; // Name/location of input file used to generate sim reference 
    sscanf(&item[23],"%s",s); remove_quote(s); return(1);
  }
  if ( uniqueOverlap(item,"SUBPROCESS_CID_REWGT_DUMP=") ) {
    s = SUBPROCESS.INPUT_CID_REWGT_DUMP ; // comma-sep list of SNIDs
    sscanf(&item[26],"%s",s); remove_quote(s); return(1);
  }
  if ( uniqueOverlap(item,"SUBPROCESS_ISEED=") ) {
    sscanf(&item[17], "%d", &SUBPROCESS.INPUT_ISEED ); return(1);
  }
  if ( uniqueOverlap(item,"SUBPROCESS_STDOUT_CLOBBER=") ) {
    sscanf(&item[26], "%d", &SUBPROCESS.STDOUT_CLOBBER );  return(1);
  }
  if ( uniqueOverlap(item,"SUBPROCESS_NEVT_SIM_PRESCALE=") ) {
    sscanf(&item[29], "%d", &SUBPROCESS.NEVT_SIM_PRESCALE ); return(1);
  }
  if (  !strncmp(item,"SUBPROCESS_OUTPUT_TABLE=",24) ) {
    int N = SUBPROCESS.N_OUTPUT_TABLE ;
    sscanf(&item[24], "%s", SUBPROCESS.INPUT_OUTPUT_TABLE[N] ); 
    s = SUBPROCESS.INPUT_OUTPUT_TABLE[N]; remove_quote(s);
    //printf(" xxx %s: N_OUTPUT_TABLE = %d  VARDEF = '%s' \n", 
    //	   fnam, N, SUBPROCESS.INPUT_OUTPUT_TABLE[N] ); 
    SUBPROCESS.N_OUTPUT_TABLE++ ;
    return(1) ;
  }
  if ( uniqueOverlap(item,"SUBPROCESS_OPTMASK=") ) {
    sscanf(&item[19], "%d", &SUBPROCESS.INPUT_OPTMASK ); return(1);
  }

#endif

  if ( uniqueOverlap(item,"cutmask_write=") )
    { sscanf(&item[14],"%i", &INPUTS.cutmask_write ); return(1); }

  if ( uniqueOverlap(item,"write_biascor=") )
    { sscanf(&item[14],"%i", &INPUTS.write_biascor ); return(1); }
  if ( uniqueOverlap(item,"write_ccprior=") )
    { sscanf(&item[14],"%i", &INPUTS.write_ccprior ); return(1); }

  if ( uniqueOverlap(item,"minos=") ) 
    { sscanf(&item[6],"%i", &INPUTS.minos ); return(1); }

  if ( uniqueOverlap(item,"minos2=") ) 
    { sscanf(&item[7],"%i", &INPUTS.minos2 ); return(1); }  


  // - - - - - -
  // allow two different keys for data file name
  char keyList_data[2][12] = { "file=", "datafile=" } ;
  for ( ikey=0; ikey < 2; ikey++ ) {
    len = strlen( keyList_data[ikey] );
    if ( uniqueOverlap(item,keyList_data[ikey]) ) {

      if ( strlen(item) > MXCHAR_DATAFILE_STRING ) {
	sprintf(c1err,"'%s' arg length=%lu exceeds bound of %d",
		keyList_data[ikey], strlen(item), MXCHAR_DATAFILE_STRING);
	sprintf(c2err,"Reduce size of arg or increase MXCHAR_DATAFILE_STRING");
	errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
      }

      sprintf(INPUTS.dataFile_string,"%s", &item[len]); // save for error msg
      parse_commaSepList("DATAFILE", &item[len], MXFILE_DATA, MXCHAR_FILENAME, 
			 &INPUTS.nfile_data, &INPUTS.dataFile );
      
      return(1);
    }
  }

  if ( uniqueOverlap(item,"datafile_override=") ) {
    parse_commaSepList("DATAFILE_OVERRIDE", &item[18], 
		       MXFILE_BIASCOR, MXCHAR_FILENAME, 
		       &INPUTS.nfile_data_override, &INPUTS.dataFile_override);
    if ( IGNOREFILE(INPUTS.dataFile_override[0]) ) 
      { INPUTS.nfile_data_override = 0; }

    return(1);
  }

  // - - - - - - - 
  // allow two different keys to define biasCor file name
  char keyList_biasCor[2][20] = { "simfile_bias=", "simfile_biascor=" } ;
  for ( ikey=0; ikey < 2; ikey++ ) {
    len = strlen( keyList_biasCor[ikey] );
    if ( uniqueOverlap(item,keyList_biasCor[ikey]) ) {

      // save biasCor arg in case simfile_ccprior = 'same'
      print_debug_malloc(+2,fnam);
      MEMC = ( strlen(item) + 10 ) * sizeof(char) ;
      INPUTS.simFile_biasCor_arg = (char*) malloc(MEMC);
      sprintf(INPUTS.simFile_biasCor_arg, "%s", &item[len]);

      if ( IGNOREFILE(&item[len]) ) {
	// enable turning off bias cor with e.g., simfile_biascor=NONE
	INPUTS.nfile_biasCor = 0 ;
	INPUTS.opt_biasCor   = 0 ;
      }
      else {
	parse_commaSepList("SIMFILE_BIASCOR", &item[len], 
			   MXFILE_BIASCOR, MXCHAR_FILENAME, 
			   &INPUTS.nfile_biasCor, &INPUTS.simFile_biasCor );
      }
      return(1);
    }
  }

  // - - - - - - 
  if ( uniqueOverlap(item,"prescale_biascor=") ) 
    { parse_prescale_biascor(&item[17],0); return(1); }
 
  if ( uniqueOverlap(item,"opt_biascor=")  )
    { sscanf(&item[12],"%d", &INPUTS.opt_biasCor);   return(1); }

  if ( uniqueOverlap(item,"sigmb_biascor=") )  // legacy name (9/2016)
    { sscanf(&item[14],"%le", &INPUTS.sigint_biasCor); return(1); }

  if ( uniqueOverlap(item,"sigint_biascor=")  )
    { sscanf(&item[15],"%le", &INPUTS.sigint_biasCor); return(1); }

  if ( uniqueOverlap(item,"snrmin_sigint_biascor=")  )
    { sscanf(&item[22],"%le", &INPUTS.snrmin_sigint_biasCor); return(1); }

  // allow two different keys for fieldgroup_biascor
  if ( uniqueOverlap(item,"fieldsplit_biascor=")  ) { // legacy name
    s=INPUTS.fieldGroup_biasCor ;
    sscanf(&item[19],"%s",s); remove_quote(s);
    return(1);
  }
  if ( uniqueOverlap(item,"fieldgroup_biascor=") ||
       uniqueOverlap(item,"fieldGroup_biascor=")     ) {
    s=INPUTS.fieldGroup_biasCor ;  
    sscanf(&item[19],"%s",s); remove_quote(s);
    return(1);
  }

  if ( uniqueOverlap(item,"fieldlist_biascor=") ||
       uniqueOverlap(item,"fieldList_biascor=")   ) {
    s=INPUTS.fieldList_biasCor ;  
    sscanf(&item[18],"%s",s); remove_quote(s);
    return(1);
  }

  if ( uniqueOverlap(item,"surveygroup_biascor_abortflag=")  ) {
    sscanf(&item[30],"%d", &INPUTS.surveyGroup_biasCor_abortFlag); 
    return(1);
  }
  if ( uniqueOverlap(item,"surveygroup_biascor=")  ||
       uniqueOverlap(item,"surveyGroup_biascor=")  ) {
    s=INPUTS.surveyGroup_biasCor ; 
    sscanf(&item[20],"%s",s); remove_quote(s);
    return(1);
  }

  if ( uniqueOverlap(item,"surveylist_nobiascor=")  ) {
    s=INPUTS.surveyList_noBiasCor ;
    sscanf(&item[21],"%s",s); remove_quote(s); 
    return(1);
  }

  if ( uniqueOverlap(item,"interp_biascor_logmass=")  )
    { sscanf(&item[23],"%d", &INPUTS.interp_biascor_logmass);  return(1); }

  if ( uniqueOverlap(item,"sigma_cell_biascor=") ) 
    { sscanf(&item[19],"%le", &INPUTS.sigma_cell_biasCor); return(1); }

  if ( uniqueOverlap(item,"min_per_cell_biascor=") ) 
    { sscanf(&item[21],"%d", &INPUTS.min_per_cell_biasCor); return(1); }
  
  // -------- CC prior ------------
  if ( uniqueOverlap(item,"simfile_ccprior=") )   { 
    parse_simfile_CCprior(&item[16]); 
    return(1);  
  }

  if ( uniqueOverlap(item,"opt_ccprior=") ) 
    { sscanf(&item[12],"%d", &INPUTS.opt_ccprior); return(1); }

  if ( uniqueOverlap(item,"dmubin_ccprior=") ) 
    { sscanf(&item[15],"%le", &INPUTS.dmubin_ccprior); return(1); }


  if ( uniqueOverlap(item,"nzbin_ccprior=")) 
    { sscanf(&item[14],"%i", &INPUTS.nzbin_ccprior); return(1); }

  if ( uniqueOverlap(item,"nsbin_ccprior=")) 
    { sscanf(&item[14],"%i", &INPUTS.nsbin_ccprior); return(1); }

  if ( uniqueOverlap(item,"ncbin_ccprior=")) 
    { sscanf(&item[14],"%i", &INPUTS.ncbin_ccprior); return(1); }

  if ( uniqueOverlap(item,"varname_pIa=")  ) {
    s = INPUTS.varname_pIa ; 
    sscanf(&item[12],"%s",s); remove_quote(s);  return(1);
  }


  if ( uniqueOverlap(item,"append_varname_missing=")  ) {
    s = INPUTS.append_varname_missing ;    s[0]=0; // clobber default
    sscanf(&item[23],"%s",s); remove_quote(s);  return(1);
  }

  if ( uniqueOverlap(item,"force_pIa=")  ) { 
    sscanf(&item[10],"%s", tmpString); 
    if ( strcmp(tmpString,"perfect")==0 || strcmp(tmpString,"PERFECT")==0 )
      { INPUTS.perfect_pIa = true ;  INPUTS.ipar[IPAR_scalePCC]=0; }
    else
      { sscanf(tmpString, "%le", &INPUTS.force_pIa); }
    return(1);  
  }

  if ( uniqueOverlap(item,"typeIa_ccprior=") ) 
    { sscanf(&item[15],"%d", &INPUTS.typeIa_ccprior); return(1); } 

  if ( uniqueOverlap(item,"type_list_probcc0=") ) 
    { sscanf(&item[18],"%s",INPUTS_PROBCC_ZERO.str_type_list); return(1); } 
  if ( uniqueOverlap(item,"idsurvey_list_probcc0=") ) 
    { sscanf(&item[22],"%s",INPUTS_PROBCC_ZERO.str_idsurvey_list); return(1);} 

  if ( uniqueOverlap(item,"bins="))  // obsolete, but still allowed (use nzbin)
    { sscanf(&item[5],"%i",&INPUTS.nzbin); return(1); }
  if ( uniqueOverlap(item,"nzbin=")) 
    { sscanf(&item[6],"%i",&INPUTS.nzbin); return(1); }
  if ( uniqueOverlap(item,"nlogzbin=")) 
    { sscanf(&item[9],"%i",&INPUTS.nlogzbin); return(1); }
  if ( uniqueOverlap(item,"powzbin=")) 
    { parse_powzbin(&item[8]); return(1); }  
  if ( uniqueOverlap(item,"zbinuser=")) 
    { sscanf(&item[9],"%s", INPUTS.zbinuser); return(1); }

  if ( uniqueOverlap(item,"blindpar")) 
    { parse_blindpar(item); return(1); }

  if ( uniqueOverlap(item,"min_per_zbin=")) 
    { sscanf(&item[13],"%i", &INPUTS.min_per_zbin); return(1); }

  if ( uniqueOverlap(item,"zVARNAME=")) {
    s=INPUTS.varname_z;    sscanf(&item[9],"%s",s); remove_quote(s); 
    return(1);
  }

  if ( uniqueOverlap(item,"varname_z=")) { 
    s=INPUTS.varname_z ;  sscanf(&item[10],"%s",s); remove_quote(s); 
    return(1);
  }

  if ( uniqueOverlap(item,"varname_gamma=") ) {
    s=INPUTS.varname_gamma;  sscanf(&item[14],"%s",s); remove_quote(s); 
    return(1);
  }

  if ( uniqueOverlap(item,"zmin=")) 
    { sscanf(&item[5],"%le",&INPUTS.zmin) ; return(1); }
  if ( uniqueOverlap(item,"zmax=")) 
    { sscanf(&item[5],"%le",&INPUTS.zmax) ; return(1); }

  if ( uniqueOverlap(item,"x1min=")) 
    { sscanf(&item[6],"%le",&INPUTS.x1min); return(1); }
  if ( uniqueOverlap(item,"x1max="))  
    { sscanf(&item[6],"%le",&INPUTS.x1max); return(1); }

  if ( uniqueOverlap(item,"thetamin=")) 
    { sscanf(&item[9],"%le",&INPUTS.thetamin); return(1); }
  if ( uniqueOverlap(item,"thetamax="))  
    { sscanf(&item[9],"%le",&INPUTS.thetamax); return(1); }

  if ( uniqueOverlap(item,"cmin="))  
    { sscanf(&item[5],"%le",&INPUTS.cmin); return(1); }
  if ( uniqueOverlap(item,"cmax="))  
    { sscanf(&item[5],"%le",&INPUTS.cmax); return(1); }

  if ( uniqueOverlap(item,"avmin="))  
    { sscanf(&item[6],"%le",&INPUTS.avmin); return(1); }  // Nov 6 2025
  if ( uniqueOverlap(item,"avmax="))  
    { sscanf(&item[6],"%le",&INPUTS.avmax); return(1); }


  if ( uniqueOverlap(item,"logmass_min="))  
    { sscanf(&item[12],"%le",&INPUTS.logmass_min); return(1); }
  if ( uniqueOverlap(item,"logmass_max="))  
    { sscanf(&item[12],"%le",&INPUTS.logmass_max); return(1); }
  if ( uniqueOverlap(item,"nbin_logmass="))  
    { sscanf(&item[13],"%d",&INPUTS.nbin_logmass); return(1); }

  //  if ( uniqueOverlap(item,"chi2max="))
  //  { sscanf(&item[80,"%le",&INPUTS.chi2max); return(1); }

  if ( uniqueOverlap(item,"opt_chi2max="))
    { sscanf(&item[12],"%d", &INPUTS.opt_chi2max); return(1); }

  if ( !strncmp(item,"chi2max",7) )  // multiple chi2max keys allowed
    { parse_chi2max(item); return(1); }

  if ( uniqueOverlap(item,"maxerr_abort_x0="))  
    { sscanf(&item[16],"%le",&INPUTS.maxerr_abort_x0); return(1); }
  if ( uniqueOverlap(item,"maxerr_abort_x1="))  
    { sscanf(&item[16],"%le",&INPUTS.maxerr_abort_x1); return(1); }
  if ( uniqueOverlap(item,"maxerr_abort_c="))  
    { sscanf(&item[15],"%le",&INPUTS.maxerr_abort_c); return(1); }
  

  if ( uniqueOverlap(item,"sig1="))  
    { sscanf(&item[5],"%lf",&INPUTS.sigmB);return(1); }
  if ( uniqueOverlap(item,"sig2="))  
    { sscanf(&item[5],"%lf",&INPUTS.sigx1); return(1); }
  if ( uniqueOverlap(item,"sig3="))  
    { sscanf(&item[5],"%lf",&INPUTS.sigc); return(1); }
  if ( uniqueOverlap(item,"xi01="))  
    { sscanf(&item[5],"%lf",&INPUTS.xi01); return(1); }
  if ( uniqueOverlap(item,"xi0c="))  
    { sscanf(&item[5],"%lf",&INPUTS.xi0c); return(1); }
  if ( uniqueOverlap(item,"xi1c="))  
    { sscanf(&item[5],"%lf",&INPUTS.xi1c); return(1); }

  if ( uniqueOverlap(item,"sigint_fix="))  { 
    s = INPUTS.sigint_fix ;
    sscanf(&item[11],"%s", INPUTS.sigint_fix);  remove_quote(s); 
    return(1); 
  }

  if ( uniqueOverlap(item,"sigmB=")) 
    { sscanf(&item[6],"%lf",&INPUTS.sigmB); return(1); }
  if ( uniqueOverlap(item,"sigmb=")) 
    { sscanf(&item[6],"%lf",&INPUTS.sigmB); return(1); }

  if ( uniqueOverlap(item,"sigint_step1=")) 
    { sscanf(&item[13],"%lf",&INPUTS.sigint_step1); return(1); }
  if ( uniqueOverlap(item,"dchi2red_dsigint=")) 
    { sscanf(&item[17],"%lf",&INPUTS.dchi2red_dsigint); return(1); }

  if ( uniqueOverlap(item,"sigx1=")) 
    { sscanf(&item[5],"%lf",&INPUTS.sigx1); return(1); }
  if ( uniqueOverlap(item,"sigc="))  
    { sscanf(&item[5],"%lf",&INPUTS.sigc); return(1); }

  if ( !strncmp(item,"ZPOLY_",6) )  // multiple ZPOLY keys allowed
    { INPUTS.zpolyflag = 1;  parse_ZPOLY_COVMAT(item); return(1); } 

  if ( !strncmp(item,"CUTWIN",6) )  { // multiple CUTWIN keys allowed    
    parseLine_SELECT_VAR(item, "CUTWIN", 2, &INPUTS.SELECT_CUTWIN );
    return(1);
  }

  if ( !strncmp(item,"PARSHIFT",8) )  { // multiple PARSHIFT keys allowed
    parseLine_SELECT_VAR(item, "PARSHIFT", 1, &INPUTS.SELECT_PARSHIFT );
    return(1);
  }

  if ( uniqueOverlap(item,"fieldlist=") ) 
    { parse_FIELDLIST_SELECT(&item[10]); return(1); } 


  if ( uniqueOverlap(item,"select_trueIa=") ) 
    { sscanf(&item[14], "%d", &INPUTS.select_trueIa );  return(1); } 

  if ( uniqueOverlap(item,"force_realdata=") ) 
    { sscanf(&item[15], "%d", &INPUTS.force_realdata );  return(1); } 

  if ( uniqueOverlap(item,"zspec_errmax_idsample=") ) 
    { sscanf(&item[22], "%le", &INPUTS.zspec_errmax_idsample );  return(1); } 

  if ( uniqueOverlap(item,"zphot_shift=") ) 
    { sscanf(&item[12], "%le", &INPUTS.zphot_shift);  return(1); } 

  if ( uniqueOverlap(item,"cid_select_file=") )  {  
    parse_commaSepList("CID_SELECT_FILE", &item[16], 6, MXCHAR_FILENAME, 
		       &INPUTS.ncidFile_data, &INPUTS.cidFile_data );
    INPUTS.acceptFlag_cidFile_data = +1;   return(1); 
  }

  if ( uniqueOverlap(item,"izbin_from_cid_file=") ) 
    { sscanf(&item[19], "%d", &INPUTS.izbin_from_cidFile );  return(1); } 

  if ( uniqueOverlap(item,"cid_reject_file=") ) {
    parse_commaSepList("CID_REJECT_FILE", &item[16], 6, MXCHAR_FILENAME, 
		       &INPUTS.ncidFile_data, &INPUTS.cidFile_data );
    INPUTS.acceptFlag_cidFile_data = -1; return(1); 
  }



  if ( uniqueOverlap(item,"sntype=") ) {    // allow old name
    parse_select_IDLIST("sntype", &item[7], 
			&INPUTS.SNTYPE_SELECT) ; 
  }

  if ( uniqueOverlap(item,"sntype_select=") ) { 
    parse_select_IDLIST("sntype_select", &item[14], 
			&INPUTS.SNTYPE_SELECT) ; 
    return(1);
  }
    
  if ( uniqueOverlap(item,"idsurvey_select=") )  { 
    parse_select_IDLIST("idsurvey_select", &item[16], 
			&INPUTS.IDSURVEY_SELECT) ;
    return(1);
  }

  if ( uniqueOverlap(item,"idsample_select=") )  { 
    parse_select_IDLIST("idsample_select", &item[16], 
			&INPUTS.IDSAMPLE_SELECT) ;
    return(1);
  }


  if ( uniqueOverlap(item,"nmax=") ) {
    s = INPUTS.nmaxString ;
    sscanf(&item[5],"%s",s);  remove_quote(s); return(1); } 

  if ( uniqueOverlap(item,"host_logmass_split="))  {
    sprintf(c1err,"Input host_logmass_split is obsolete !");
    sprintf(c2err,"Use p7 and u7 instead.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }


  // read initial values for parameters in fit
  for(ipar=1; ipar < MXCOSPAR; ipar++ ) {
    sprintf(key,"p%d=", ipar); len=strlen(key);
    if ( uniqueOverlap(item,key)) 
      { sscanf(&item[len],"%lf",&INPUTS.parval[ipar]); return(1); }
  }

  // read alternate names for p%d params
  if ( uniqueOverlap(item,"alpha0="))
    { sscanf(&item[7],"%lf",&INPUTS.parval[1]); return(1); }
  if ( uniqueOverlap(item,"beta0="))
    { sscanf(&item[6],"%lf",&INPUTS.parval[2]); return(1); }
  // alpha1 renamed Aug 2026: alias follows the fitted-par name, so it now
  // points at p24 (broken-alpha second slope); p3 is now dalpha_dz.
  if ( uniqueOverlap(item,"alpha1="))
    { sscanf(&item[7],"%lf",&INPUTS.parval[24]); return(1); }
  if ( uniqueOverlap(item,"x1_cen="))
    { sscanf(&item[7],"%lf",&INPUTS.parval[26]); return(1); }
  if ( uniqueOverlap(item,"x1_tau="))
    { sscanf(&item[7],"%lf",&INPUTS.parval[27]); return(1); }
  if ( uniqueOverlap(item,"dalpha_dz="))
    { sscanf(&item[10],"%lf",&INPUTS.parval[3]); return(1); }
  if ( uniqueOverlap(item,"dbeta_dz="))
    { sscanf(&item[9],"%lf",&INPUTS.parval[4]); return(1); }
  if ( uniqueOverlap(item,"beta1="))
    { sscanf(&item[6],"%lf",&INPUTS.parval[4]); return(1); } // legacy name for dbeta_dz
  if ( uniqueOverlap(item,"OL=")) 
    { sscanf(&item[3],"%lf",&INPUTS.parval[9]); return(1); }
  if ( uniqueOverlap(item,"Ok=")) 
    { sscanf(&item[3],"%lf",&INPUTS.parval[10]); return(1); }
  if ( uniqueOverlap(item,"w="))  
    { sscanf(&item[2],"%lf",&INPUTS.parval[11]); return(1); }
  if ( uniqueOverlap(item,"wa=")) 
    { sscanf(&item[3],"%lf",&INPUTS.parval[12]); return(1); }
  if ( uniqueOverlap(item,"scalePCC=")) 
    { sscanf(&item[9],"%lf",&INPUTS.parval[13]); return(1); }
  if ( uniqueOverlap(item,"sigint=")) 
    { sscanf(&item[7],"%lf",&INPUTS.parval[14]); return(1); }
  if ( uniqueOverlap(item,"alphaHost=")) 
    { sscanf(&item[10],"%lf",&INPUTS.parval[15]); return(1); }
  if ( uniqueOverlap(item,"betaHost=")) 
    { sscanf(&item[9],"%lf",&INPUTS.parval[16]); return(1); }

  // Feb 2023: read option to use polynomial(z) for muref instead of LCDM
  // computed from OM,w
  if ( uniqueOverlap(item,"muref_zpoly=")) {
    sscanf(&item[12],"%s", tmpString); 
    parse_GENPOLY(tmpString, "MUREF(z)", &INPUTS.GENPOLY_MUREF, fnam );
    return(1);
  }

  // ---

  // read initial step sizes for parameters in fit
  for(ipar=1; ipar < MXCOSPAR; ipar++ ) {
    sprintf(key,"s%d=", ipar); len=strlen(key);
    if ( uniqueOverlap(item,key)) 
      { sscanf(&item[len],"%lf",&INPUTS.parstep[ipar]); return(1); }
  }


  // read integer flag to fix or float each param
  for(ipar=1; ipar < MXCOSPAR; ipar++ ) {
    sprintf(key,"u%d=", ipar); len=strlen(key);
    if ( uniqueOverlap(item,key)) 
      { sscanf(&item[len],"%i",&INPUTS.ipar[ipar]); return(1); }
  }

  // read param to fix all params (i.e., use SALT2mu as distance calculator)
  if ( uniqueOverlap(item,"fixpar_all=") ) 
      { sscanf(&item[11],"%i",&INPUTS.fixpar_all ); return(1); }
  
  if ( uniqueOverlap(item,"uM0="))   
    { sscanf(&item[4],"%i",&INPUTS.uM0); return(1); }
  if ( uniqueOverlap(item,"uzsim=")) 
    { sscanf(&item[6],"%i",&INPUTS.uzsim); return(1); }

  if ( uniqueOverlap(item,"blindflag=")) 
    { sscanf(&item[10],"%d",&INPUTS.blindFlag); return(1); }

  if ( uniqueOverlap(item,"h0=")) 
    { sscanf(&item[3],"%lf",&INPUTS.H0); return(1); }
  
  if ( uniqueOverlap(item,"uave="))  
    { sscanf(&item[5],"%i", &INPUTS.uave); return(1); }

  // ------------
  // check peculiar velocity error
  if ( uniqueOverlap(item,"zpecerr=")) 
    { sscanf(&item[8],"%lf",&INPUTS.zpecerr);  return(1);   }

  if ( uniqueOverlap(item,"vpecerr="))  { 
    sscanf(&item[8],"%lf",&INPUTS.zpecerr); 
    INPUTS.zpecerr /= LIGHT_km ;  return(1); 
  }


  sprintf(key,"zwin_vpec_check=");
  if ( uniqueOverlap(item,key)) { 
    sscanf(&item[16], "%s", tmpString) ;
    char **str_zwin;
    parse_commaSepList(key, tmpString, 2, 10, &ntmp, &str_zwin);
    sscanf(str_zwin[0], "%le", &INPUTS.zwin_vpec_check[0]);
    sscanf(str_zwin[1], "%le", &INPUTS.zwin_vpec_check[1]);
    return(1); 
  }

  if ( uniqueOverlap(item,"pecv=")) {  // LEGACY key
    legacyInput_abort(fnam, "KEY", "pecv", "zpecerr" ); 
  }

  // lensing term (Sep 2016)
  if ( uniqueOverlap(item,"lensing_zpar=") )
    { sscanf(&item[13],"%lf",&INPUTS.lensing_zpar);  return(1); }

  // ------------
  if ( uniqueOverlap(item,"sig1fit="))   // legacy key from JLM
    { sscanf(&item[8],"%i", &INPUTS.fitflag_sigmb); return(1); }
  if ( uniqueOverlap(item,"fitflag_sigmb="))  // new key from RK (Mar 2015)
    { sscanf(&item[14],"%i", &INPUTS.fitflag_sigmb); return(1); }

  if ( uniqueOverlap(item,"sig1tol=")) // legacy key from JLM
    { sscanf(&item[8],"%lf",&INPUTS.redchi2_tol); return(1); }
  if ( uniqueOverlap(item,"redchi2_tol="))  
    { sscanf(&item[12],"%lf",&INPUTS.redchi2_tol); return(1); }

  if ( uniqueOverlap(item,"prescale_simdata="))  
    { sscanf(&item[17],"%lf",&INPUTS.prescale_simData); return(1); }
  if ( uniqueOverlap(item,"simdata_prescale="))  // allow mental flip, Jan 2021
    { sscanf(&item[17],"%lf",&INPUTS.prescale_simData); return(1); }

  if ( uniqueOverlap(item,"prescale_simcc=")) 
    { sscanf(&item[15],"%lf",&INPUTS.prescale_simCC); return(1); }

  if ( uniqueOverlap(item,"prescale_simIa="))  
    { sscanf(&item[15],"%lf",&INPUTS.prescale_simIa); return(1); }
  if ( uniqueOverlap(item,"prescale_sim1a="))  // allow 1a or Ia
    { sscanf(&item[15],"%lf",&INPUTS.prescale_simIa); return(1); }

  if ( uniqueOverlap(item,"zrate_scale_file="))  // down-scale z-dependent rate for data and bcor
    { sscanf(&item[17],"%s", INPUTS.ZRATE_SCALE.file); return(1); }

  // misc.  
  if ( uniqueOverlap(item,"NDUMPLOG=")) 
    { sscanf(&item[9],"%d", &INPUTS.NDUMPLOG ); return(1); }

  if ( uniqueOverlap(item,"NSPLITRAN=")) 
    { sscanf(&item[10],"%d", &INPUTS.NSPLITRAN); return(1); }
  if ( uniqueOverlap(item,"JOBID_SPLITRAN=")) 
    { sscanf(&item[15],"%d", &INPUTS.JOBID_SPLITRAN); return(1); }

  if ( uniqueOverlap(item,"iflag_duplicate=")) 
    { sscanf(&item[16],"%d", &INPUTS.iflag_duplicate ); return(1); }

  if ( uniqueOverlap(item,"dumpflag_nobiascor=")) 
    { sscanf(&item[19],"%d", &INPUTS.ndump_nobiasCor ); return(1); }
  if ( uniqueOverlap(item,"ndump_nobiascor=")) 
    { sscanf(&item[16],"%d", &INPUTS.ndump_nobiasCor ); return(1); }

  if ( uniqueOverlap(item,"frac_warn_nobiascor=")) 
    { sscanf(&item[20],"%le", &INPUTS.frac_warn_nobiasCor ); return(1); }

  if ( uniqueOverlap(item,"snid_mucovdump=")) 
    { sscanf(&item[15],"%s", INPUTS.SNID_MUCOVDUMP); return(1); }

  if ( uniqueOverlap(item,"restore_sigz=")) 
    { sscanf(&item[13],"%d", &INPUTS.restore_sigz); return(1); }

  if ( uniqueOverlap(item,"restore_des5yr=")) 
    { sscanf(&item[15],"%d", &INPUTS.restore_des5yr); return(1); }

  if ( uniqueOverlap(item,"restore_sn_unite=")) 
    { sscanf(&item[17],"%d", &INPUTS.restore_sn_unite); return(1); }

  if ( uniqueOverlap(item,"restore_bug_sigint0="))
    { sscanf(&item[20],"%d", &INPUTS.restore_bug_sigint0); return(1); }  
    
  if ( uniqueOverlap(item,"restore_bug_muzerr="))
    { sscanf(&item[19],"%d", &INPUTS.restore_bug_muzerr); return(1); }
  if ( uniqueOverlap(item,"restore_bug_zmax_biascor="))
    { sscanf(&item[25],"%d", &INPUTS.restore_bug_zmax_biascor); return(1); }

  if ( uniqueOverlap(item,"restore_bug_mumodel_zhel="))
    { sscanf(&item[25],"%d", &INPUTS.restore_bug_mumodel_zhel); return(1); }

  if ( uniqueOverlap(item,"restore_bug_ccprior="))
    { sscanf(&item[20],"%d", &INPUTS.restore_bug_ccprior); return(1); }


  if ( uniqueOverlap(item,"dustflag_keep_sim_alpha="))
    { sscanf(&item[24],"%d", &INPUTS.dustflag_keep_sim_alpha); return(1); }

  if ( uniqueOverlap(item,"debug_flag=")) { 
    sscanf(&item[11],"%d", &INPUTS.debug_flag);
    return(1); 
  }

  if ( uniqueOverlap(item,"debug_malloc=")) { 
    sscanf(&item[13],"%d", &INPUTS.debug_malloc); 
    INPUTS.debug_malloc *= 2;  // must be >1 to take effect
    return(1); 
  }

  if ( uniqueOverlap(item,"check_duplicates_biascor=")) 
    { sscanf(&item[25],"%d", &INPUTS.check_duplicates_biasCor ); return(1); }

  if ( uniqueOverlap(item,"debug_mucovscale=")) 
    { sscanf(&item[17],"%d", &INPUTS.debug_mucovscale); return(1); }
  if ( uniqueOverlap(item,"nbinc_mucovscale="))
    { sscanf(&item[17],"%d", &INPUTS.nbinc_mucovscale); return(1); }
  if ( uniqueOverlap(item,"cidlist_debug_biascor=")) 
    { sscanf(&item[22],"%s", INPUTS.cidlist_debug_biascor); return(1); }

  if ( uniqueOverlap(item,"nthread=")) 
    { sscanf(&item[8],"%d", &INPUTS.nthread); return(1); }

  return(0);
  
} // end ppar

// **************************************************
void parse_cat_only(char *string_cat_only) {
  
  char fnam[]="parse_cat_only";

  // check for cat_only or cat_only/5 (where 5 = prescale)
  int LDMP=0;
  int OPT=0;
  

  INPUTS.cat_only = true ;


  // for exact cat_only match, exit with default PS=1

  // xxx  if ( strcmp(string_cat_only,"cat_only") == 0 ) { return; }
  if ( strstr(string_cat_only,"/") == NULL ) { return; }

  // check for prescale; e.g., cat_only/4.
  // Try python-like dictionary function parse_string_prescales

  STRING_DICT_DEF DICT_PRESCALE ;
  init_string_dict(&DICT_PRESCALE, "cat_only", 2);
 
  parse_string_prescales(string_cat_only, &DICT_PRESCALE);

  double ps = get_string_dict(OPT, "cat_only", &DICT_PRESCALE);

  INPUTS.cat_prescale = (int)ps;

  if ( LDMP ) {
    //printf("xxx %s: ps=%d",fnam,(int)ps);
    debugexit(fnam);
  }

} // end parse_cat_only

// **************************************************
void parse_simfile_CCprior(char *item) {

  // Created May 16 2019
  // Refactored Oct 2020 to use parse_commaSepList utility.
  // Parse comma-separate list of CCprior files names.
  //
  // Use item_local instead of item, so that we don't overwrite
  // input item and clobber other arguments.
  // 
  // Apr 11 2022: fix memory-overwrite bug related to MEMC value

  int debug_malloc = INPUTS.debug_malloc ;
  int MEMC;
  char *item_local;
  char fnam[]  = "parse_simfile_CCprior" ;

  // ------------------ BEGIN -----------------

  print_debug_malloc(+1*debug_malloc,fnam);

  // 9.28.2020:check "same" option
  if ( strcmp(item,"same") == 0 ) {
    MEMC        = sizeof(char) * (strlen(INPUTS.simFile_biasCor_arg)+10);
    item_local  = (char*) malloc(MEMC);
    sprintf(item_local, "%s",  INPUTS.simFile_biasCor_arg); 
    INPUTS.sameFile_flag_CCprior = true; 
  }
  else {
    MEMC       = sizeof(char) * (strlen(item)+10);
    item_local = (char*) malloc(MEMC);
    sprintf(item_local, "%s", item); 
  }

  parse_commaSepList("SIMFILE_CCPRIOR", item_local, 
		     MXFILE_CCPRIOR, MXCHAR_FILENAME, 
		     &INPUTS.nfile_CCprior, &INPUTS.simFile_CCprior );

  char *f0 = INPUTS.simFile_CCprior[0] ;
  if ( IGNOREFILE(f0) ) { 
    INPUTS.ipar[IPAR_scalePCC]  = 0 ; // make sure scalePCC is not floated
  }
  else {
    INFO_CCPRIOR.USE = 1;
    if ( strcmp(f0,"H11") == 0 ) { INFO_CCPRIOR.USEH11 =  1; }
  }

  print_debug_malloc(-1*debug_malloc,fnam);
  free(item_local);

  return ;

} // parse_simfile_CCprior


// **************************************************     
void parse_cidFile_data(int OPT, char *fileName) {

  // Refactored April 2022 to read IZBIN.
  // Read inpt fileName for list of CIDs to accept or reject 
  // based on
  //
  //    OPT > 0 -> list to accept
  //    OPT < 0 -> list to reject
  //
  // If IDSURVEY column exists, match by CID_SURVEY
  // If IZBIN column exists, store it for use with event syncing (Apr 2022)
  //
  // Feb 24 2025: if IDSURVEY & FIELD exist, match with CID_IDSURVEY_FIELD
  //              (previously, FIELD was not present)
  //
  // Nov 2026: fileName can be text or NPZ format (see ISFILE_NPZ).
  //           NPZ is always a table with CID column; text is read
  //           in match_cidlist_init (sntools.c).
  //

  int  ncid, IVAR_IZBIN, ICAST, IFILE ;

  int  OPTMASK_MATCH = 7;  //match CID_IDSURVEY_FIELD
  char id_name[28], VARLIST_STORE[60]="" ;
  char fnam[] = "parse_cidFile_data" ;

  int use_izbin = INPUTS.izbin_from_cidFile ;

  // ------------- BEGIN ------------

  bool IS_NPZ = ISFILE_NPZ(fileName);
  fprintf(FP_STDOUT, "  %s for\n\t %s  (format=%s)\n",  
	  fnam, fileName, IS_NPZ ? "NPZ" : "TEXT" ); 
  fflush(FP_STDOUT);


  if ( use_izbin ) { sprintf(VARLIST_STORE,"%s", VARNAME_IZBIN);  }

  // NOTE: OPTMASK_MATCH->1 in this function if IDSURVEY column doesnt exist
  ncid = match_cidlist_init(fileName, &OPTMASK_MATCH, VARLIST_STORE); 

  // set logical if IZBIN was found.
  if ( use_izbin ) {
    IVAR_IZBIN = IVAR_VARNAME_AUTOSTORE(VARNAME_IZBIN, &ICAST, &IFILE);
    if ( IVAR_IZBIN >=0 ) { INFO_DATA.USE_IZBIN_from_CIDFILE = true; }
  }


  // - - - - - - - - 
  // D.Brout Jun 2021
  if ( OPTMASK_MATCH  == 1 ) {
    // legacy file with only CIDs and nothing else (unformatted file)
    INPUTS.match_on_cid_idsurvey_field = false;
    INPUTS.match_on_cid_idsurvey       = false;
    INPUTS.match_on_cid_only           = true;
    sprintf(id_name,"CID");
  }
  else {
    // default
    INPUTS.match_on_cid_idsurvey_field = true;
    INPUTS.match_on_cid_idsurvey       = false;
    INPUTS.match_on_cid_only           = false;
    sprintf(id_name,"CID_IDSURVEY_FIELD");
  }

  INPUTS.ncidList_data += ncid ;
 
  if ( OPT > 0 ) {
    printf("\t Accept only %d event matching %s \n", ncid, id_name);
  }
  else {
    printf("\t Reject %d  events matching %s \n", ncid, id_name);
  }
  fflush(stdout);

  SNTABLE_AUTOSTORE_RESET(); // Oct 27 2025 

  return ;

} // end parse_cidFile_data

// **************************************************
void prep_input_nmax(char *item) {

  // Created July 17 2017
  // Parse comma-separated list of NMAX per survey.
  // Examples:
  //  nmax=200                ! limit on total, regardless of survey
  //  nmax=80(SDSS),200(DES)  ! survey-specific nmax
  //  nmax=300,200(DES)       ! nmax=300 for total, and 200 max for DES subset
  //
  // Nov 17 2024: refactor to handle survey or field name.
  
#define MXARG_nmax 20
  int  i, NARG, nmax, IDSURVEY, IDFIELD ;
  char stringArg[MXARG_nmax][MXCHAR_VARNAME];
  char *ptrArg[MXARG_nmax];
  char survey[60], tmpString[MXCHAR_VARNAME] ;
  char fnam[] = "prep_input_nmax" ;

  // ------------- BEGIN ---------------

  if ( IGNOREFILE(item) ) { return ; }

  for(i=0; i < MXARG_nmax; i++ ) {  ptrArg[i] = stringArg[i]; }

  splitString(item, COMMA, fnam, MXARG_nmax,    // inputs
	      &NARG, ptrArg );            // outputs

  // parse nmax for each survey
  for(i=0; i < NARG; i++ ) {
    sprintf(tmpString, "%s", ptrArg[i] );
    extractStringOpt(tmpString,survey); // modify tmpString & return survey
    sscanf(tmpString, "%d", &nmax );

    if ( strlen(survey) == 0 ) 
      { INPUTS.nmax_tot = nmax; IDSURVEY = IDFIELD = 0; }
    else {
      IDSURVEY = get_IDSURVEY(survey);
      IDFIELD  = get_IDFIELD(survey);    // survey could be a field name
      if ( IDSURVEY < 0 && IDFIELD < 0 ){
	sprintf(c1err,"Invalid survey/field = '%s'", survey) ;
	sprintf(c2err,"Check nmax string in the input file");
	errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 	
      }

      /* xxx
      printf(" xxx %s: '%s' -> IDSURVEY=%d  and IDFIELD=%d \n",
	     fnam, survey, IDSURVEY, IDFIELD); fflush(stdout);
      xxx */
      
      // if SURVEY and FIELD both have same name, apply SURVEY logic.
      if ( IDSURVEY >= 0 ) 
	{ INPUTS.nmax_survey[IDSURVEY] = nmax; }
      else if ( IDFIELD >= 0 ) 
	{ INPUTS.nmax_field[IDFIELD] = nmax; }
    }

    /*
    printf(" xxx '%s' --> nmax=%d and survey='%s'(%d) \n",
    ptrArg[i], nmax, survey, ID ); */
  }
  
  return ;

} // end prep_input_nmax



// **************************************************
void parse_powzbin(char *item) {

  // parse powzbin arguments: either 1 arg, or 2 comma-separated args
  // First arg is powzbin such that bin size is proportional to 
  //  (1+z)^powzbin.
  // Second arg (optional) is znhalf, the redshift where half the
  // z-bins obey powzbin, and the remaining half have constant bins.
  //

  int  NARG, MXARG=3;
  char stringArg[2][20];
  char *ptrArg[2] = { stringArg[0], stringArg[1] } ;
  char fnam[] = "parse_powzbin" ;

  // ------------- BEGIN ---------------

  INPUTS.powzbin =  0.0 ;  
  INPUTS.znhalf  = -9.0 ;

  splitString(item, COMMA, fnam, MXARG,    // inputs
	      &NARG, ptrArg );       // outputs

  sscanf(ptrArg[0], "%le", &INPUTS.powzbin); 
  if ( NARG == 2 ) 
    { sscanf(ptrArg[1], "%le", &INPUTS.znhalf ); }

  /* xxxxxxxxxxxx
  printf(" xxx %s: powzbin = %f \n", fnam, INPUTS.powzbin );
  printf(" xxx %s: znhalf  = %f \n", fnam, INPUTS.znhalf );
  fflush(stdout);
  xxxxxxx */

  return ;

} // end parse_powzbin



// **************************************************
void parse_chi2max(char *item) {

  // Created Dec 8 2020
  // Parse strings of the form
  //
  //  chi2max=16             # apply cut to all events
  //  chi2max(DES,PS1)=12    # apply cut only to DES & PS1
  //  chi2max(CSP)=10        # apply cut to CSP
  //
  //  chi2max(CSP,FITWGT0)=10   # set fit wgt = 0 for CSP, but do NOT cut
  //
  //  Note that multiple chi2max inputs are allowed.
  //  In the above example, chi2max=12 is applied to DES & PS1
  //  events; chi2max=10 is applied to CSP; chi2max=16 is applied 
  //  to all other events (e.g., SDSS, low-z that are not CSP, etc...).
  //
  // Jan 2021: check for FITWGT0 option (not a survey name)
  // Mar 4 2021: few bug fixes

  int  IFLAG_GLOBAL = 4;
  int  IFLAG_SURVEY = 8;
  int  debug_malloc = INPUTS.debug_malloc ;

  int  lenkey = strlen("chi2max=");
  int  n_survey, idsurvey, i ;
  double chi2max;
  char string[80], stringOpt[80], **survey_list, *survey ;  
  char fnam[] = "parse_chi2max" ;
  bool SET_FITWGT0, NO_STRINGOPT;
  bool SURVEY_CUTS = ( (INPUTS.iflag_chi2max & IFLAG_SURVEY ) > 0 );
  bool GLOBAL_CUTS = ( (INPUTS.iflag_chi2max & IFLAG_GLOBAL ) > 0 );
  int  LDMP = 0 ;

  // -------------- BEGIN -------------

  // check for argument in ()
  sprintf(string,"%s", item);
  extractStringOpt(string, stringOpt); // return stringOpt
  sscanf( &string[lenkey], "%le", &chi2max );


  if ( chi2max > 1.0e8 ) {
    // Jun 8 2025: as if chi2max were never defined
    INPUTS.iflag_chi2max=0 ; 
    printf("\t %s: disable chi2max cut from command line.", fnam);
    fflush(stdout);
    return; 
  }  

  if ( LDMP ) {
    printf(" xxx %s: item=%s string=%s opt='%s'   chi2max=%.1f \n",
	   fnam, item, string, stringOpt, chi2max);
    fflush(stdout);
  }

  NO_STRINGOPT = ( strlen(stringOpt) == 0 ) ;
  SET_FITWGT0  = ( strcmp(stringOpt,STRING_FITWGT0) == 0 );

  if ( SET_FITWGT0 ) 
    { INPUTS.iflag_chi2max |= DOFLAG_SELECT_FITWGT0 ; }
  else
    { INPUTS.iflag_chi2max |= DOFLAG_SELECT_APPLY ; }

  // check trivial case with no argument -> global cut
  if ( NO_STRINGOPT || SET_FITWGT0 ) {
    INPUTS.iflag_chi2max |= IFLAG_GLOBAL ; 
    INPUTS.chi2max = chi2max ;
    if ( SURVEY_CUTS  ) { 
      sprintf(c1err,"Cannot define chi2max after chi2max(SURVEYLIST)");
      sprintf(c2err,"Remove chi2max or define it BEFORE chi2max(SURVEY)");
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }
    return ;
  }

  // - - - - -

  // allocate SURVEY-dependent chi2max and init all surveys to 
  // global INPUTS.chi2max value
  if ( !SURVEY_CUTS ) {
    print_debug_malloc(+1*debug_malloc,fnam);
    INPUTS.iflag_chi2max |= IFLAG_SURVEY ;
    int MEMD = MXIDSURVEY * sizeof(double) ;
    INPUTS.chi2max_list = (double*)malloc(MEMD);
    for(i=0; i < MXIDSURVEY; i++ ) 
      { INPUTS.chi2max_list[i] = INPUTS.chi2max; }

    // remove global cut flag if we get here (Mar 4 2021)
    if ( GLOBAL_CUTS ) { INPUTS.iflag_chi2max -= IFLAG_GLOBAL; }
  }

  // parse comma-sep list of survey names;
  parse_commaSepList("SURVEYLIST(chi2max)", stringOpt, 
		     MXIDSURVEY, MXCHAR_SAMPLE, &n_survey, &survey_list);

  for(i=0; i < n_survey; i++ ) {
    survey   = survey_list[i] ;
    if ( strcmp(survey,STRING_FITWGT0) == 0 ) {
      sprintf(c1err,"Cannot mix %s option with SURVEY", STRING_FITWGT0);
      sprintf(c2err,"Either remove %s or remove survey names", 
	      STRING_FITWGT0 );
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }
    idsurvey = get_IDSURVEY(survey);
    INPUTS.chi2max_list[idsurvey] = chi2max ; 
    printf("\t %s: store cut chi2max=%.1f for SURVEY=%s (%d)\n",
	   fnam, chi2max, survey, idsurvey ); fflush(stdout);
   
  }

  return ;

} // end parse_chi2max

// ************************************************
void parse_blindpar(char *item) {

  // Created Aug 2017
  // Parse 2 parameters separate by comma.
  // E.g., blindpar9=.15,343.2 --> blind offset is 0.15*cos(343.2)

  int  ipar=-9, NARG, MXARG=3;
  char stringArg[2][20], item_local[60] ;
  char *ptrArg[2] = { stringArg[0], stringArg[1] } ;
  char fnam[] = "parse_blindpar" ;

  // ------------- BEGIN ---------------

  if (!strncmp(item,"blindpar9=",10)) 
    { sprintf(item_local, "%s", &item[10] ); ipar=9; }
  else if (!strncmp(item,"blindpar11=",11)) 
    { sprintf(item_local, "%s", &item[11] ); ipar=11; }
  else {
    sprintf(c1err,"Invalid input '%s'", item);
    sprintf(c2err,"Check valid blindpar keys");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  splitString(item_local, COMMA, fnam, MXARG,    // inputs
	      &NARG, ptrArg );            // outputs

  sscanf(ptrArg[0], "%le", &INPUTS.blind_cosinePar[ipar][0] ); 
  sscanf(ptrArg[1], "%le", &INPUTS.blind_cosinePar[ipar][1] ); 

  /* xxx
  printf(" xxx %s: blindpar[%d] = %f, %f \n", fnam, ipar, 
	 INPUTS.blindpar[ipar][0], INPUTS.blindpar[ipar][1] );
	 debugexit(fnam); 
  xxxx */

  return ;

} // end parse_blindpar


// **************************************************
void parse_prescale_biascor (char *item, int wrflag) {

  // June 25, 2016
  // parse input *item that is a comma-separated prescale of the form
  //
  //   prescale_simbias=3,4
  //
  //   --> prescale by 4 and use 3rd subset.
  //   --> INPUTS.prescale_simbias[0] = 3
  //   --> INPUTS.prescale_simbias[1] = 4
  //
  //  Note that PS0 can have values 0,1,2 ... PS1-1
  //
  // wrflag = 1 -> set flag to write pre-scaled biasCor to out file.

  char *ptrtok, local_item[100] ;
  int  N, PS;
  char fnam[] = "parse_prescale_biascor" ;

  // --------------- BEGIN ---------------

  sprintf(local_item,          "%s", item);

  N = 0;
  ptrtok = strtok(local_item,",");
  while ( ptrtok != NULL  ) {
    sscanf(ptrtok,"%d", &PS);
    INPUTS.prescale_biasCor[N]   = PS ;
    N++ ;  
    ptrtok = strtok(NULL, ",");
  }

  int PS0 = INPUTS.prescale_biasCor[0] ;
  int PS1 = INPUTS.prescale_biasCor[1] ;

  if ( PS0 < 0 || PS0 >= PS1 ) {
    sprintf(c1err,"Invalid prescale_biascor=%d,%d", PS0, PS1);
    sprintf(c2err,"Check SALT2mu input file");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  return ;

} // end of parse_prescale_biascor


// **************************************************
void prep_IDSAMPLE_SELECT(SELECT_LIST_DEF *SELECT) {

  // Created Dec 2022
  // Init a few things for selecting on IDSAMPLE
  // 

  int  NID = SELECT->NID ;
  int  i, ID ; 
  char fnam[] = "prep_IDSAMPLE_SELECT" ;  (void)fnam;

  // --------- BEGIN -----------

  if ( NID == 0 ) { return; }

  // reset all DOFLAGs to zero
  for(ID=0; ID < MXNUM_SAMPLE; ID++ )  { 
    SAMPLE_BIASCOR[ID].DOFLAG_SELECT  = 0; 
    SAMPLE_BIASCOR[ID].DOFLAG_BIASCOR = 0; 
  }
  
  for(i=0; i < NID; i++ ) {
    ID = SELECT->IDLIST[i];
    SAMPLE_BIASCOR[ID].DOFLAG_SELECT  = 1; 
    SAMPLE_BIASCOR[ID].DOFLAG_BIASCOR = 1; 
  }

  // check IDSURVEY_SELECT
  

  return ;

} // end prep_IDSAMPLE_SELECT


// **************************************************
void prep_IDSURVEY_SELECT(SELECT_LIST_DEF *SELECT) {

  // Created Apri 2023
  // Init a few things for selecting on IDSURVEY ...
  // Note that IDSAMPLE logicals are set.
  // 
  // 4.30.2026 - noticed this unfinished function ???

  int  NIDSURVEY = SELECT->NID ;
  int  i, IDSURVEY ; 
  char fnam[] = "prep_IDSURVEY_SELECT" ;  (void)fnam;

  // --------- BEGIN -----------
  if ( NIDSURVEY == 0 ) { return; }
  for(i=0; i < NIDSURVEY; i++ ) {
    IDSURVEY = SELECT->IDLIST[i];  (void)IDSURVEY;
    // SAMPLE_BIASCOR[ID].DOFLAG_SELECT  = 1; 
    // SAMPLE_BIASCOR[ID].DOFLAG_BIASCOR = 1; 
  }
  // check IDSURVEY_SELECT
  return ;
} // end prep_IDSURVEY_SELECT



// ================================================
bool select_IDLIST(int ID, SELECT_LIST_DEF *SELECT) {
  int i, NID=SELECT->NID ;
  if ( NID == 0 ) { return true; } // no list -> select all
  for (i=0; i < NID; i++ ) {
    if ( ID == SELECT->IDLIST[i] ) { return true; }
  }
  return false;
}  // end select_IDLIST


// ====================================================
void parse_select_IDLIST(char *KEY, char *ITEM, SELECT_LIST_DEF *SELECT) {

  // Ceated Dec 2022 by R.Kessler
  // Generic parsing of integer-valued select-lists of the form, e.g,
  //    idsample_select=2,3,4
  //    sntype_select=120,119
  //    idsurvey_select=61,62
  //
  // Allow plus or comma separators, e.g., both of these work
  //    idsample_select=2+3+4 
  //    idsample_select=2,3,4
  //
  // Inputs:
  //   *KEY     is the key name for input; e.g, idsample_select
  //   *ITEM    is argument of KEY  e.g., '2+3+4'
  //
  // Output:
  //   SELECT  : structure to load with information
  //
  // [parse_IDSAMPLE_select and parse_sntype should become obsolete]
  //
  // Feb 13 2024: init sep[0]=0 to avoid garbage if there is no separator.
  //
  // --------------- BEGIN -------------

  int  NTMP, i, ID, NSEP=0 ; 
  char itemLocal[60],  *ptrID[MXID_SELECT], strID[MXID_SELECT][6] ;
  char sep[4], *VARNAME ;
  char fnam[] = "parse_select_IDLIST" ;

  // --------- BEGIN -----------

  if ( strlen(ITEM) == 0 ) { return; }

  sprintf(itemLocal, "%s", ITEM );
  for(i=0; i < MXID_SELECT; i++ ) { ptrID[i] = strID[i]; }

  // check which separator is used
  sep[0] = 0 ;
  if ( strchr(itemLocal,',') != NULL ) 
    { sprintf(sep,"%s", COMMA ); NSEP++ ; }

  if ( strchr(itemLocal,'+') != NULL ) 
    { sprintf(sep,"%s", PLUS ); NSEP++ ; }

  if ( NSEP > 1 ) {
    sprintf(c1err,"Cannot mix plus and comma separators");
    sprintf(c2err,"check input key %s=%s", KEY, ITEM);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  // --- split the string ----
  splitString(itemLocal, sep, fnam, MXID_SELECT,      // inputs
	      &NTMP, ptrID );                   // outputs


  // load output SELECT structure
  SELECT->NID = NTMP;
  VARNAME = SELECT->VARNAME_TABLE ;    // filled below
  sprintf(SELECT->KEYNAME,"%s", KEY);
  for(i=0; i < NTMP; i++ )  {  
    sscanf(ptrID[i], "%d", &ID);  
    SELECT->IDLIST[i] = ID; // return arg
    //    printf(" xxx %s: load IDLIST[%d] = %d \n", fnam, i, ID);
  }

  // - - - - -
  // load values based on key name
  if ( strstr(KEY,"idsample") != NULL ) {
    sprintf(VARNAME,"IDSAMPLE");   
  }
  else if ( strstr(KEY,"idsurvey") != NULL ) {
    sprintf(VARNAME,"IDSURVEY");   
  }
  else if ( strstr(KEY,"sntype") != NULL ) {
    sprintf(VARNAME,"TYPE");   
  }
  else {
    sprintf(c1err,"Invalid KEY = '%s'", KEY );
    sprintf(c2err,"Key arg is %s", ITEM);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  fprintf(FP_STDOUT, "\t -> select %d %s values : %s \n",  
	  NTMP,  VARNAME, itemLocal);
  fflush(FP_STDOUT);

  return;
} // end parse_select_IDLIST


// ===============================================
bool select_FIELD(char *field) {

  // Created Dec 16 2022
  // Return True of input *field satsifies cut from user input fieldlist.

  int  icut, NFIELD = INPUTS.NFIELDLIST ;
  bool select = true;
  char *tmpField;
  char fnam[] = "select_FIELD" ;  (void)fnam;

  // ------------ BEGIN -------------

  if ( NFIELD > 0 ) {
    select = false;
    for(icut=0; icut < NFIELD; icut++ ) {
      tmpField = INPUTS.FIELDLIST[icut] ;
      if ( strstr(field,tmpField) != NULL )  { select = true; }
    }
  }

  return select ;

} // end select_FIELD

// **************************************************
void parse_sigint_fix(char *item) {

  // Created July 5 2018
  // parse sigint_fix argument and load SNDATA_INFO.sigint_fix[IDAMPLE]
  //
  
  // Example
  //   item  = '0.106' 
  //       --> sigint_fix = 0.106 for all IDSAMPLEs.
  //
  //   item  = '0.106,0.988,0.904 
  //      --> 3 sigint_fix values for 3 IDSAMPLEs
  //
  // Mar 17 2022; sigmB -> sigint_fix (not 0)

  int  NSAMPLE = NSAMPLE_BIASCOR ;
  int  idsample, Nsigint, i ;
  double sigint;
  char *name ;
  char fnam[] = "parse_sigint_fix";
  char itemLocal[200], *ptrSIG[MXNUM_SAMPLE], strSIG[MXNUM_SAMPLE][8] ;

  // --------- BEGIN -----------

  if ( strlen(item) == 0 ) { return ;}

  // check for comma
  if ( strstr(item,COMMA) == NULL ) {
    // no comma --> fix same sigint for all IDSAMPLE
    sscanf(item, "%le", &sigint) ;
    for(idsample=0; idsample<NSAMPLE; idsample++ ) 
      { SNDATA_INFO.sigint_fix[idsample] = sigint; }
    INPUTS.sigmB = sigint; 
  }
  else {
    // strip sigint for each IDSAMPLE
    for(i=0; i < MXNUM_SAMPLE; i++ ) { ptrSIG[i] = strSIG[i]; }
    sprintf(itemLocal,"%s", item);
    splitString(itemLocal, COMMA, fnam, MXNUM_SAMPLE,      // inputs
		&Nsigint, ptrSIG );                    // outputs
    if ( Nsigint != NSAMPLE ) {
      sprintf(c1err,"Nsiginit=%d != N_IDSAMPLE=%d", Nsigint, NSAMPLE);
      sprintf(c2err,"sigint_fix=%s must include each IDSAMPLE",	 item) ;
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }

    for(idsample=0; idsample < Nsigint; idsample++ ) {
      sscanf(strSIG[idsample], "%le", &sigint) ;
      SNDATA_INFO.sigint_fix[idsample] = sigint; 
    }
    INPUTS.sigmB = SNDATA_INFO.sigint_fix[0]; 
    
  }

  
  // ----------
  // print sigint_fix for each IDSAMPLE, and compute sqsigint_fix
  
  fprintf(FP_STDOUT, "\n");
  for(idsample=0; idsample < NSAMPLE; idsample++ ) {
    name   = SAMPLE_BIASCOR[idsample].NAME ;
    sigint = SNDATA_INFO.sigint_fix[idsample];
    SNDATA_INFO.sqsigint_fix[idsample] = sigint*sigint ;

    fprintf(FP_STDOUT, "  sigint_fix=%6.4f for IDSAMPLE=%d (%s)\n",
	   sigint, idsample, name);
  }
  fflush(FP_STDOUT);
    
  
  return ;

} // end parse_sigint_fix



// ==================
void reset_SELECT_VAR(SELECT_VAR_DEF *SELECT_VAR) {

  int ivar ;
  char fnam[] = "reset_SELECT_VAR"; (void)fnam;

  // --------- BEGIN ----------
  SELECT_VAR->NVAR = 0 ;
  SELECT_VAR->L_DISABLE = false;
  SELECT_VAR->APPLY_pIa = false;  
  
  for(ivar=0; ivar < MXSELECT_VAR; ivar++ ) {
    SELECT_VAR->NAME_LIST[ivar][0] = 0;

    SELECT_VAR->RANGE_LIST[ivar][0] = -999.0 ;
    SELECT_VAR->RANGE_LIST[ivar][1] = -999.0 ;
    SELECT_VAR->VAL_LIST[ivar]      = -999.0 ; 
    
    SELECT_VAR->L_RDFLAG_LIST[ivar]      = false;
    SELECT_VAR->L_ABORTFLAG_LIST[ivar]   = true;
    SELECT_VAR->L_DATAONLY_LIST[ivar]    = false;
    SELECT_VAR->L_BIASCORONLY_LIST[ivar] = false;
    SELECT_VAR->L_CCPRIORONLY_LIST[ivar] = false;
    SELECT_VAR->L_FITWGT0_LIST[ivar]     = false;

    SELECT_VAR->IDSAMPLE_LIST[ivar][0] = -9 ;
    SELECT_VAR->NIDSAMPLE[ivar] = 0 ;
    SELECT_VAR->NIDSURVEY[ivar] = 0 ;

  }

  
  return ;
    
} // end reset_SELECT_VAR

// **************************************************
void copy_SELECT_VAR(int ivar0,int ivar1, SELECT_VAR_DEF *SELECT_VAR) {

  // Created Oct 2024
  // Copy SELECT_VAR contents from ivar0 to ivar1.
  // Used to enable command line overrides with different values.
  //

  int i;
  char NAME[60];
  char fnam[] = "copy_SELECT_VAR" ;  (void)fnam;

  // ---------- BEGIN ---------

  if ( ivar0 == ivar1 ) { return; }

  sprintf(NAME,"%s", SELECT_VAR->NAME_LIST[ivar0]); // goofy logic avoids -Wall warnings
  sprintf(SELECT_VAR->NAME_LIST[ivar1], "%s", NAME ); 
  // xxx mark   sprintf(SELECT_VAR->NAME_LIST[ivar1], "%s", SELECT_VAR->NAME_LIST[ivar0] ); 

  SELECT_VAR->RANGE_LIST[ivar1][0] = SELECT_VAR->RANGE_LIST[ivar0][0];  
  SELECT_VAR->RANGE_LIST[ivar1][1] = SELECT_VAR->RANGE_LIST[ivar0][1];
  SELECT_VAR->VAL_LIST[ivar1]      = SELECT_VAR->VAL_LIST[ivar0];

 
  SELECT_VAR->L_ABORTFLAG_LIST[ivar1]   = SELECT_VAR->L_ABORTFLAG_LIST[ivar0] ;
  SELECT_VAR->L_DATAONLY_LIST[ivar1]    = SELECT_VAR->L_DATAONLY_LIST[ivar0] ;
  SELECT_VAR->L_BIASCORONLY_LIST[ivar1] = SELECT_VAR->L_BIASCORONLY_LIST[ivar0] ;
  SELECT_VAR->L_CCPRIORONLY_LIST[ivar1] = SELECT_VAR->L_CCPRIORONLY_LIST[ivar0] ;
  SELECT_VAR->L_FITWGT0_LIST[ivar1]     = SELECT_VAR->L_FITWGT0_LIST[ivar0] ;

  SELECT_VAR->NIDSAMPLE[ivar1]   = SELECT_VAR->NIDSAMPLE[ivar0] ;
  SELECT_VAR->NIDSURVEY[ivar1]   = SELECT_VAR->NIDSURVEY[ivar0] ;

  
  for(i=0; i < SELECT_VAR->NIDSAMPLE[ivar0]; i++ )  { 
    SELECT_VAR->IDSAMPLE_LIST[ivar1][i] =  SELECT_VAR->IDSAMPLE_LIST[ivar0][i] ;
  }

  
  for(i=0; i < SELECT_VAR->NIDSURVEY[ivar0]; i++ )  { 
    SELECT_VAR->IDSURVEY_LIST[ivar1][i] = SELECT_VAR->IDSURVEY_LIST[ivar0][i];
  }

  
  return;
  
} // end copy_SELECT_VAR


// ***************************************************
void parseLine_SELECT_VAR(char *line, char *KEYNAME_SELECT, int NARG,
			  SELECT_VAR_DEF *SELECT_VAR) {

  // Created Oct 2024
  // Generalize original parse_CUTWIN to parse an input line
  // containing *KEY_SELECT.
  //
  // Jun 18 2026: increase NWD_LINE to MXOPT=10 for argument to parse_commaSepList
  //

  int  ICUT, NWD_LINE, i, opt, NOPT, NID, ID, nread ;
  char item_list[4][60], line_local[200], string[60], KEY[60], KEY_TMP[60] ;
  char  *item, *ptrtok, *selectOpt, **selectOpt_list ;
  char fnam[] = "parseLine_SELECT_VAR" ;

  // ------------ BEGIN -----------

  ICUT = SELECT_VAR->NVAR ;  

  NWD_LINE = 2 + NARG;  // either 3 or 4 words to parse per line
  
  // - - - - - - -
  // strip each *line item into item_list, and check for missing items
  sprintf(line_local,"%s", line );
  ptrtok = strtok(line_local," ");
  for ( i=0; i < NWD_LINE ; i++ ) {
    sprintf(item_list[i], "%s", ptrtok);

    //    printf(" xxx %s: i=%d item='%s' \n", fnam, i, item_list[i]);
    // check disable option with "CUTWIN NONE" 
    if ( i==1 && strcmp(item_list[i],"NONE") == 0 )  {  
      SELECT_VAR->L_DISABLE = true ; 
      printf("\n\t DISABLE CUTS EXCEPT CIDLIST,BIASCOR,z,BADCOV\n"); // ???
      fflush(stdout); 
      return;
    }

    ptrtok = strtok(NULL, " ");
    // Oct 8 2020: check for missing element
    if ( i < NWD_LINE-1 && ptrtok == NULL ) {
      sprintf(c1err,"Problem reading %s element i=%d", KEYNAME_SELECT, i+1 );
      sprintf(c2err,"for line = '%s' ", line );
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
    }
  }

  SELECT_VAR->NVAR++ ;

  // - - - - - 
  bool IS_IDSAMPLE=false,  IS_SURVEY=false;
  double tmp_val;
  int MXOPT = 10;

  for ( i=0; i < NWD_LINE ; i++ ) {

    item = item_list[i];

    if ( i == 0 ) {
      
      // check for option in CUTWIN(string)
      sscanf ( item, "%s", KEY ); 
      extractStringOpt(KEY, string); // return string

      // return list of args separated by commas.
      // E.g., if string = 'DATAONLY,FITWGT0' then
      // stringOpt_list = 'DATAONLY', 'FITWGT0'
      parse_commaSepList(fnam, string,
			 MXOPT, 40,   // Max number of options and strlen 
			 &NOPT, &selectOpt_list); // <== returned
      
      //      printf(" xxx %s: string='%s' -> NOPT=%d \n",
      //	     fnam, string, NOPT); fflush(stdout);

      // Dec 2022: check if CUTWIN_IDSAMPLE or CUTWIN_SURVEY key

      sprintf(KEY_TMP,"%s_IDSAMPLE", KEYNAME_SELECT );
      IS_IDSAMPLE = ( strstr(KEY,KEY_TMP) != NULL );

      sprintf(KEY_TMP,"%s_SURVEY", KEYNAME_SELECT );
      IS_SURVEY   = ( strstr(KEY,"CUTWIN_SURVEY"  ) != NULL );

      for ( opt=0; opt < NOPT; opt++ ) {
	selectOpt = selectOpt_list[opt];

	if ( strcmp(selectOpt,"NOABORT") == 0 ) 
	  { SELECT_VAR->L_ABORTFLAG_LIST[ICUT] = false; } // allow missing var 

	else if ( strcmp(selectOpt,"DATAONLY") == 0 ) 
	  { SELECT_VAR->L_DATAONLY_LIST[ICUT] = true ; } // cut on data only
	
	else if ( strcmp(selectOpt,"BIASCORONLY") == 0 ) 
	  { SELECT_VAR->L_BIASCORONLY_LIST[ICUT] = true ; } // cut on sim & biascor

	else if ( strcmp(selectOpt,"CCPRIORONLY") == 0 ) 
	  { SELECT_VAR->L_CCPRIORONLY_LIST[ICUT] = true ; } // cut on sim & biascor

	else if ( strcmp(selectOpt,STRING_FITWGT0) == 0 ) 
	  { SELECT_VAR->L_FITWGT0_LIST[ICUT] = true ; }  // ?? CUTWIN only ??
      
	else if ( IS_IDSAMPLE ) {
	  sscanf(selectOpt, "%d", &ID);
	  NID = SELECT_VAR->NIDSAMPLE[ICUT];
	  SELECT_VAR->IDSAMPLE_LIST[ICUT][NID] = ID;
	  SELECT_VAR->NIDSAMPLE[ICUT]++ ;
	}
	else if ( IS_SURVEY ) {
	  ID  = get_IDSURVEY(selectOpt);
	  NID = SELECT_VAR->NIDSURVEY[ICUT];
	  SELECT_VAR->IDSURVEY_LIST[ICUT][NID] = ID;
	  SELECT_VAR->NIDSURVEY[ICUT]++ ;
	}
	else {
	  sprintf(c1err,"Invalid %s option: '%s'", KEYNAME_SELECT, selectOpt);
	  sprintf(c2err,"Valid options: NOABORT DATAONLY BIASCORONLY CCPRIORONLY FITWGT0");
	  errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
	}

      } // end opt loop

    } // end i= loop over CUTWIN(option) item

    if ( i == 1 ) { 
      nread = sscanf ( item, "%s", SELECT_VAR->NAME_LIST[ICUT] ); 
      if ( nread != 1 ) { abort_bad_input(KEY, ptrtok, i, fnam); }
    } 

    
    if ( i == 2 ) {
      nread = sscanf (item, "%le", &tmp_val);
      SELECT_VAR->RANGE_LIST[ICUT][0] = tmp_val ;
      SELECT_VAR->VAL_LIST[ICUT]      = tmp_val ;      
      if ( nread != 1 ) { abort_bad_input(KEY, ptrtok, i, fnam); }
    } 

    if ( i == 3 ) {
      nread = sscanf (item, "%le", &tmp_val);
      SELECT_VAR->RANGE_LIST[ICUT][1] = tmp_val ;
      if ( nread != 1 ) { abort_bad_input(KEY, ptrtok, i, fnam); }
    } 

  } // end i loop

  // - - - - -
  // 9.15.2021: allow command line override with looser
  //   cut by repacing previous KEYNAME with same variable name.
  int icut;
  char *name;
  char *NAME = SELECT_VAR->NAME_LIST[ICUT];
  for(icut=0; icut < ICUT; icut++ ) {
    name = SELECT_VAR->NAME_LIST[icut] ;
    if ( strcmp(NAME,name) == 0 ) {
      fprintf(FP_STDOUT,"\t replace previous %s %s\n", KEYNAME_SELECT, name); 
      copy_SELECT_VAR(ICUT, icut, SELECT_VAR);
      SELECT_VAR->NVAR-- ;
    }
  }

  
  // - - - - - -
  char cMUERR[20] = "" ;
  if ( SELECT_VAR->L_FITWGT0_LIST[ICUT] )
    { sprintf(cMUERR,"MUERR->%.1f", MUERR_FITWGT0); }


  // - - - - - -
  char string_values[40];
  if ( NARG == 1 ) {
    // PARSHIFT
    sprintf(string_values,"%10.4f", SELECT_VAR->VAL_LIST[ICUT] );
  }
  else {
    // CUTWIN
    sprintf(string_values,"%10.4f to %10.4f",
	    SELECT_VAR->RANGE_LIST[ICUT][0], SELECT_VAR->RANGE_LIST[ICUT][1] );
  }
    
  fprintf(FP_STDOUT, 
	  "\t Apply %s(%12s)  =  %s  (ABORTFLAG=%d,%s)\n"
	  ,KEYNAME_SELECT
	  ,SELECT_VAR->NAME_LIST[ICUT]
	  ,string_values
	  ,SELECT_VAR->L_ABORTFLAG_LIST[ICUT]
	  ,cMUERR
	  ) ;
    
  
  
  fflush(FP_STDOUT);
  
  return;
  
} // end parseLine_SELECT_VAR



// **************************************************
int reject_CUTWIN(int EVENT_TYPE, int IDSAMPLE, int IDSURVEY, 
		  int *DOFLAG_CUTWIN, double *CUTVAL_LIST, bool DUMPFLAG) {

  // Created Jan 2016 [major refactor Jan 2021]
  //
  // Returns  0 if all CUTVAL_LIST values pass CUTWIN cuts.
  // Returns  1 if any CUTVAL cut fail CUTWIN
  // Returns  2 if CUTVAL that fails has FITWGT0 option (data only)
  //
  // Input EVENT_TYPE specifies DATA or BIASCOR
  //
  // Input array *DOFLAG_CUTWIN are instructions :
  //  DOFLAG_CUTWIN[icut] = 0 -> do not apply cut (ignore)
  //  DOFLAG_CUTWIN[icut] = 1 -> apply explicit cut
  //  DOFLAG_CUTWIN[icut] = 2 -> no cut, but deweight with MUERR->large val
  //
  // CUTVAL_LIST is array of values to apply CUTWIN
  //
  // DUMFLAG = bool logical for stdout dump
  // Jan 22 2021: 
  //   rename apply_CUTWIN -> reject_CUTWIN, and return reject flag
  //   with similar meaning as DOFLAG_CUTWIN.
  //
  // Dec 13 2022: check dependence on IDSAMPLE/IDSURVEY.
  //
  // Jan 12 2026: 
  //  + abort if CUTVAL == CUTVAL_NONE -> was never read
  //  + add DUMPFLAG arg

  int IS_DATA    = ( EVENT_TYPE == EVENT_TYPE_DATA );
  int IS_BIASCOR = ( EVENT_TYPE == EVENT_TYPE_BIASCOR );
  int IS_CCPRIOR = ( EVENT_TYPE == EVENT_TYPE_CCPRIOR );
  char *SURVEYDEF = SURVEY_INFO.SURVEYDEF_LIST[IDSURVEY] ;

  int LDMP = DUMPFLAG ; // (OPT==666);
  int icut, reject, DOFLAG, NCUTWIN ; 
  bool  APPLY_IDSURVEY, APPLY_IDSAMPLE, PASS_CUTWIN ;
  double CUTVAL, *CUTWIN ;
  char *NAME, STR_EVENT_TYPE[20];
  char fnam[] = "reject_CUTWIN" ;
  
  // ------------- BEGIN -----------

  reject = 0 ;    // init to pass cuts
  NCUTWIN = INPUTS.SELECT_CUTWIN.NVAR;
  sprintf(STR_EVENT_TYPE, "%s", STRING_EVENT_TYPE[EVENT_TYPE]);

 
  if ( LDMP ) { 
    printf(" xxx --------------------------------------------------- \n"); 
    printf(" xxx %s: IDSAMPLE=%d   IDSURVEY=%d (%s)   EVENT_TYPE=%s\n",
	   fnam, IDSAMPLE, IDSURVEY, SURVEYDEF, STR_EVENT_TYPE ); fflush(stdout);
  }

  for(icut=0; icut < NCUTWIN; icut++ ) {
   
    DOFLAG = DOFLAG_CUTWIN[icut] ;
    if ( DOFLAG == DOFLAG_SELECT_IGNORE ) { continue; }

    // Dec 2022: check option to apply cut for specific survey or idsample
    APPLY_IDSAMPLE = APPLY_CUTWIN_IDSAMPLE(IDSAMPLE,icut);
    APPLY_IDSURVEY = APPLY_CUTWIN_IDSURVEY(IDSURVEY,icut);
    if ( !APPLY_IDSAMPLE ) { continue; }
    if ( !APPLY_IDSURVEY ) { continue; }

    // if not data (i.e.,  biasCor & CCprior), DOFLAG must be
    // "APPLY". The FITWGT0 feature works only for data.
    if ( !IS_DATA ) { DOFLAG = DOFLAG_SELECT_APPLY; }

    CUTVAL = CUTVAL_LIST[icut];
    CUTWIN = &INPUTS.SELECT_CUTWIN.RANGE_LIST[icut][0];
    NAME   = INPUTS.SELECT_CUTWIN.NAME_LIST[icut] ;
    
    
    if ( LDMP ) {
      printf(" xxx cut on %14s = %.3f  (cutwin=%.3f to %.3f)\n",
	     NAME, CUTVAL, CUTWIN[0], CUTWIN[1] );       fflush(stdout);
    }

    if ( fabs(CUTVAL - CUTVAL_NONE) < 0.001 ) { 
      sprintf(c1err,"Undefined CUTWIN %s (icut=%d) for %s-%s (IDSAMPLE=%d)",
	      NAME, icut, SURVEYDEF, STR_EVENT_TYPE, IDSAMPLE );
      sprintf(c2err,"Check for bad CUTWIN arg or missing %s in input FITRES table.", NAME);
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }
    
    // check SIM-option to skip SIM_TYPE_INDEX
    if( (IS_BIASCOR || IS_CCPRIOR) && !usesim_CUTWIN(NAME)  ) 
      { continue ; }

    PASS_CUTWIN = CUTVAL >= CUTWIN[0] &&  CUTVAL <= CUTWIN[1] ;
      
    if ( !PASS_CUTWIN ) {
      // be careful here; once reject is set to DOFLAG_SELECT_APPLY,
      // the reject flag cannot be changed (e.g, to DOFLAG_SELECT_FITWGT0)
      if ( reject != DOFLAG_SELECT_APPLY )  {  reject = DOFLAG ; }
    }
  }

  // - - - - 
  if (LDMP ) { 
    printf(" xxx ---> reject = %d\n", reject ); 
    fflush(stdout); // debugexit(fnam);
  } 

  return(reject);


} // end reject_CUTWIN


// =======================================================
bool APPLY_CUTWIN_IDSAMPLE(int ID, int icut) {
  int i, NID, *CUTWIN_IDSAMPLE;
  bool APPLY = true;
  char fnam[] = "APPLY_CUTWIN_IDSAMPLE" ;  (void)fnam;
  
  // -------- BEGIN ---------

  NID = INPUTS.SELECT_CUTWIN.NIDSAMPLE[icut];
  CUTWIN_IDSAMPLE = INPUTS.SELECT_CUTWIN.IDSAMPLE_LIST[icut];
    
  if ( NID > 0 ) { 
    APPLY = false;
    for(i=0; i < NID; i++ ) {
      if ( ID == CUTWIN_IDSAMPLE[i] ) { APPLY=true; }
    }
  }
  
  return APPLY;

} // end APPLY_CUTWIN_IDSAMPLE


bool APPLY_CUTWIN_IDSURVEY(int ID, int icut) {
  int i, NID, *CUTWIN_IDSURVEY ;
  bool APPLY = true;
  char fnam[] = "APPLY_CUTWIN_IDSURVEY" ;  (void)fnam;
  
  // -------- BEGIN ---------

  NID             = INPUTS.SELECT_CUTWIN.NIDSURVEY[icut];
  CUTWIN_IDSURVEY = INPUTS.SELECT_CUTWIN.IDSURVEY_LIST[icut];

  if ( NID > 0 ) {
    APPLY = false;
    for(i=0; i < NID; i++ ) {
      if ( ID == CUTWIN_IDSURVEY[i] ) { APPLY=true; }
    }
  }
  return APPLY;
}


// **************************************************
int set_DOFLAG_SELECT_VAR(int ivar_table, int ivar_select, int isData,
			  SELECT_VAR_DEF *SELECT_VAR) {

  // Oct 2024:
  //  [refactored set_DOFLAG_CUTWIN so that it works for both CUTWIN & PARSHIFT]
  
  // Return 0 to ignore this cut.  
  // Return 1 if ivar >= 0 -> apply explicit cut.
  // Return 2 to set MUERR = large (implicit cut by deweight) [Jan 2021]
  //
  // If ivar_table < 0 and abortflag is set for ivar_select, then abort.
  // isData=1 for datafile argument (real or sim dat);
  // isData=0 for biasCor sample.
  //

  bool  L_VALID_VAR   = ( ivar_table >= 0 );
  bool  L_NOVAR       = !L_VALID_VAR ;
  
  bool  L_ABORTFLAG, L_DATAONLY, L_BIASCORONLY, L_CCPRIORONLY, L_FITWGT0, L_DISABLE, ISVAR_PROB ;
  char *VARNAME;
  
  int   DOFLAG ;
  char  DATATYPE[12]; // DATA or BIASCOR
  char  fnam[] = "set_DOFLAG_SELECT_VAR" ;

  // ------------- BEGIN -------------

  L_ABORTFLAG   = SELECT_VAR->L_ABORTFLAG_LIST[ivar_select];
  L_DATAONLY    = SELECT_VAR->L_DATAONLY_LIST[ivar_select];
  L_BIASCORONLY = SELECT_VAR->L_BIASCORONLY_LIST[ivar_select];
  L_CCPRIORONLY = SELECT_VAR->L_CCPRIORONLY_LIST[ivar_select];
  L_FITWGT0     = SELECT_VAR->L_FITWGT0_LIST[ivar_select];
  L_DISABLE     = SELECT_VAR->L_DISABLE ;  (void)L_DISABLE;
  VARNAME       = SELECT_VAR->NAME_LIST[ivar_select];
  ISVAR_PROB  = (strstr(VARNAME,"PROB_") != NULL );
   
  if ( L_DATAONLY    && !isData ) { return(DOFLAG_SELECT_IGNORE); }
  if ( L_BIASCORONLY &&  isData ) { return(DOFLAG_SELECT_IGNORE); }
  if ( L_CCPRIORONLY &&  isData ) { return(DOFLAG_SELECT_IGNORE); }

  // Oct 28 2020: Apply cut to biasCor sample if varname doesn't exist
  //    and starts with PROB. This assumes that idsurvey_list_probcc0
  //    sets pIa=1 ... if not, all these events will be rejected. 
  //    This logic is not needed for data because the data-catenate 
  //    process ensures existing PROB columns.
  if ( !isData && ivar_table < 0 && ISVAR_PROB ) { return(DOFLAG_SELECT_APPLY); }

  if ( L_NOVAR && L_ABORTFLAG ) {
    if ( isData ) { sprintf(DATATYPE,"DATA"); }
    else          { sprintf(DATATYPE,"BIASCOR"); }

    sprintf(c1err,"Invalid CUTWIN on '%s' for %s (ivar_table=%d, ivar_select=%d)", 
	    VARNAME, DATATYPE, ivar_table, ivar_select );
    sprintf(c2err,"Check CUTWIN keys in input file" ); 
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  if ( L_VALID_VAR ) { 
    DOFLAG = DOFLAG_SELECT_APPLY ;    
    if ( L_FITWGT0 )  { DOFLAG = DOFLAG_SELECT_FITWGT0; }
  }
  else
    { DOFLAG = DOFLAG_SELECT_IGNORE ; }

  return(DOFLAG);

} // end set_DOFLAG_SELECT_VAR


// **************************************************
int usesim_CUTWIN(char *varName) {

  // Created Jan 2016
  // Return TRUE if input *varName should be used for
  // simFiles when checking the CUTWIN list.
  // Note that this function does not apply a cut,
  // but determines if a cut should be applied.

  int use ;
  use = 1; 
  if (strcmp(varName,"SIM_TYPE_INDEX" ) == 0 ) { use = 0 ; }   // legacy SIM_GENTYPE
  if (strcmp(varName,"SIM_GENTYPE" )    == 0 ) { use = 0 ; }   // Apr 21 2024
  if (strcmp(varName,"SIM_NONIA_INDEX") == 0 ) { use = 0 ; }  
  if (strcmp(varName,"SIM_NON1A_INDEX") == 0 ) { use = 0 ; }  // 7.31.2018
  if (strcmp(varName,"SIM_TEMPLATE_INDEX") == 0 ) { use = 0 ; }  // 7.31.2018
  return(use);
}


int icut_CUTWIN(char *varName) {

  // Created Nov 2022
  // for input *varName, return icut index in INPUTS.CUTWIN_NAME_LIST array.
  // Return -9 if there is no CUTWIN for *varName.

  int  i, icut = -9;
  char *tmpName;
  char fnam[] = "icut_CUTWIN";  (void)fnam;

  // ---------- BEGIN -----------

  for(i=0; i < INPUTS.SELECT_CUTWIN.NVAR; i++ ) {
    tmpName = INPUTS.SELECT_CUTWIN.NAME_LIST[i] ;
    if ( strcmp(tmpName,varName) == 0 ) { icut = i ; }
  }   
  
  return icut;

} // end icut_CUTWIN

// **************************************************
void parse_FIELDLIST_SELECT(char *item) {

  // Created May 2020
  // break input *item into comma-separated list and load NFIELD values to select events
  // May 26 2026 allocate FIELDLIST with len= MXCHAR_FIELDLIST instead of 20

  int  i ;
  int debug_malloc = INPUTS.debug_malloc ;
  int LDMP = 0 ;
  char fnam[] = "parse_FIELDLIST_SELECT" ;

  // ------------ BEGIN ------------
  
  print_debug_malloc(+1*debug_malloc,fnam);
  for(i=0; i < MXFIELD_OVERLAP; i++ ) 
    { INPUTS.FIELDLIST[i] = (char*) malloc(MXCHAR_FIELDLIST*sizeof(char) ); }

  splitString(item, COMMA, fnam, MXFIELD_OVERLAP,               // inputs
	      &INPUTS.NFIELDLIST, INPUTS.FIELDLIST ); // outputs
  
  if ( LDMP ) {
    for(i=0; i < INPUTS.NFIELDLIST; i++ ) {
      printf(" %s: select FIELD = '%s' \n", 
	     fnam, INPUTS.FIELDLIST[i] ); fflush(stdout);
    }
  }

  return ;

} // end parse_FIELDLIST_SELECT

// **************************************************
void prep_input_repeat(char *callFun) {

  // Call this prep function before repeating a fit.
  // Examples:
  //   + NSPLITRAN>1
  //   + SUBPROCESS called from python fitter
  //   + after crazy fitpar detected
  //
  // Oct 21 2025: 
  //   comment out line with CUTBIT_SPLITRAN to fix D2D bug; not sure why this
  //   seems to work.
  //
  // Feb 19 2026: remove line that was remove Oct 21 2025; this line is essential.

  char fnam[200];
  concat_callfun_plus_fnam(callFun, "prep_input_repeat", fnam);
  // ------------ BEGIN -----------

  fprintf(FP_STDOUT,"%s\n", fnam); fflush(FP_STDOUT);

  // Feb 24 2025 : reset INFO_DATA counters
  INFO_DATA.TABLEVAR.NCONTAM_PASSCUTS = 0;
  INFO_DATA.TABLEVAR.NSN_SPECIA       = 0;
  INFO_DATA.TABLEVAR.NSN_PASSCUTS     = 0;

  // - - - - - -
  FITINP.COVINT_PARAM_FIX   = INPUTS.sigmB ; 
  FITINP.COVINT_PARAM_LAST  = INPUTS.sigmB ; 
  INPUTS.covint_param_step1 = INPUTS.sigint_step1 ; // default COVINT param

  if ( strlen(INPUTS.sigint_fix) > 0 ) {
    sprintf(FITPARNAMES_DEFAULT[IPAR_COVINT_PARAM], "scale_covint"); 
    FITINP.COVINT_PARAM_FIX    = 1.0 ; 
    FITINP.COVINT_PARAM_LAST   = 1.0 ;
    INPUTS.covint_param_step1  = INPUTS.scale_covint_step1 ; 
  }

  recalc_dataCov(); 

  // - - - - - - -

#ifdef USE_SUBPROCESS
  if ( SUBPROCESS.USE ) {
    //printf("   Reset a few CUTBITS \n" );
    int N_PASSCUTS =  0;
    int isn, CUTMASK ;
    int NSN_DATA = INFO_DATA.TABLEVAR.NSN_ALL ; 
    for (isn=0; isn < NSN_DATA; isn++)  {

      CUTMASK = INFO_DATA.TABLEVAR.CUTMASK[isn];
      
      // xxx mark delete Oct 21 2025: this fixes Dust2Dust bug, but not sure why? 
      // Feb 19 2026 : restore this line that was removed Oct 21 2025
      CUTMASK -= ( CUTMASK & CUTMASK_LIST[CUTBIT_SPLITRAN] ) ;  // undo previous GENPDF_rewgt

      if ( SUBPROCESS.NEVT_SIM_PRESCALE > 0 )
	{ CUTMASK -= (CUTMASK & CUTMASK_LIST[CUTBIT_SIMPS] ); } // undo previous prescale
      
      INFO_DATA.TABLEVAR.CUTMASK[isn] = CUTMASK ;
      if ( CUTMASK == 0 ) { N_PASSCUTS++ ; } // diagnostic

    } // end isn
    fprintf(FP_STDOUT,"%s: Reset CUTBITS : %d of %d pass cuts\n", 
	    KEYNAME_SUBPROCESS_STDOUT, N_PASSCUTS, NSN_DATA);
    fflush(FP_STDOUT);
  }

#endif

  return;

} // end prep_input_repeat


// **************************************************
void  SPLITRAN_cutmask(void) {

  // Created July 2012 by R.Kessler
  // set data[n].cutmask for SPLITRAN option.

  int NSN_DATA = INFO_DATA.TABLEVAR.NSN_ALL ;
  int n, snid, bit, CUTMASK ;
  char *name ;

  // ------------------ BEGIN ---------------

  if ( INPUTS.NSPLITRAN <= 1 ) { return ; }

  for (n=0; n < NSN_DATA; ++n)  {

    CUTMASK = INFO_DATA.TABLEVAR.CUTMASK[n];

    // subtract SPLITRAN errbit if it was set earlier
    bit = CUTBIT_SPLITRAN;
    CUTMASK -= (CUTMASK & CUTMASK_LIST[bit]) ;

    // subtract ERRMASK_MINBIN if it was set earlier (May 2019)
    bit = CUTBIT_MINBIN;
    CUTMASK -= (CUTMASK & CUTMASK_LIST[bit] );

    INFO_DATA.TABLEVAR.CUTMASK[n] = CUTMASK; 
 
    // check random-subset option. Assume SN name is integer (i.e., sim)
    // to convert string *name to integer snid.
    // Not clear what happens for data names that are string.
    name = INFO_DATA.TABLEVAR.name[n];
    sscanf( name, "%d", &snid ); // problem with string?
    if ( SPLITRAN_ACCEPT(n,snid) == 0 ) 
      { setbit_CUTMASK(n, CUTBIT_SPLITRAN, &INFO_DATA.TABLEVAR );    }
  }

  return ;

} // end of SPLITRAN_cutmask


// **************************************************
int SPLITRAN_ACCEPT(int isn, int snid) {

  // Created july 2012 by R.Kessler
  // return 1 if this isn is accepted; 0 otherwise
  // Use integer SNID so that the same SN are used
  // for analyses with slightly different cuts.
  //
  
  int jj;

  if ( INPUTS.NSPLITRAN <= 1 ) { return 1; }

  jj = (snid % INPUTS.NSPLITRAN) + 1 ;

  if ( jj == NJOB_SPLITRAN ) 
    { return 1; }
  else if ( INPUTS.JOBID_SPLITRAN > INPUTS.NSPLITRAN ) 
    { return 1; } // for SPLITRAN summary only
  else
    { return 0; }

} // end of SPLITRAN_ACCEPT


// ======================================
void  CPU_SUMMARY(void) {

  int NFIT = NCALL_SALT2mu_DRIVER_EXEC;
  fprintf(FP_STDOUT,"\n NFIT_EXEC = %d\n", NFIT);
  if ( NFIT > 1 )
    { fprintf(FP_STDOUT,"   (first %d FIT attempts resulted in crazy M0 errors)\n", NFIT-1); }


  int  NERR  = NWARN_CRAZYERR[NCALL_SALT2mu_DRIVER_EXEC];
  if ( NERR > 0 ) {     
    fprintf(FP_STDOUT,"\n !!!! %s ERROR detected; see CRAZY messages above !!! \n", YAMLKEY_BAD_OUTPUT);
  }


  // - - - - - - - - 
  // Created Nov 22 2017
  fprintf(FP_STDOUT, "\n PROCESS-TIME SUMMARY: \n");

  char str_cputime[60];
  sprintf(str_cputime,"%s(FIT)", STRING_CPUTIME_PROC_ALL);
  print_cputime(t_end_init, str_cputime, UNIT_TIME_MINUTE, 0);

  sprintf(str_cputime,"%s(INIT+FIT)", STRING_CPUTIME_PROC_ALL);
  print_cputime(t_start, str_cputime, UNIT_TIME_MINUTE, 0);


  fprintf(FP_STDOUT, "\n");
  fflush(FP_STDOUT);

} // end CPU_SUMMARY

// **************************************************
void parse_ZPOLY_COVMAT(char *item) {

  // Created 4.23.2012 by R.Kessler
  // Parse string of the form
  //   ZPOLY_[covterm] = IDSURVEY a0 a1 a2 a3 a4
  // and fill INPUTS_ZPOLY_COVMAT.XXX array

  int order, i, IDSURVEY, LKEY, ISP_SURVEY, NTMP ;
  double tmp[50] ;
  double *ptr_ZPOLY ;

  char  local_item[200], KEY[60], key[60], *ptrtok, c1[2] ;
  char  fnam[] = "parse_ZPOLY_COVMAT" ;

  // ----------- BEGIN ----------

  sprintf(local_item,"%s", item);
  ptrtok = strtok(local_item," ");

  for ( i=0; i <= ORDER_ZPOLY_COVMAT+2; i++ ) {

    if ( i == 0 ) 
      { sscanf ( ptrtok, "%s", KEY ); } // ZPOLY_XXX
    else if ( i == 1 ) 
      { sscanf ( ptrtok, "%d", &IDSURVEY ); } 
    else {
      order = i-2;
      sscanf ( ptrtok, "%le", &tmp[order] ); 
    } 
    
    ptrtok = strtok(NULL, " ");
  }

  // translate absolute IDSURYVEY into sparse ISP_SURVEY=0,1,2 ...

  NTMP = INPUTS_ZPOLY_COVMAT.NSURVEY ;
  ISP_SURVEY = -9;
  for ( i=0; i < NTMP; i++ ) {
    if ( IDSURVEY == INPUTS_ZPOLY_COVMAT.IDSURVEY_LIST[i] ) {
      ISP_SURVEY = i;
    }
  }

  // if we have not found IDSURVEY above, then increment sparse index
  if ( ISP_SURVEY < 0 ) { 
    INPUTS_ZPOLY_COVMAT.NSURVEY++ ;
    ISP_SURVEY = INPUTS_ZPOLY_COVMAT.NSURVEY-1 ;
    INPUTS_ZPOLY_COVMAT.IDSURVEY_LIST[ISP_SURVEY] = IDSURVEY ;
  }

  // strip off part of KEY that is after ZPOLY but before '='
  // i.e, if KEY  = 'ZPOLY_sigmB=' then key = 'sigmB'
  LKEY = strlen(KEY);
  key[0] = 0 ;
  ptr_ZPOLY = &tmp[0] ; // anything to avoid compile error

  for ( i=6; i < LKEY-1; i++ ) { 
    sprintf(c1, "%c",  KEY[i]);
    strcat(key,c1);  
  }

  if ( strcmp(key,"sigmB") == 0 ) 
    { ptr_ZPOLY = INPUTS_ZPOLY_COVMAT.sigmB[ISP_SURVEY] ; }
  else if ( strcmp(key,"sigx1") == 0 ) 
    { ptr_ZPOLY = INPUTS_ZPOLY_COVMAT.sigx1[ISP_SURVEY] ; }
  else if ( strcmp(key,"sigc") == 0 ) 
    { ptr_ZPOLY = INPUTS_ZPOLY_COVMAT.sigc[ISP_SURVEY] ; }
  else if ( strcmp(key,"xi01") == 0 ) 
    { ptr_ZPOLY = INPUTS_ZPOLY_COVMAT.xi01[ISP_SURVEY] ; }
  else if ( strcmp(key,"xi0c") == 0 ) 
    { ptr_ZPOLY = INPUTS_ZPOLY_COVMAT.xi0c[ISP_SURVEY] ; }
  else if ( strcmp(key,"xi1c") == 0 ) 
    { ptr_ZPOLY = INPUTS_ZPOLY_COVMAT.xi1c[ISP_SURVEY] ; }
  else {
    sprintf(c1err,"Could not parse '%s' (key=%s)", KEY, key );
    sprintf(c2err,"Check ZPOLY keys in SALT2mu input file");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  // load polynomial parameters
  for ( i=0; i <= ORDER_ZPOLY_COVMAT; i++ ) 
    {  ptr_ZPOLY[i] = tmp[i] ; }

  /*
  printf("\t xxx KEY = %s(%s)   |  IDSURVEY=%d  ISP_SURVEY=%d\n", 
	 KEY, key, IDSURVEY, ISP_SURVEY);
  printf("\t xxx a0-a3 = %f,%f,%f,%f \n",
	 tmp[0], tmp[1], tmp[2], tmp[3] );
  */

} // end of parse_ZPOLY


// *********************************************
void  load_ZPOLY_COVMAT(int IDSURVEY, double Z ) {

  // Created 4/23/2012 by R.Kessler
  // Load ZPOLY_COVMAT scatter matrix for this IDSURYEY and redshift Z.
  // Bail if ZPOLY params are not stored for this IDSURVEY.

  double sigmB, sigx1, sigc, xi01, xi0c, xi1c ;
  int i, l,m, ISP_SURVEY;
  char fnam[] = "load_ZPOLY_COVMAT" ;  (void)fnam;

  // ------------ BEGIN -----------

  // init matrix to zero
   for (l=0; l < 3; l++) {
     for (m=0; m<3; m++) { 
       FITINP.ZPOLY_COVMAT[l][m] = 0.0 ;
     }
   }

  // first check of this IDSURVEY is defined in the 
  // INPUTS_ZPOLY_COVMAT struct
  ISP_SURVEY = -9;
  for ( i=0; i < INPUTS_ZPOLY_COVMAT.NSURVEY; i++ ) {
    if ( IDSURVEY == INPUTS_ZPOLY_COVMAT.IDSURVEY_LIST[i] ) 
      {  ISP_SURVEY = i; }    
  }


  if ( ISP_SURVEY < 0 ) { return ; }

  sigmB = sum_ZPOLY_COVMAT(Z, INPUTS_ZPOLY_COVMAT.sigmB[ISP_SURVEY] );
  sigx1 = sum_ZPOLY_COVMAT(Z, INPUTS_ZPOLY_COVMAT.sigx1[ISP_SURVEY] );
  sigc  = sum_ZPOLY_COVMAT(Z, INPUTS_ZPOLY_COVMAT.sigc[ISP_SURVEY] );
  xi01  = sum_ZPOLY_COVMAT(Z, INPUTS_ZPOLY_COVMAT.xi01[ISP_SURVEY] );
  xi0c  = sum_ZPOLY_COVMAT(Z, INPUTS_ZPOLY_COVMAT.xi0c[ISP_SURVEY] );
  xi1c  = sum_ZPOLY_COVMAT(Z, INPUTS_ZPOLY_COVMAT.xi1c[ISP_SURVEY] );  
 
  FITINP.ZPOLY_COVMAT[INDEX_d][INDEX_d]   = sigmB*sigmB;
  FITINP.ZPOLY_COVMAT[INDEX_s][INDEX_s]   = sigx1*sigx1;
  FITINP.ZPOLY_COVMAT[INDEX_c][INDEX_c]   = sigc*sigc;
  FITINP.ZPOLY_COVMAT[INDEX_d][INDEX_s]   = xi01*(sigmB*sigx1);
  FITINP.ZPOLY_COVMAT[INDEX_d][INDEX_c]   = xi0c*(sigmB*sigc);
  FITINP.ZPOLY_COVMAT[INDEX_s][INDEX_d] = 
    FITINP.ZPOLY_COVMAT[INDEX_d][INDEX_s];
  FITINP.ZPOLY_COVMAT[INDEX_s][INDEX_c]  = xi1c*(sigx1*sigc);
  FITINP.ZPOLY_COVMAT[INDEX_c][INDEX_d]  = 
    FITINP.ZPOLY_COVMAT[INDEX_d][INDEX_c] ;
  FITINP.ZPOLY_COVMAT[INDEX_c][INDEX_s]  = 
    FITINP.ZPOLY_COVMAT[INDEX_s][INDEX_c] ;

} // end of load_ZPOLY_COVMAT


double sum_ZPOLY_COVMAT(double Z, double *polyPar) {
  int i;
  double xi, sum, par ;
  char fnam[] = "sum_ZPOLY_COVMAT" ;  (void)fnam;
  // ----------- BEGIN -----------------

  sum = 0.0 ;
  for ( i=0; i <= ORDER_ZPOLY_COVMAT; i++ ) {
    xi   = (double)i;
    par  = polyPar[i];
    sum += (par * pow(Z,xi) );
  }
  return sum ;
} // end of sum_ZPOLY_COVMAT


// *********************************************
void prep_input_driver(void) {

  // May 9 2019: check INPUTS.fixpar_all

  int  nfile_biasCor = INPUTS.nfile_biasCor ;
  char *varname_pIa  = INPUTS.varname_pIa ;
  bool DO_COVADD     = (INPUTS.opt_biasCor & MASK_BIASCOR_MUCOVADD) > 0;

  int  NFITPAR, ifile, NTMP=0, USE_CCPRIOR, USE_CCPRIOR_H11, OPT, i ;
  int  OPTMASK;
  bool EXIST_pIa ;
  char fnam[] = "prep_input_driver";

  // ------------ BEGIN -----------

  if ( nfile_biasCor > 0 ) {
    if ( IGNOREFILE(INPUTS.fieldGroup_biasCor)==0 )
      {  INPUTS.use_fieldGroup_biasCor = 1; }

    if ( IGNOREFILE(INPUTS.fieldList_biasCor)==0 )
      {  INPUTS.use_fieldList_biasCor = 1; }  // Jun 2026

    if ( IGNOREFILE(INPUTS.surveyGroup_biasCor)==0 )
      {  INPUTS.use_surveyGroup_biasCor = 1; }
  }

  if ( INPUTS.cat_only ) 
    { prep_input_varname_missing(); return; }


  // for cutwin_only, disable bcor and ccprior unless chi2max cut is set
  if ( INPUTS.cutwin_only ) {
    INPUTS.fixpar_all = 1;
    INPUTS.ndump_nobiasCor = 0;

    if ( INPUTS.iflag_chi2max == 0 ) {
      // if no chi2max cut, disable bcor and ccprior
      if ( INPUTS.nfile_biasCor > 0 ) {
	INPUTS.nfile_biasCor         = 0 ;
	INPUTS.simFile_biasCor[0][0] = 0 ;
	INPUTS.opt_biasCor           = 0 ;
      }
      if ( INPUTS.nfile_CCprior > 0 ) {
	INPUTS.nfile_CCprior = 0 ;
	INPUTS.simFile_CCprior[0][0] = 0 ;
      }
      
      INFO_CCPRIOR.USE = INFO_CCPRIOR.USEH11 = 0;
      varname_pIa[0]   = 0;
    } // end cutwin_only
    else {
      //INPUTS.opt_biasCor |= MASK_BIASCOR_noCUT; // do not make biascor cut
    }
  }

  // July 2023: check for alternate LC fit model(s)
  if ( strcmp(INPUTS.model_lcfit,"SALT2") == 0 ) {
    INPUTS.ISMODEL_LCFIT_SALT2  = true ;
    M0_DEFAULT                  = M0_DEFAULT_SALT2;
    for (i = 0 ; i < 3; i++){
      BIASCOR_MINVAL_LCFIT[i] = BIASCOR_MINVAL_SALT2[i] ; 
      BIASCOR_MAXVAL_LCFIT[i] = BIASCOR_MAXVAL_SALT2[i] ;
      BIASCOR_BINSIZE_LCFIT[i]= BIASCOR_BINSIZE_SALT2[i] ;
      sprintf(BIASCOR_NAME_LCFIT[i], "%s", BIASCOR_NAME_SALT2[i]); 
    }
    sprintf(BIASCOR_NAME_LCFIT[INDEX_mu], "%s", VARNAME_SALT2_mu );
  }
  else if ( strcmp(INPUTS.model_lcfit,"BAYESN") == 0 ) {
    INPUTS.ISMODEL_LCFIT_BAYESN = true ;
    M0_DEFAULT                  = M0_DEFAULT_BAYESN;
    for (i = 0 ; i < 3; i++){
      BIASCOR_MINVAL_LCFIT[i] = BIASCOR_MINVAL_BAYESN[i] ; 
      BIASCOR_MAXVAL_LCFIT[i] = BIASCOR_MAXVAL_BAYESN[i] ;
      BIASCOR_BINSIZE_LCFIT[i]= BIASCOR_BINSIZE_BAYESN[i] ;
      sprintf(BIASCOR_NAME_LCFIT[i], "%s", BIASCOR_NAME_BAYESN[i]); 
    }
    sprintf(BIASCOR_NAME_LCFIT[INDEX_mu], "%s", VARNAME_BAYESN_mu );

    if ( INPUTS.opt_biasCor > 0 ) { INPUTS.opt_biasCor |= MASK_BIASCOR_MU; }
  }
  else {
    sprintf(c1err,"Unknown LCFIT model model_lcfit='%s'", 
	    INPUTS.model_lcfit);
    sprintf(c2err,"Expecting SALT2 or BAYESN (see model_lcfit");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);     
  }
  printf("\n ******* LCFIT MODEL PAR FROM %s (M0_DEFAULT=%.1f) ******* \n\n", 
	 INPUTS.model_lcfit, M0_DEFAULT );
  fflush(stdout);

  // - - - - -
  for(i=0; i < MXEVENT_TYPE; i++ )  {
    USE_EVENT_TYPE[i] = false; 
    VERSION_PHOTOMETRY_EVENT_TYPE[i][0] = 0 ;
  }

  prep_debug_flag();

  // check option to select only true SNIA and ignore CC prior
  if ( INPUTS.select_trueIa ) { prep_input_trueIa(); }

  USE_CCPRIOR      = INFO_CCPRIOR.USE; 
  USE_CCPRIOR_H11  = INFO_CCPRIOR.USEH11; 

  ENVreplace("init",fnam,1); 

  // substitute ENV for filenames
  if ( INPUTS.nfile_data <= 0 ) {
    sprintf(c1err,"No input data (fitres files) !!!");
    sprintf(c2err,"Check datafile=%.*s", MXCHAR_MSGERR-10, INPUTS.dataFile_string); 
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }

  for(ifile=0; ifile < INPUTS.nfile_data; ifile++ ) 
    { ENVreplace(INPUTS.dataFile[ifile],fnam,1); }

  for(ifile=0; ifile < INPUTS.nfile_biasCor; ifile++ ) 
    { ENVreplace(INPUTS.simFile_biasCor[ifile],fnam,1); }

  for(ifile=0; ifile < INPUTS.nfile_CCprior; ifile++ ) 
    { ENVreplace(INPUTS.simFile_CCprior[ifile],fnam,1); }

  // check option to fix all parameters and use SALT2mu 
  // as a distance calculator
  if ( INPUTS.fixpar_all ) {
    fprintf(FP_STDOUT, "\n FIXPAR_ALL option -> "
	   "Compute MU from initial values (no floated params)\n\n" );
    fflush(FP_STDOUT);
	   
    for (i=0; i < MAXPAR; i++)  { INPUTS.ipar[i]=0; }
    INPUTS.uM0           = 0 ;
    INPUTS.fitflag_sigmb = 0 ;
    INPUTS.nzbin         = 1 ;
    INPUTS.nlogzbin      = 0 ;
  }

  // make sure that only one method is specified for number of z bins.
  if ( INPUTS.nzbin    > 0 ) { NTMP++; }
  if ( INPUTS.nlogzbin > 0 ) { NTMP++; }
  if ( strlen(INPUTS.zbinuser) > 0 ) { NTMP++ ; }
  if ( NTMP != 1 ) {
    print_preAbort_banner(fnam);
    printf("\t nzbin=%d      \n",  INPUTS.nzbin);
    printf("\t nlogzbin=%d   \n",  INPUTS.nlogzbin);
    printf("\t zbinuser='%s' \n",  INPUTS.zbinuser);
    sprintf(c1err,"%d inputs specify number of redshift bins.", NTMP);
    sprintf(c2err,"Only one of these must be specified.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  if ( INPUTS.nlogzbin > 0 ) { INPUTS.nzbin = INPUTS.nlogzbin ; }

  NFITPAR = INPUTS.nzbin + MXCOSPAR; // estimate
  if ( NFITPAR >= MAXPAR_MINUIT ) {
    sprintf(c1err,"NFITPAR=%d (%d z bins + %d params)",
	    NFITPAR, INPUTS.nzbin, MXCOSPAR );
    sprintf(c2err,"But MAXPAR_MINUIT = %d", MAXPAR_MINUIT );
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  NSIMIa = NSIMCC = NSIMDATA = 0 ;
  NJOB_SPLITRAN = 0;
  
  FITINP.COVINT_PARAM_FIX   = INPUTS.sigmB ;
  FITINP.COVINT_PARAM_LAST  = INPUTS.sigmB ; 
  FITINP.DCHI2RED_DSIGINT   = INPUTS.dchi2red_dsigint; // Mar 25 2022
  INPUTS.covint_param_step1 = INPUTS.sigint_step1 ; // default COVINT param

  if ( DO_COVADD && INPUTS.sigmB > 0.05 ) {
    sprintf(c1err,"initial sigmB (or sig1) = %.3f is too large for MUCOVADD",
	    INPUTS.sigmB);
    sprintf(c2err,"Expect final sigmB near zero --> reduce sigmB (or sig1)");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  // Oct 9 2018: for sigInt(IDSAMPLE), vary global COV scale instead
  //             of varying sigInt.
  if ( strlen(INPUTS.sigint_fix) > 0 ) {
    sprintf(FITPARNAMES_DEFAULT[IPAR_COVINT_PARAM], "scale_covint"); 
    FITINP.COVINT_PARAM_FIX    = 1.0 ; 
    FITINP.COVINT_PARAM_LAST   = 1.0 ;
    INPUTS.covint_param_step1  = INPUTS.scale_covint_step1 ; 
  }
    
  fprintf(FP_STDOUT, "zmin =%f zmax =%f bins=%i \n",
	 INPUTS.zmin, INPUTS.zmax, INPUTS.nzbin);

  if ( INPUTS.nzbin >= MXz ) {
    sprintf(c1err,"nzbin=%d exceeds bound of MAXBIN_z=%d", 
	    INPUTS.nzbin, MXz);
    sprintf(c2err,"Check 'bins=' key in input file.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);   
  }


  if ( INPUTS.ISMODEL_LCFIT_SALT2 ) {
    fprintf(FP_STDOUT, "x1min/x1max = %.3f / %.3f \n", 
	    INPUTS.x1min, INPUTS.x1max);
    fprintf(FP_STDOUT, "cmin/cmax   = %.3f / %.3f \n", 
	    INPUTS.cmin, INPUTS.cmax);
  }
  else if ( INPUTS.ISMODEL_LCFIT_BAYESN ) {
    fprintf(FP_STDOUT, "thetamin/thetamax = %.3f / %.3f \n", 
	    INPUTS.thetamin, INPUTS.thetamax);
    fprintf(FP_STDOUT, "avmin/avmax   = %.3f / %.3f \n", 
	    INPUTS.avmin, INPUTS.avmax);

  }


  fprintf(FP_STDOUT, "logmass_min/max = %.3f/%.3f \n", 
	 INPUTS.logmass_min, INPUTS.logmass_max);
  fprintf(FP_STDOUT, "H0=%f \n", INPUTS.H0);
  fprintf(FP_STDOUT, "Nominal M0=%f \n", M0_DEFAULT);
  fprintf(FP_STDOUT, "zpecerr(override)   = %.5f \n", INPUTS.zpecerr );
  fprintf(FP_STDOUT, "dsigint/dz(lensing) = %.4f \n", INPUTS.lensing_zpar );

  if (INPUTS.uave) 
    { fprintf(FP_STDOUT, "Use average M0.\n"); }
  else 
    { fprintf(FP_STDOUT, "Use nominal M0.\n"); }
  if ( INPUTS.fitflag_sigmb )  { 
    fprintf(FP_STDOUT, "Will fit for sig1 such that chi2/N ~ 1.0\n");
    fprintf(FP_STDOUT, "Will use sig1tol=%f . \n", INPUTS.redchi2_tol);
    fprintf(FP_STDOUT, "Will allow max sigmb iterations=%d .\n", MAXFITITER); 
  }
  

  fprintf(FP_STDOUT, "uM0=%d --> ", INPUTS.uM0 ) ;
  if ( INPUTS.uM0 == M0FITFLAG_CONSTANT ) 
    { fprintf(FP_STDOUT, "M0 fixed. \n"); }
  else if ( INPUTS.uM0 == M0FITFLAG_ZBINS_FLAT ) 
    { fprintf(FP_STDOUT, "M0 floated in each z bin. \n"); }
  else if ( INPUTS.uM0 == M0FITFLAG_ZBINS_INTERP ) 
    { fprintf(FP_STDOUT, "M0 floated in each z bin,and interpolated. \n"); }
  else
    { fprintf(FP_STDOUT, "M0 option not defined ???\n"); }

  if ( INPUTS.uzsim ) { fprintf(FP_STDOUT, "REDSHIFT CHEAT: z -> simz \n");  }

  fflush(FP_STDOUT);

  if ( INPUTS.prescale_simData > 1.0 ) {
    fprintf(FP_STDOUT, "PRE-SCALE SIMDATA by %.1f \n", 
	    INPUTS.prescale_simData);
  }
  if ( INPUTS.prescale_simIa > 1.0 ) {
    fprintf(FP_STDOUT, "PRE-SCALE SIMIa by %.1f \n", 
	    INPUTS.prescale_simIa);
  }
  if ( INPUTS.prescale_simCC > 1.0 ) {
    fprintf(FP_STDOUT, "PRE-SCALE SIMCC by %.1f \n", 
	    INPUTS.prescale_simCC);
  }

  prep_input_zrate_scale();

  int  ISFILE_BIASCOR = ( INPUTS.nfile_biasCor > 0 );
  // check for default biasCor option
  if ( ISFILE_BIASCOR ) {
    if ( INPUTS.opt_biasCor == 0 ) 
      { INPUTS.opt_biasCor = MASK_BIASCOR_DEFAULT; }

    if ( INPUTS.use_fieldGroup_biasCor || 
	 INPUTS.use_fieldList_biasCor  || 
	 INPUTS.use_surveyGroup_biasCor ) 
      { INPUTS.opt_biasCor |= MASK_BIASCOR_SAMPLE ;  }
  }

  // check for incompatible biasCor args
  if ( INPUTS.opt_biasCor > 0 && ISFILE_BIASCOR==0 ) {
    sprintf(c1err,"opt_biascor=%d but simfile_biascor is not defined .",
	    INPUTS.opt_biasCor);
    sprintf(c2err,"Provide simfile_biascor, or set opt_biascor=0");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }
  
  // if CCprior is not set then make sure to fix scalePCC and sigint
  if ( !USE_CCPRIOR  ) {
    if ( strlen(varname_pIa) > 0 ) {
      sprintf(c1err,"Illegal varname_pIa=%s without CC prior.", varname_pIa);
      sprintf(c2err,"Must set simfile_ccprior with varname_pIa");
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 	
    }
    INPUTS.ipar[IPAR_scalePCC] = 0 ; // do NOT float scalePCC   
  }
  else {
    if ( strlen(varname_pIa) == 0 ) {
      sprintf(c1err,"missing required varname_pIa with CC prior.");
      sprintf(c2err,"Must set varname_pIa with simfile_ccprior");
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 	
    }

    INPUTS.ipar[IPAR_COVINT_PARAM] = 0 ;  // do not float sigint
    INPUTS.parval[IPAR_COVINT_PARAM] = INPUTS.sigmB; 
    prep_input_probcc0();

    if ( INPUTS.ipar[IPAR_scalePCC] == 2 ) 
      { sprintf(FITPARNAMES_DEFAULT[IPAR_scalePCC], "scalePIa"); }
  } 

  // if scalePCC=0 and is fixed, turn off CC prior
  if( INPUTS.ipar[IPAR_scalePCC] == 0  && 
      fabs(INPUTS.parval[IPAR_scalePCC]) < 0.000001 )  { 

    if ( INPUTS.nfile_CCprior > 0 ) {
      fprintf(FP_STDOUT, "\t WARNING: scalePCC(u13,p13)=0,0 --> "
	     "turn off CC prior\n");
      fflush(FP_STDOUT);
    }

    INPUTS.nfile_CCprior = 0 ;
    INFO_CCPRIOR.USE = 0; 

  }


  if ( INPUTS.force_pIa >= 0.0 ) 
    { fprintf(FP_STDOUT, " force_pIa = %.3f \n", INPUTS.force_pIa ); }

  if ( INPUTS.perfect_pIa ) 
    { fprintf(FP_STDOUT," force_pIa = 1 or 0 for true SNIa or SNCC \n"); }


  // if there is no user-defined selection of fit params,
  // then float everything. Otherwise stick with user choices.
  if ( USE_CCPRIOR_H11 ) {
    int ipar, IPAR;
    if ( !INPUTS.ipar[IPAR_scalePCC] )
      { INPUTS.ipar[IPAR_scalePCC] = 1; }

    if ( NPAR_H11_USER == 0 ) {
      // use all of the default H11 parameters
      for(ipar=0; ipar < NPAR_H11_TOT; ipar++ ) 
	{ INPUTS.ipar[IPAR_H11+ipar]=1; }
    }
    else {
      // user params from input file only; 
      // make sure un-used parameter values are zero
      for(ipar=0; ipar < NPAR_H11_TOT; ipar++ ) {
	IPAR = IPAR_H11 + ipar ;
	if ( INPUTS.ipar[IPAR] == 0 ) { INPUTS.parval[IPAR]=0.0; }	
      }
    }
  } // end USE_CCPRIOR_H11


  // ----------------------------------------
  prep_fitpar();


  if (INPUTS.zmax <= INPUTS.zmin) {
    sprintf(c1err, "Invalid z range zmin=%f zmax=%f",
	    INPUTS.zmin,INPUTS.zmax);
    sprintf(c2err,"Check inputs zmin and zmax");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 	
  }

  // check if there is a CUTWIN on pIa 
  INPUTS.APPLY_CUTWIN_pIa = ( icut_CUTWIN(varname_pIa) >= 0 );
  EXIST_pIa               = ( strlen(varname_pIa) > 0) ;
  INFO_DATA.TABLEVAR.REQUIRE_pIa    = EXIST_pIa ;
  INFO_BIASCOR.TABLEVAR.REQUIRE_pIa = EXIST_pIa && INPUTS.APPLY_CUTWIN_pIa ;
  INFO_CCPRIOR.TABLEVAR.REQUIRE_pIa = EXIST_pIa && INPUTS.APPLY_CUTWIN_pIa ;

  INFO_DATA.NFIELD_TOT = 0 ;

  // sanity checks on fitting for GAMMA0 (mag step across host logmass)
  if ( INPUTS.USE_GAMMA0 ) {
    double TAU   = INPUTS.parval[IPAR_LOGMASS_TAU] ;
    if ( TAU < 0.001 ) {
      sprintf(c1err,"Invalid LOGMASS_TAU = %.4f for gammma0 fit", TAU);  
      sprintf(c2err,"logmasss_tau(p8) should be at least .01");
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }
  }


  // - - - - -
  prep_input_load_COSPAR(INPUTS.COSPAR);         // this might change due to blinding
  prep_input_load_COSPAR(INPUTS.COSPAR_UNBLIND); // this never changes
  
  INPUTS.FLOAT_COSPAR=0;
  if ( INPUTS.ipar[IPAR_OL] ) { INPUTS.FLOAT_COSPAR=1; }
  if ( INPUTS.ipar[IPAR_Ok] ) { INPUTS.FLOAT_COSPAR=1; }
  if ( INPUTS.ipar[IPAR_w0] ) { INPUTS.FLOAT_COSPAR=1; }
  if ( INPUTS.ipar[IPAR_wa] ) { INPUTS.FLOAT_COSPAR=1; }

  if ( INPUTS.GENPOLY_MUREF.ORDER >= 0 ) {
    print_GENPOLY(&INPUTS.GENPOLY_MUREF);
    printf("\t set uM0=2 to interpolate between redshift bins.\n");
    printf("\t disable chi2max cut.\n");
    printf("\n"); fflush(stdout);

    INPUTS.uM0 = 2;
    INPUTS.iflag_chi2max = 0;
  }


  INFO_DATA.USE_IZBIN_from_CIDFILE = false;
  INFO_DATA.NCHANGE_IZBIN = 0;
  if ( INPUTS.ncidFile_data > 0 ) {
    printf("\n");
    OPT = INPUTS.acceptFlag_cidFile_data;
    OPTMASK = 1; // match CID only
    if ( INPUTS.izbin_from_cidFile ) { OPTMASK += 64; }

    // init hash table 
    match_cidlist_init(BLANK_STRING, &OPTMASK, BLANK_STRING); 
    for(ifile=0; ifile < INPUTS.ncidFile_data; ifile++ )  { 
      parse_cidFile_data(OPT, INPUTS.cidFile_data[ifile] ); 
    }
    printf("\n"); fflush(stdout);
  }


  prep_input_varname_missing();
  
  fprintf(FP_STDOUT, "\n"); fflush(FP_STDOUT);

  // Aug 2026: echo opt_chi2max here, at the END of prep_input_driver,
  // because keys parsed above can still switch the cut off (e.g. muref_zpoly
  // sets iflag_chi2max=0).  Silent for opt_chi2max <= 1.
  if ( INPUTS.opt_chi2max < 0 || INPUTS.opt_chi2max > 3 ) {
    sprintf(c1err,"Invalid opt_chi2max=%d", INPUTS.opt_chi2max);
    sprintf(c2err,"Valid values: 0 (off), 1 (legacy cut), 2 (one re-score), "
	    "3 (anchored iteration).");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }

  // chi2max given without opt_chi2max -> legacy pre-fit cut; an explicit
  // opt_chi2max=0 is indistinguishable from unset and is promoted the same.
  if ( INPUTS.opt_chi2max == 0 && INPUTS.iflag_chi2max != 0 )
    { INPUTS.opt_chi2max = 1; }

  if ( INPUTS.opt_chi2max >= 2 ) {
    char reason[100];  reason[0] = 0 ;
    if      ( INPUTS.iflag_chi2max == 0 )      
      { sprintf(reason,"no active chi2max cut"); }
    else if ( INPUTS.SELECT_CUTWIN.L_DISABLE ) 
      { sprintf(reason,"cuts disabled by CUTWIN NONE"); }
    else if ( INPUTS.cutwin_only )             
      { sprintf(reason,"cutwin_only -> there is no fit to re-score"); }

    if ( strlen(reason) > 0 ) {
      fprintf(FP_STDOUT, "opt_chi2max=%d --> WARNING: %s; "
	      "key has no effect.\n", INPUTS.opt_chi2max, reason );
    }
    else if ( INPUTS.opt_chi2max >= 3 ) {
      // Aug 2026: refuse combos with no well-defined frozen denominator
      if ( (INPUTS.iflag_chi2max & DOFLAG_SELECT_APPLY) == 0 ) {
	sprintf(c1err,"chi2max(FITWGT0) is not supported with "
		"opt_chi2max=3");
	sprintf(c2err,"Use opt_chi2max=2, or apply chi2max as a cut.");
	errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
      }
      if ( INFO_CCPRIOR.USE ) {
	sprintf(c1err,"A CC prior is not supported with opt_chi2max=3");
	sprintf(c2err,"The BEAMS chi2 has no single frozen denominator; "
		"use opt_chi2max=2.");
	errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
      }
      fprintf(FP_STDOUT,
	      "opt_chi2max=3 --> anchored fixed-point iteration:\n"
	      "\t pass 1 fits the FULL sample (chi2max scored, not applied) "
	      "and freezes\n"
	      "\t the per-event scoring denominator at ITS converged error "
	      "model; then\n"
	      "\t membership is iterated (<= %d passes) against the current "
	      "mean model.\n"
	      "\t The FITTED sigint is the ordinary trimmed-sample sigint; "
	      "only the\n"
	      "\t SCORING denominator is anchored.\n",
	      MXITER_CHI2MAX_RESCORE );
    }
    else {
      fprintf(FP_STDOUT, "opt_chi2max=%d --> re-score chi2max once vs. "
	      "the converged fit, then refit once.\n",
	      INPUTS.opt_chi2max );
    }
    fflush(FP_STDOUT);
  }

  INFO_DATA.TABLEVAR.EVENT_TYPE    = EVENT_TYPE_DATA ;
  INFO_BIASCOR.TABLEVAR.EVENT_TYPE = EVENT_TYPE_BIASCOR ;
  INFO_CCPRIOR.TABLEVAR.EVENT_TYPE = EVENT_TYPE_CCPRIOR ;


  // Sep 2020: thread checks
  int nthread = INPUTS.nthread ;
  if ( nthread > 1 ) {
    if ( nthread >= MXTHREAD ) {
      sprintf(c1err, "nthread=%d exceeds bound of MXTHREAD=%d", 
	      nthread, MXTHREAD );
      sprintf(c2err, "Either reduce nthread or increase MXTHREAD");
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }
  }


  return ;

} // end of prep_input_driver


// ===================================
void  prep_fitpar(void) {

  // Created July 2023
  // set parameter bounds for each fit par
  //
  // Aug 05 2026 TZ Tang: add broken-alpha params p24-p27 and call
  //              prep_input_broken_alpha()

  char usage[10];
  double a0=-9.0, a1=-9.0, b0=-9.0, b1=-9.0, g0=-9.0, g1=-9.0 ;
  double *val  = INPUTS.parval;
  int    *ipar = INPUTS.ipar;  // 0=fix, 1=float

  char fnam[] = "prep_fitpar";  (void)fnam;

  // ------------- BEGIN --------------

  if ( INPUTS.ISMODEL_LCFIT_SALT2 ) {
    a0 =  0.02; a1 = 0.30 ; 
    b0 =  1.00; b1 = 6.00 ; 
    g0 = -0.50; g1 = 0.50 ; 
  }
  else if ( INPUTS.ISMODEL_LCFIT_BAYESN ) {
    a0 = -9.0; a1 = 9.0 ;
    b0 = -9.0; b1 = 9.0 ;
    g0 = -0.5; g1 = 0.5 ;
  }
  else {

  }


  //         ipar  val      step   bnd0  bnd1 float
  set_fitPar(  1,  val[1],  0.01,  a0,   a1,   ipar[1] ); // alpha (orig)
  set_fitPar(  2,  val[2],  0.30,  b0,   b1,   ipar[2] ); // beta (orig)
  set_fitPar(  3,  val[3],  0.02, -0.50, 0.50, ipar[3] ); // dAlpha/dz
  set_fitPar(  4,  val[4],  0.10, -3.00, 3.00, ipar[4] ); // dBeta/dz
  set_fitPar(  5,  val[5],  0.01,  g0,   g1,   ipar[5] ); // gamma0
  set_fitPar(  6,  val[6],  0.01, -2.00, 2.00, ipar[6] ); // gamma1
  set_fitPar(  7,  val[7],  0.10,  9.00,11.00, ipar[7] ); // logmass_cen
  set_fitPar(  8,  val[8],  0.01,  8.0E-4,1.00,ipar[8] ); // logmass_tau
  set_fitPar(  9,  val[9],  0.05,  0.00, 2.00, ipar[9] ); // Omega_Lam
  set_fitPar( 10,  val[10], 0.05, -2.00, 5.00, ipar[10] ); // Omega_k
  set_fitPar( 11,  val[11], 0.1,  -3.00, 1.00, ipar[11] ); // w0
  set_fitPar( 12,  val[12], 0.5,  -8.00, 8.00, ipar[12] ); // wa
  set_fitPar( 13,  val[13], 0.05, -0.10,15.00, ipar[13] ); // scale_PCC
  set_fitPar( 14,  val[14], 0.01,  0.00, 0.50, ipar[14] ); // sigint
  set_fitPar( 15,  val[15], 0.02, -0.50, 0.50, ipar[15] ); // dAlpha/dlogMhost
  set_fitPar( 16,  val[16], 0.10, -3.00, 3.00, ipar[16] ); // dBeta/dlogMhost

  // H11 params for CC prior (April 15 2016)
  //         ipar  val   step   bnd1  bnd2 float
  set_fitPar( 17, val[17],  0.1,  -9.0,  9.0,  ipar[17] ); // H11mucc0
  set_fitPar( 18, val[18],  0.2,  -9.0,  9.0,  ipar[18] ); // H11mucc1
  set_fitPar( 19, val[19],  0.5,  -30.0,30.0,  ipar[19] ); // H11mucc2
  set_fitPar( 20, val[20],  0.05,  0.01, 2.0,  ipar[20] ); // H11sig0
  set_fitPar( 21, val[21],  0.05, -9.0,  9.0,  ipar[21] ); // H11sig1
  set_fitPar( 22, val[22],  0.05, -9.0,  9.0,  ipar[22] ); // H11sig2

  // broken-alpha params: two slopes split at x1_cen pivot (Aug 5 2026, TZ Tang)
  // alpha1 bounds are deliberately wider than the SALT2 alpha0 bounds (a0,a1
  // above) because the low-stretch slope can approach 0 or go negative.
  set_fitPar( 24, val[24], 0.01, -0.50, 0.50, ipar[24] ); // alpha1 (x1 < x1_cen branch)
  set_fitPar( 25, val[25], 0.02, -0.50, 0.50, ipar[25] ); // dAlpha1/dz
  set_fitPar( 26, val[26], 0.10, -3.00, 3.00, ipar[26] ); // x1_cen pivot
  set_fitPar( 27, val[27], 0.05,  0.00, 9.00, ipar[27] ); // x1_tau sigmoid width

  prep_input_gamma();
  prep_input_broken_alpha();

  int i;
  for (i=0; i < MXCOSPAR;++i)    {

    if ( INPUTS.parstep[i] == 0.0 )   { INPUTS.ipar[i] = 0; } 

    if (INPUTS.ipar[i]==0) 
      { strcpy(usage,"fixed "); }
    else 
      { strcpy(usage,"varied"); }
   
    fprintf(FP_STDOUT, "%s  %s  starting value=%8.3f  (step=%.3f)\n",
	   FITPARNAMES_DEFAULT[i], usage,
	   INPUTS.parval[i], INPUTS.parstep[i] );         
    fflush(FP_STDOUT);
  }

  return;

} // end prep_fitpar


// ===============================================
void  prep_input_zrate_scale(void) {

  // Aug 2025
  // Read 2-column "z scale" file and store contents.
  // Abort if any scale is > 1 since we can only reduce rate, not increase it.
  // This z-dependent scale is equivalent to re-running sim + lcfit with 
  // lower rate in DNDZ sim-input key

  FILE *fp;
  int nzbin = 0, iwd0=0, iwd1=1;
  double z, scale;
  char line[200], ctmp_z[40], ctmp_scale[40];
  char *zrate_scale_file = INPUTS.ZRATE_SCALE.file ;
  char fnam[] = "prep_input_zrate_scale" ;

  // ------------- BEGIN --------------

  if ( strlen(zrate_scale_file) == 0 ) { return; }

  ENVreplace(zrate_scale_file, fnam, 1);

  fp = fopen(zrate_scale_file,"rt");
  check_file_pointer(fp, zrate_scale_file, "rt", fnam);

  print_banner(fnam);  
  fprintf(FP_STDOUT, "\t Read z,scale list from %s\n", zrate_scale_file);

  while ( fgets (line, 200, fp) !=NULL  ) {
    if ( line[0] == ' '    ) { continue ; }
    if ( commentchar(line) ) { continue ; }

    store_PARSE_WORDS(MSKOPT_PARSE_WORDS_STRING, line, fnam);
    get_PARSE_WORD(0, iwd0, ctmp_z,     fnam);
    get_PARSE_WORD(0, iwd1, ctmp_scale, fnam);

    sscanf(ctmp_z,     "%le", &z);
    sscanf(ctmp_scale, "%le", &scale);

    INPUTS.ZRATE_SCALE.redshift_list[nzbin] = z;
    INPUTS.ZRATE_SCALE.scale_list[nzbin]    = scale;

    if ( scale > 1.00000001 ) {
      sprintf(c1err,"Invalid scale = %le at z = %f", scale, z);
      sprintf(c2err,"Scales must be <= 1");
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);       
    }

    fprintf(FP_STDOUT, "\t iz=%2d  z = %.3f -> scale = %.3f \n", nzbin, z, scale);
    fflush(FP_STDOUT);
    nzbin++ ;
  }

  INPUTS.ZRATE_SCALE.nzbin  = nzbin ;

  fclose(fp) ;

  return;

} // end prep_input_zrate_scale


// ========================================
bool accept_zrate_scale(int OPT, char *snid, double z, int EVENT_TYPE ) {

  // Created Aug 2025
  // Return True to accept event based on z-dependent rate-scale.
  //
  // Inputs
  //   OPT :  8-bit -> DUMP
  //   snid:  snid string that is really an integer
  //   z   : redshift
  //   EVENT_TYPE; for messages only; DATA, BIASCOR or CCPRIOR
  //
  // Convert last 3 digits of SNID into integer, then divide by 1000; compare with scale.
  // Example:
  //   Input SNID = 45345643, z = 1.89
  //   Strip off 643 and divide by 1000 -> ran = 0.643
  //   Interpolate zrate_scale vs. z to get value at z
  //   Return True if ran < zrate_scale; false otherwise
  //
  // This function works only if snid string is an integer; i.e., for sims.
  
  bool accept = true;
  int lensnid = strlen(snid);
  int i3;
  double ran, scale ;
  char fnam[] = "accept_zrate_scale" ;

  // ------------ BEGIN -------------

  if ( INPUTS.ZRATE_SCALE.nzbin == 0 ) { return accept; }

  if ( lensnid > 3 ) 
    { sscanf(&snid[lensnid-3], "%d", &i3); }
  else
    { sscanf(snid, "%d", &i3); }

  ran = (double)i3/1000.0;

  // - - - - -
  
  int OPT_INTERP = 1; // 1=linear
  scale = interp_1DFUN(OPT_INTERP, z, 
		       INPUTS.ZRATE_SCALE.nzbin,
		       INPUTS.ZRATE_SCALE.redshift_list,
		       INPUTS.ZRATE_SCALE.scale_list,   fnam);

  // note that if all scale=1 (nominal rate), accept is always true.
  accept = ( ran <= scale ) ;

  bool LDMP = (OPT & 8) > 0 ;
  //   LDMP = ( z>1.8 && z < 1.81 ); 
  if ( LDMP ) {
    char *stype = STRING_EVENT_TYPE[EVENT_TYPE];
    fprintf(FP_STDOUT," xxx -------------------------------------------- \n");
    fprintf(FP_STDOUT," xxx %s DUMP for %s SNID=%s (len=%d)  z = %f \n", 
	    fnam, stype, snid, lensnid,  z);
    fprintf(FP_STDOUT," xxx i3=%d  ran=%.4f  scale=%.4f  accept=%d \n",
	    i3, ran, scale, accept);
    fflush(FP_STDOUT);
  }

  return accept ;
} // end accept_zrate_scale

// =========================
void  prep_input_trueIa(void) {
  // Created Jun 17 2021
  // Disable true CC and CC prior; fit only SNIa 

  int  NFILE = INPUTS.nfile_data;
  int  ifile;
  char fnam[] = "prep_input_trueIa" ;
  // ---------- BEGIN -------------

  sprintf(BANNER,"%s: select only true SNIa; PROBcc -> 0", fnam);
  fprint_banner(FP_STDOUT,BANNER);

  INPUTS.prescale_simCC = 999999.;
  INPUTS.nfile_CCprior  = 0 ;
  INFO_CCPRIOR.USE = INFO_CCPRIOR.USEH11 = 0;

  INPUTS_PROBCC_ZERO.USE       = false ;
  INPUTS_PROBCC_ZERO.ntype     = 0 ;
  INPUTS_PROBCC_ZERO.nidsurvey = 0 ;  

  INPUTS.varname_pIa[0]        = 0;
  INFO_DATA.TABLEVAR.REQUIRE_pIa     = false ;
  INFO_BIASCOR.TABLEVAR.REQUIRE_pIa  = false;
  INFO_CCPRIOR.TABLEVAR.REQUIRE_pIa  = false;
  for(ifile=0; ifile < NFILE; ifile++ ) 
    { INFO_DATA.TABLEVAR.IVAR_pIa[ifile] = -9;  }

  // disable scalePCC (Apr 3 2025) ... probably redundant
  INPUTS.ipar[IPAR_scalePCC]  = 0 ; 

  return;

} // end prep_input_trueIa

// =========================
void prep_debug_flag(void) {

  // -----------------------------------
  // check INPUTS.debug_flag and set internal LEGACY/REFAC options.
  // These options are intended to be temporary to allow switching
  // back and forth between LEGACY/REFAC codes.
  // General convention: 
  //   debug_flag > 0 -> test unreleased refactor
  //   debug_flag < 0 -> switch back to legacy code 

  char fnam[] = "prep_debug_flag";  (void)fnam;

  // --------- BEGIN -----------


  if ( INPUTS.restore_des5yr ) {
    printf("\n RESTORE DES-SN5YR BUG setting mubias=0 for CCprior events.\n");
  }

  if ( INPUTS.restore_sn_unite ) {
    printf("\n RESTORE SN_UNITE sigma_scat using STD instead of MAD.\n");
  }


  if ( INPUTS.restore_bug_sigint0 ) {
    printf("\n RESTORE BUG calling recalc_datacov() when sigint=0 (in prepNextFit)\n");
  }
  
  if ( INPUTS.restore_bug_muzerr ) {
    printf("\n RESTORE BUG for muzerr in biasCor (set to %d)\n", 
	   INPUTS.restore_bug_muzerr);
    fflush(FP_STDOUT);
  }

  if ( INPUTS.restore_bug_ccprior ) {
    printf("\n RESTORE BUG for CCprior norm using bin size\n" );
    fflush(FP_STDOUT);
  }


  if ( INPUTS.restore_bug_mumodel_zhel  ) {
    printf("\n RESTORE BUG for using 1+zHD instead of 1+zhel in mumodel calc\n");
    fflush(FP_STDOUT);
  }
  else {
    printf("\n APPLY BUG-FIX using 1+zhel in mumodel calc.\n");
    fflush(FP_STDOUT);
  }

  if ( INPUTS.debug_flag!=0) {
    printf("\n debug flag set to %d\n", INPUTS.debug_flag );
    fflush(FP_STDOUT);
  }

  // - - - - - -  

  fflush(FP_STDOUT);
  

  return ;

}  // end prep_debug_flag

// =====================================
void prep_input_load_COSPAR(double *COSPAR) {
  char fnam[] = "prep_input_load_COSPAR";  (void)fnam;
  COSPAR[0] = INPUTS.parval[IPAR_OL] ;
  COSPAR[1] = INPUTS.parval[IPAR_Ok] ;
  COSPAR[2] = INPUTS.parval[IPAR_w0] ;
  COSPAR[3] = INPUTS.parval[IPAR_wa] ;
  return ;
}

// **********************************************
void prep_input_probcc0(void) {

  // Created Sep 20 2019 by R.Kessler
  // If using CC prior, process input strings of the form
  //
  //   type_list_probcc0=3,33  
  //        (list of int TYPE values in data header)
  //
  //   idsurvey_list_probcc0=DES,52,53 
  //       (list of string and/or ID from SURVEY.DEF file)
  //
  //  The type and idsurvey lists correspond to spec-confirmed
  //  SNIa, and thus PROBCC is forced explicitly to zero.
  //
  // Feb 2025: load global INFO_CCPRIOR.USE_IDSURVEY[id]

  char *str_type_list     = INPUTS_PROBCC_ZERO.str_type_list ;
  char *str_idsurvey_list = INPUTS_PROBCC_ZERO.str_idsurvey_list ;
  int debug_malloc = INPUTS.debug_malloc ;
  int  LEN_type_list      = strlen(str_type_list);
  int  LEN_idsurvey_list  = strlen(str_idsurvey_list);
  int  DO_PROBCC0, i, itype, id, nval, NERR=0 ;
  int  NUSE, NUSE_IDSURVEY[MXIDSURVEY];
  char *str_values[MXPROBCC_ZERO], *surveyName ;
  char fnam[]  = "prep_input_probcc0" ;

  // ---------------- BEGIN ------------------
  
  DO_PROBCC0 = ( LEN_type_list > 0 || LEN_idsurvey_list > 0 ) ;
  if ( DO_PROBCC0 ) {
    print_debug_malloc(+1*debug_malloc,fnam);
    INPUTS_PROBCC_ZERO.USE = true;
    for(i=0; i < MXPROBCC_ZERO; i++ ) 
      { str_values[i] = (char*)malloc( 80 * sizeof(char) ); }

  }
  else {
    return ;
  }


  // check TYPE from data header
  if ( LEN_type_list > 0 ) {
    splitString(str_type_list, COMMA, fnam, MXPROBCC_ZERO,    // inputs
		&nval, str_values ) ;                    // outputs    
    INPUTS_PROBCC_ZERO.ntype = nval ;
    for(i=0; i < nval; i++ ) {
      sscanf(str_values[i],"%d", &itype);
      INPUTS_PROBCC_ZERO.type_list[i] = itype ;
      fprintf(FP_STDOUT, "\t Force PROB_BBC(CC) = 0 for TYPE = %d\n", itype);
      fflush(FP_STDOUT);
    }
  }
 

  // check survey ID from $SNDATA_ROOT/SURVEY.DEF
  if ( LEN_idsurvey_list > 0 ) {
    splitString(str_idsurvey_list, COMMA, fnam, MXPROBCC_ZERO,    // inputs
		&nval, str_values ) ;                    // outputs    
    INPUTS_PROBCC_ZERO.nidsurvey = nval ;

    for(id=0; id < MXIDSURVEY; id++ )  {
      NUSE_IDSURVEY[id]             = 0; 
      INFO_CCPRIOR.USE_IDSURVEY[id] = false; 
    }


    for(i=0; i < nval; i++ ) {
      INPUTS_PROBCC_ZERO.idsurvey_list[i] = -9 ;

      id = NOINT  ;
      sscanf(str_values[i],"%d", &id);
      if ( id == NOINT ) { 
	// it's a survey name string, so convert back to ID
	id = get_IDSURVEY(str_values[i]);
      }

      if ( id > 0 ) {
	INPUTS_PROBCC_ZERO.idsurvey_list[i] = id ;
	surveyName = SURVEY_INFO.SURVEYDEF_LIST[id];
	NUSE_IDSURVEY[id]++ ;
	INFO_CCPRIOR.USE_IDSURVEY[id] = true; // Feb 2025
	if ( IGNOREFILE(surveyName) ) 
	  { sprintf(surveyName,"UNKNOWN ID->ERROR"); NERR++; }
      }
      else {
	surveyName = str_values[i] ;
	strcat(surveyName," is UNKNOWN->ERROR");
	NERR++ ;
      }

      fprintf(FP_STDOUT, "\t Force PROB_BBC(CC) = 0 for IDSURVEY = %3d (%s)\n", 
	     id, surveyName );

      NUSE=NUSE_IDSURVEY[id];
      if( NUSE > 1 ) {
	fprintf(FP_STDOUT,"\t\t ERROR: IDSURVEY=%d used %d times\n", id, NUSE);
	NERR++ ;
      }

      fflush(FP_STDOUT);
    }
  }

  
  // free string memory
  print_debug_malloc(-1*debug_malloc,fnam);
  for(i=0; i < MXPROBCC_ZERO; i++ ) 
    { free(str_values[i]); }

  // abort on error
  if ( NERR > 0 ) {
    sprintf(c1err,"Found %d errors above.", NERR );
    sprintf(c2err,"check inputs "
	    "type_list_probcc0 and idsurvey_list_probcc0");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  //  debugexit(fnam);

  return;

} // end prep_input_probcc0

int force_probcc0(int itype, int id) {

  // return force = 1 (true) if this type or id should be
  // forced to have probcc=0 (probIa=1).
  //
  // Inputs:
  //   itype = TYPE in data header
  //   id    = IDSURVEY (from SURVEY.DEF file)

  int  ntype     = INPUTS_PROBCC_ZERO.ntype ; 
  int  nidsurvey = INPUTS_PROBCC_ZERO.nidsurvey ; 
  int  force=0, i;
  char fnam[] = "force_probcc0";  (void)fnam;

  // ------------- BEGIN ---------------

  // check legacy option ...
  if ( itype == INPUTS.typeIa_ccprior ) { return(1); }

  // now check newer option.
  if ( !INPUTS_PROBCC_ZERO.USE ) { return(force); }  

  for(i=0; i < ntype; i++ )  { 
    if ( itype == INPUTS_PROBCC_ZERO.type_list[i] ) 
      { return(1) ; }
  }

  for(i=0; i < nidsurvey; i++ )  { 
    if ( id == INPUTS_PROBCC_ZERO.idsurvey_list[i] ) 
      { return(1) ; }
  }

  return(force);

} // end force_probcc0

// **********************************************
void  prep_input_gamma(void) {

  // Created Oct 2018
  // prepare stuff related to gamma0 & gamma1 for HR step.

  int  LDMP = 1;
  char *varname_gamma = INPUTS.varname_gamma ;
  char fnam[] = "prep_input_gamma" ;

  // ---------- BEGIN -------------

  // set USE_GAMMA0 flag if 1) gamma is floated, or 2) initial gamma !=0

  if ( INPUTS.ipar[IPAR_GAMMA0] ) 
    { INPUTS.USE_GAMMA0 = 1; }

  if ( fabs(INPUTS.parval[IPAR_GAMMA0]) > 1.0E-8 ) 
    { INPUTS.USE_GAMMA0 = 1; }

  if ( INPUTS.USE_GAMMA0 == 0 ) { return ; }

  if ( LDMP ) {  printf("\n %s: set USE_GAMMA0 flag \n", fnam); }


  // check if varname_gamma is already on CUTWIN list;
  // if not, then add it to ensure that varname_gamma is read
  // from data file.
  // Oct 29 2020: also replace varname_pIa with actual name

  int  icut;
  bool FOUND_GAMMA = ( icut_CUTWIN(varname_gamma) >= 0 );


  if ( LDMP ) {
    if ( FOUND_GAMMA ) 
      { printf("\t %s already on CUTWIN list. \n", varname_gamma ); }
    else 
      { printf("\t Append %s to CUTWIN list. \n", varname_gamma ); }
  }

  if ( !FOUND_GAMMA ) {
    icut = INPUTS.SELECT_CUTWIN.NVAR ;    
    sprintf(INPUTS.SELECT_CUTWIN.NAME_LIST[icut],"%s", varname_gamma);       
    INPUTS.SELECT_CUTWIN.RANGE_LIST[icut][0] = -9.0E12 ;
    INPUTS.SELECT_CUTWIN.RANGE_LIST[icut][1] = +9.0E12 ;
    INPUTS.SELECT_CUTWIN.NVAR++ ;      
  }


  // load name of fitpar
  sprintf(FITPARNAMES_DEFAULT[IPAR_LOGMASS_CEN],"%s_cen", varname_gamma);
  sprintf(FITPARNAMES_DEFAULT[IPAR_LOGMASS_TAU],"%s_tau", varname_gamma);

  //  debugexit(fnam); // xxxxxx

  return ;

} // end prep_input_gamma


// **********************************************
void  prep_input_broken_alpha(void) {

  // Created Aug 5 2026 by TZ Tang + Claude
  // Aug 05 2026 TZ Tang: add x1_tau (p27) sigmoid-smoothing checks
  // Prepare broken-alpha (two-slope, x1-pivot) params:
  // set USE_ALPHA1 if alpha1 (p24) is floated or fixed at non-zero value.
  // If alpha1 is used but its initial value is not set, default it to the
  // alpha0 initial value so the model starts at the single-alpha limit.

  INPUTS.USE_ALPHA1 = INPUTS.ipar[IPAR_ALPHA1];

  // Aug 11 2026: fixed non-zero alpha1 also enables broken alpha
  if ( fabs(INPUTS.parval[IPAR_ALPHA1]) > 1.0E-8 )
    { INPUTS.USE_ALPHA1 = 1; }

  int  LDMP = 1;
  char fnam[] = "prep_input_broken_alpha" ;

  // ---------- BEGIN -------------

  // set USE_ALPHA1 flag if 1) alpha1 is floated, or 2) initial alpha1 != 0

  if ( INPUTS.USE_ALPHA1 == 0 ) { return ; }

  check_initval(IPAR_ALPHA1, 1.0e-9, 0.4, fnam);
  check_initval(IPAR_X1_CEN, -3.0,   3.0, fnam);

  // fixed x1_tau may be 0 (hard step); floated x1_tau must start
  // above the tau->0 degeneracy where the pivot freezes
  double x1_tau_min = 0.0 ;
  if ( INPUTS.ipar[IPAR_X1_TAU] ) { x1_tau_min = 0.05 ; }
  check_initval(IPAR_X1_TAU, x1_tau_min, 20.0, fnam);

  // floating pivot with hard step -> piecewise-constant chi2; require x1_tau>0
  if ( INPUTS.ipar[IPAR_X1_CEN] && INPUTS.parval[IPAR_X1_TAU] < 1.0E-9 ) {
    sprintf(c1err,"Floating x1_cen (u26=1) requires sigmoid width x1_tau > 0");
    sprintf(c2err,"Set p27 (e.g. p27=0.3), or fix the pivot with u26=0.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }

  // keep floated x1_tau away from the tau->0 limit
  if ( INPUTS.ipar[IPAR_X1_TAU] && INPUTS.parbndmin[IPAR_X1_TAU] < 0.05 ) {
    INPUTS.parbndmin[IPAR_X1_TAU] = 0.05 ;
    if ( LDMP ) {
      fprintf(FP_STDOUT, "\t %s: floated x1_tau lower bound raised "
	      "to %.2f \n", fnam, INPUTS.parbndmin[IPAR_X1_TAU] );
    }
  }

  // broken alpha selects branches with SALT2 stretch x1; abort for BAYESN
  // since the generic stretch there is theta1, not x1 (Aug 5 2026, TZ Tang)
  if ( INPUTS.ISMODEL_LCFIT_BAYESN ) {
    sprintf(c1err,"broken-alpha (alpha1, p24) is not defined for BAYESN model");
    sprintf(c2err,"Remove p24/u24/alpha1 input, or use SALT2 light-curve fits.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }


  /* xxxxxx mark delete 8.11.2026 xxxxxxxxxxx
  // if alpha1 initial value is not set, start it at the alpha0 initial
  // value so that the fit begins at the single-alpha limit.
  if ( fabs(INPUTS.parval[IPAR_ALPHA1]) < 1.0E-12 ) {
    INPUTS.parval[IPAR_ALPHA1] = INPUTS.parval[IPAR_ALPHA0] ;
    if ( LDMP ) {
      fprintf(FP_STDOUT, "\t %s: alpha1 initial value defaults to "
	      "alpha0 = %.4f \n", fnam, INPUTS.parval[IPAR_ALPHA1] );
    }
  }
  xxxxxxxxxx end mark xxxxxxxxx */


  // widen alpha0 bounds (default lower bound 0.02 can derail the
  // high-stretch branch); keep positive lower bound for IDEAL COVINT
  // option, whose get_COVINT_biasCor aborts on alpha < 1E-5.
  if ( (INPUTS.opt_biasCor & MASK_BIASCOR_COVINT) == 0 ) {
    if ( INPUTS.parbndmin[IPAR_ALPHA0] > -0.05 )
      { INPUTS.parbndmin[IPAR_ALPHA0] = -0.05 ; }
  }

  if ( INPUTS.parbndmax[IPAR_ALPHA0] <  0.40 )
    { INPUTS.parbndmax[IPAR_ALPHA0] =  0.40 ; }

  if ( LDMP ) {
    fprintf(FP_STDOUT, "\t %s: alpha0 bounds widened to [%.2f, %.2f] \n",
	    fnam, INPUTS.parbndmin[IPAR_ALPHA0],
	    INPUTS.parbndmax[IPAR_ALPHA0] );
  }

  /* xxxxxxxx mark deelete 
  // floating pivot with hard step -> piecewise-constant chi2; require x1_tau>0
  // xxx mark delet  if ( INPUTS.ipar[IPAR_X1_CEN] && INPUTS.parval[IPAR_X1_TAU] < 1.0E-9 ) {
  if ( !VALID_INITVAL_X1_CEN ) {
    sprintf(c1err,"Floating x1_cen (u26=1) requires sigmoid width x1_tau > 0");
    sprintf(c2err,"Set p27 (e.g. p27=0.3), or fix the pivot with u26=0.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }


  // floated x1_tau starting at 0 has vanishing derivative; start at 0.5
  if ( INPUTS.ipar[IPAR_X1_TAU] && INPUTS.parval[IPAR_X1_TAU] < 0.01 ) {
    INPUTS.parval[IPAR_X1_TAU] = 0.5 ;
    if ( LDMP ) {
      fprintf(FP_STDOUT, "\t %s: floated x1_tau initial value defaults "
	      "to %.2f \n", fnam, INPUTS.parval[IPAR_X1_TAU] );
    }
  }

  // keep floated x1_tau away from the tau->0 limit (pivot freezes there)
  if ( INPUTS.ipar[IPAR_X1_TAU] && INPUTS.parbndmin[IPAR_X1_TAU] < 0.05 ) {
    INPUTS.parbndmin[IPAR_X1_TAU] = 0.05 ;
    if ( LDMP ) {
      fprintf(FP_STDOUT, "\t %s: floated x1_tau lower bound raised "
	      "to %.2f \n", fnam, INPUTS.parbndmin[IPAR_X1_TAU] );
    }
  }
  xxxxxxxxxxxxx end mark xxxxxxxx */


  if ( LDMP ) {
    fprintf(FP_STDOUT, "\n %s: set USE_ALPHA1 flag (broken alpha enabled) \n",
	    fnam );
    fprintf(FP_STDOUT, "\t x1_cen(pivot) initial value = %.4f \n",
	    INPUTS.parval[IPAR_X1_CEN] );
    if ( INPUTS.parval[IPAR_X1_TAU] > 1.0E-9 ) {
      fprintf(FP_STDOUT, "\t sigmoid model: alpha = alpha1_z + "
	      "(alpha0_z - alpha1_z) * S((x1-x1_cen)/x1_tau) \n");
      fprintf(FP_STDOUT, "\t x1_tau(width) initial value = %.4f \n",
	      INPUTS.parval[IPAR_X1_TAU] );
    }
    else {
      fprintf(FP_STDOUT, "\t step model: alpha = alpha0 + z*dalpha_dz "
	      "for x1 >= x1_cen, \n");
      fprintf(FP_STDOUT, "\t             alpha = alpha1 + z*dalpha1_dz "
	      "for x1 <  x1_cen. \n");
    }
    fflush(FP_STDOUT);
  }

  return ;

} // end prep_input_broken_alpha

void check_initval(int ipar, double valmin, double valmax, char *callFun) {

  // Created Aug 2026 by R.Kessler and TZ Tang
  // Utility to abort if user input param value is outside required range.

  // check init value only; param may be fixed (u=0) or floated (u=1)
  double initval     = INPUTS.parval[ipar] ;
  bool VALID_INITVAL = ( initval >= valmin &&  initval <= valmax) ;
  char fnam[200] = "check_initval" ;

  concat_callfun_plus_fnam(callFun, "check_initval", fnam); 
  // ----------- BEGIN ----------

  if ( !VALID_INITVAL ) {
    sprintf(c1err,"Invalid init-value for %s(ipar=%d) = %f", FITPARNAMES_DEFAULT[ipar], ipar, initval); 
    sprintf(c2err,"Require initval range: %f to %f ", valmin, valmax);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }

  return;

} // check_initval
 
// **********************************************
void  prep_input_varname_missing(void) {

  // Created May 8 2020
  // prep comma-sep list of varnames to allow missing in
  // one or more data files. Load INPUTS_VARNAME_MISSING struct.
  // Wildcards can also be used.
  // Example:
  //   append_varname_missing='PROB*,SNR*,FAKEID'
  //
  // will allow variables missing that contain PROB,
  // contain SNR, or have the exact variable FAKEID.
  //

  char *varname_missing = INPUTS.append_varname_missing ;
  char *varname_pIa     = INPUTS.varname_pIa ;
  char *ptrTmp ;
  int  MXVAR = MXVARNAME_MISSING ;
  int  MEMC  = 60*sizeof(char);
  int  ndef, i, LEN ; 
  bool wildcard;
  char fnam[] = "prep_input_varname_missing" ;

  // ----------- BEGIN ----------

  INPUTS_VARNAME_MISSING.ndef = 0 ;

  // if varname_pIa is specified, always add it to list
  if ( strlen(varname_pIa) > 0 ) {
    // xxx mark    sprintf(tmpName, "%s", varname_missing);
    if ( strlen(varname_missing) == 0 )  { 
      sprintf(varname_missing,"%s", varname_pIa); 
      return; 
    }
    else {
      // Apr 29 2026: use catVarList which swithes original order
      catVarList_with_comma(varname_missing,varname_pIa);
      // xxx mark sprintf(varname_missing,"%s,%s", varname_pIa, tmpName); 
    }
  }


  // - - - -   
  print_debug_malloc(+1,fnam);
  for(i=0; i < MXVAR; i++ ) 
    { INPUTS_VARNAME_MISSING.varname_list[i] = (char*)malloc(MEMC); }

  splitString(varname_missing, COMMA, fnam, MXVAR,         // inputs
	      &INPUTS_VARNAME_MISSING.ndef,             //output
	      INPUTS_VARNAME_MISSING.varname_list ) ;   //output

  ndef = INPUTS_VARNAME_MISSING.ndef ;
  if ( ndef == 0 ) { return; }

  for(i=0; i < ndef; i++ ) {
    ptrTmp = INPUTS_VARNAME_MISSING.varname_list[i];  LEN=strlen(ptrTmp);
    wildcard = false;
    if ( ptrTmp[LEN-1] == '*' ) { wildcard = true; ptrTmp[LEN-1] = 0; }
    INPUTS_VARNAME_MISSING.wildcard[i] = wildcard ;

    if ( !wildcard ) 
      { fprintf(FP_STDOUT,
	       "\t Append missing column with varname = '%s' \n", ptrTmp ); 
      }
    else
      { fprintf(FP_STDOUT,
		"\t Append missing column(s) with substring = '%s'\n",ptrTmp);
      }

  }

  return ;
} // end prep_input_varname_missing


// *******************************
void  printmsg_fitStart(FILE *fp) {

  char fnam[] = "printmsg_fitStart" ;

  if ( INPUTS.NSPLITRAN > MXSPLITRAN ) {
    sprintf(c1err,"NSPLITRAN = %d exceeds bound.", INPUTS.NSPLITRAN);
    sprintf(c2err,"Check MXSPLITRAN = %d", MXSPLITRAN);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }


  fprintf(fp,"\n %s\n\n", dotDashLine );

#ifdef USE_SUBPROCESS
  if ( SUBPROCESS.USE ) {
    fprintf(fp,"\t BEGIN FIT for SUBPROCESS ITER=%d\n", SUBPROCESS.ITER );
    fprintf(fp,"\n %s\n\n", dotDashLine );
    fflush(fp); return;
  }
#endif

  if ( INPUTS.NSPLITRAN == 1 ) {
    fprintf(fp,"\t BEGIN FIT \n" );
  }
  else {
    fprintf(fp,"\t BEGIN FIT with Random subset %d of %d\n",
	    NJOB_SPLITRAN, INPUTS.NSPLITRAN);
  }

  fprintf(fp,"\n %s\n\n", dotDashLine );
  fflush(fp);
  return;

} // end of printmsg_fitStart


// =================================================
void get_COVINT_model(int IDSAMPLE, double z, double (*COVINT)[NLCPAR] ) {

  // Created Jan 26 2018
  // Return intrinsic scatter matrix based on user model.
  //
  // If IDSAMPLE < 0 --> flag to set COV00 = sigMB**2 
  //
  // Oct 9 2018: 
  //  check USE_SIGINT_FIX option, and pass IDSAMPLE as input arg.


  int USE_SIGINT_FIX    = ( strlen(INPUTS.sigint_fix) > 0 );
  int l,m;
  double COVINT_PARAM  = FITINP.COVINT_PARAM_FIX; 
  double SQSIGINT ;

  // ----------- BEGIN -------------

  for(l=0; l < NLCPAR; l++ ) {
    for(m=0; m < NLCPAR; m++ ) {
      COVINT[l][m] = FITINP.ZPOLY_COVMAT[l][m] ;
    }
  }

  // add conventional sigma_int^2, which is varied
  // with each fit iteration.

  if ( IDSAMPLE < 0 ) {
    // just need something approximate for initialization
    SQSIGINT = INPUTS.sigmB * INPUTS.sigmB;
  }
  else if ( USE_SIGINT_FIX ) {
    // user input * iteratve scale to have chi2/dof=1
    SQSIGINT = SNDATA_INFO.sqsigint_fix[IDSAMPLE] * COVINT_PARAM ;
  }
  else {
    // iterative sigint to have chi2/dof=1
    SQSIGINT    = (COVINT_PARAM * COVINT_PARAM ) ;
  }

  COVINT[0][0] += SQSIGINT ;


  return ;

}  // end get_COVINT_model

// ==========================================
double hack_covint_scale(double z) {

  // Created Jan 2024
  // play with intrinsic cov scales.
  // This function is called only with debug_flag option ...
  // never use this for default analysis.
  //
  // Initial hack is based on fitting perfect LSST sim using G10 
  // intrinsic scatter model, and then using SALT2mu to fit for
  // sigint in redshift bins of 0.3 width. LCFIT uses SALT3 model,
  // which is why the covint scale decreases with redshift.
  
#define NZBIN_HACK_COVINT_SCALE 9
  double hack_z_list[NZBIN_HACK_COVINT_SCALE] = 
    { -0.15, 0.15, 0.45, 0.75, 0.95, 1.10, 1.25, 1.40, 2.00 };
  double hack_scale_list[NZBIN_HACK_COVINT_SCALE] = 
    { 1.000, 1.00, 0.98, 0.87, 0.84, 0.74, 0.49, 0.45, 0.30 } ;
  int OPT_INTERP = 1;

  double scale = 1.0 ;
  char fnam[] = "hack_covint_scale" ;

  // ---------- BEGIN ---------------

  scale = interp_1DFUN(OPT_INTERP, z, NZBIN_HACK_COVINT_SCALE,
		       hack_z_list, hack_scale_list, fnam);

  return scale;

} // end hack_covint_scale

// ******************************************
void recalc_dataCov(void) {

  // Jan 26 2018 - Major refactor 
  //
  // Called between fit iterations,
  // Recompute full data covariance matrix (covtot) for each
  // event.  Covfit (from SALT2 LC fit) is awlays the same, 
  // but covint changes in the recalc.
  //
  // SCALE_COVINT:
  // * For traditional sigma_int, sigma_int is varied while
  //   SCALE_COVINT is fixed at 1.0.
  // 
  // * For COVINT_BIASCOR approach, COVINT_BIASCOR depends
  //   slightly on alpha & beta, and SCALE_COVINT is varied 
  //   to get chi2/dof ~ 1.0.
  //
  // Jun 2 2019: make sure idsample >= 0 for argument to get_COVINT

  int  NSN_DATA, n, l, m, idsample, cutmask ;
  double z, covtot, covint, covfit, COVMAT_INT[3][3];
  double SCALE_COVINT ;

  int USE_IDEAL_COVINT  = ( INPUTS.opt_biasCor & MASK_BIASCOR_COVINT ) ;
  int USE_SIGINT_FIX    = ( strlen(INPUTS.sigint_fix) > 0 );
  double a   = FITRESULT.ALPHA ; // ??? replace
  double b   = FITRESULT.BETA ;
  double g   = 0.0 ; 
  char fnam[] = "recalc_dataCov"; (void)fnam;

  // ------------ BEGIN --------------

  if ( USE_IDEAL_COVINT == 0  && USE_SIGINT_FIX==0 ) { 
    SCALE_COVINT = 1.0;     // traditional sigma_int model
  }
  else {    
    // Covint from biasCor or from sigint_fix(IDAMPLE)
    SCALE_COVINT = FITINP.COVINT_PARAM_FIX; 
  }

  NSN_DATA = INFO_DATA.TABLEVAR.NSN_ALL ; 

  // - - - - - - - - - - 
  for (n=0; n< NSN_DATA; ++n)  {
    idsample = INFO_DATA.TABLEVAR.IDSAMPLE[n];
    cutmask  = INFO_DATA.TABLEVAR.CUTMASK[n];
    z        = INFO_DATA.TABLEVAR.zhd[n];

    if ( cutmask ) { continue ; }
    if ( idsample < 0 ) { idsample = 0; }  // Jun 2 2019

    // fetch COVINT depending on method
    if ( USE_IDEAL_COVINT ) {
      get_COVINT_biasCor(idsample, z, a,b,g,  COVMAT_INT); 
    }
    else {
      // traditional
      get_COVINT_model(idsample, z, COVMAT_INT); 
    }

    //Add intrinsic scatter to error matrix

    for (l=0; l<3; ++l) {
      for (m=0; m<3; ++m) {
	covfit = (double)INFO_DATA.TABLEVAR.covmat_fit[n][l][m];
	covint = COVMAT_INT[l][m] ;
	covtot = covfit + covint*SCALE_COVINT ;
	INFO_DATA.TABLEVAR.covmat_tot[n][l][m] = (float)covtot ;
      }
    }
    

  } // end of n-loop over data

  return ;

}  // end recalc_dataCov


// *******************************************************
double next_covFitPar(double redchi2, double parval_orig, double parval_step) {

  // Created Jan 26 2018
  // Returns next covFitPar; either sigmB or covScale.
  // Mar 25 2022: check user input INPUTS.dchi2red_dsigint

  double parval_next;
  double step, slope=0.0, numer=0.0, denom=0.0 ;
  double slope_user = INPUTS.dchi2red_dsigint;
  int NFIT_ITER = FITRESULT.NFIT_ITER ;
  char fnam[] = "next_covFitPar" ;

  // ------------- BEGIN ------------

  parval_next = parval_orig; // init

  FITRESULT.CHI2RED_LIST[NFIT_ITER] = redchi2 ;
  FITRESULT.SIGINT_LIST[NFIT_ITER]  = parval_orig ;

  if ( slope_user != 0.0  ) {
    parval_next = parval_orig - (redchi2-1.0)/slope_user ;
    slope = slope_user ;
  }
  else if ( NFIT_ITER == 0 ){
    // decide if sigint needs to be larger or smaller
    if (redchi2 > 1.0) 
      { step = +parval_step ; } 
    else 
      { step = -parval_step ; }
    // calculate new sigint
    parval_next = parval_orig + step;

  } 
  else { 
    numer = 
      FITRESULT.CHI2RED_LIST[NFIT_ITER] - 
      FITRESULT.CHI2RED_LIST[NFIT_ITER-1] ;
    denom = 
      FITRESULT.SIGINT_LIST[NFIT_ITER] - 
      FITRESULT.SIGINT_LIST[NFIT_ITER-1] ;
    slope = numer/denom ;
    parval_next = parval_orig - (redchi2-1.0)/slope ;
  }

  // - - - - - - - - - - - 
  if ( parval_next > 100. ) {
    print_preAbort_banner(fnam);
    if ( NFIT_ITER > 0 ) {
      printf("\t slope = %f/%f = %f \n", numer, denom, slope);
      printf("\t SIGINT_LIST[iter=%d,%d] = %f, %f \n",
	     NFIT_ITER, NFIT_ITER-1,
	     FITRESULT.SIGINT_LIST[NFIT_ITER],
	     FITRESULT.SIGINT_LIST[NFIT_ITER-1] );
      printf("\t CHI2RED_LIST[iter=%d,%d] = %f, %f \n",
	     NFIT_ITER, NFIT_ITER-1,
	     FITRESULT.CHI2RED_LIST[NFIT_ITER],
	     FITRESULT.CHI2RED_LIST[NFIT_ITER-1] );
    }
    char *PARNAME = FITRESULT.PARNAME[IPAR_COVINT_PARAM];
    sprintf(c1err,"Crazy parval_next(%s) = %f  at NFIT_ITER=%d",
	    PARNAME, parval_next, NFIT_ITER);
    sprintf(c2err,"redchi2=%.2f, parval[orig,step]=%.3f,%.3f ", 
	    redchi2, parval_orig, parval_step);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  FITINP.DCHI2RED_DSIGINT = slope ;
  return(parval_next);

} // end next_covFitPar



// ******************************************
void conflict_check() {

  // abort on conflict between incompatible inputs.

  int  NERR = 0, i ;
  char varName[10][2][20]; // [NERR][IVAR][varName]
  char fnam[] = "conflict_check" ;

  // ---------- BEGIN -----------

  if( INPUTS.cat_only ) { return; } // Mar 2024

  if ( INPUTS.zpolyflag == 1 && INPUTS.fitflag_sigmb > 0 ) {
    sprintf(varName[NERR][0], "zpolyflag");
    sprintf(varName[NERR][1], "fitflag_sigmb");
    NERR++ ;
  }

#ifdef USE_SUBPROCESS
  if (INPUTS.NSPLITRAN > 1 && SUBPROCESS.USE  ) {
    sprintf(varName[NERR][0], "NSPLITRAN");
    sprintf(varName[NERR][1], "SUBPROCESS");
    NERR++ ;
  }
#endif

  // Aug 2026: opt_chi2max adds a 2nd fit pass inside SALT2mu_DRIVER_EXEC,
  // which has not been worked out against the other driver-repeat paths.
  if ( INPUTS.opt_chi2max > 1 ) {
    bool BAD_SPLITRAN = ( INPUTS.NSPLITRAN > 1 );
    bool BAD_SUBPROC  = false ;
#ifdef USE_SUBPROCESS
    BAD_SUBPROC = SUBPROCESS.USE ;
#endif
    if ( BAD_SPLITRAN || BAD_SUBPROC ) {
      sprintf(c1err,"opt_chi2max=%d is not yet supported with %s",
	      INPUTS.opt_chi2max,
	      BAD_SPLITRAN ? "NSPLITRAN > 1" : "SUBPROCESS" );
      sprintf(c2err,"Remove opt_chi2max, or drop %s",
	      BAD_SPLITRAN ? "NSPLITRAN" : "SUBPROCESS" );
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
    }
  }


  if ( NERR > 0 ) {      
    print_preAbort_banner(fnam);
    for(i=0; i < NERR; i++ ) {
      printf("\t ERROR: conflict between inputs %s and %s\n", 
	     varName[i][0], varName[i][1] );
      fflush(stdout);
    }
    sprintf(c1err,"Found %d input conflicts (see above).", NERR );
    sprintf(c2err,"Check inputs.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  if ( !INPUTS.cat_only ) {
    double zmin = INPUTS.zmin;
    double zmax = INPUTS.zmax;
    bool   define_zbinuser  = strlen(INPUTS.zbinuser) > 0 ;
    bool   define_zminzmax  = ( zmin > 0.0 && zmax < 9.0 );
    if ( !define_zminzmax && !define_zbinuser ) {
      sprintf(c1err,"Input file must specify zmin and zmax,");
      sprintf(c2err,"or specify zbinuser.");
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }
  }

  return ;
} // end conflict_check


// ******************************************
void outFile_driver(void) {

  // Created Nov 30 2017
  // [move code out of main]
  // May 29 2019: call SPLITRAN_write_fitpar_legacy
  // Jun 24 2020: remove SPLIT[nnn] from NSPLITRAN file names.
  // Dec 04 2020: check option to write_M0_csv().

  char *prefix   = INPUTS.PREFIX ;

  char tmpFile[MXPATHLEN];
  char tmpFile1[MXPATHLEN], tmpFile2[MXPATHLEN], tmpFile3[MXPATHLEN];
  char tmpFile4[MXPATHLEN];
  char fnam[] = "outFile_driver" ;  (void)fnam;

  // --------------- BEGIN -------------

#ifdef USE_SUBPROCESS
  if ( SUBPROCESS.USE ) {
    SUBPROCESS_OUT_LOAD();
    SUBPROCESS_OUT_WRITE();

    if ( INPUTS.write_yaml ) {
      sprintf(tmpFile,"%s.YAML", prefix );
      write_yaml_info(tmpFile);
    }

    int OPTMASK   = SUBPROCESS.INPUT_OPTMASK ;
    bool WRFITRES = ( (OPTMASK & SUBPROCESS_OPTMASK_WRFITRES) > 0 );
    bool WRM0DIF  = ( (OPTMASK & SUBPROCESS_OPTMASK_WRM0DIF) > 0 );
    if ( WRFITRES ) {
      sprintf(tmpFile,"%s.FITRES", prefix );
      if ( INFO_DATA.IFORMAT == IFORMAT_NPZ ) { strcat(tmpFile,".NPZ"); }  // Nov 2026
      write_fitres_driver(tmpFile);  // write result for each SN
    }
    if ( WRM0DIF ) {
      sprintf(tmpFile,"%s.M0DIF", prefix );
      write_M0_fitres(tmpFile);  // write result for each SN 
    }

    return ;
  }
#endif
 

  if ( strlen(prefix) > 0 && !IGNOREFILE(prefix)  ) {

    sprintf(tmpFile1,"%s.FITRES", prefix ); 
    if ( INFO_DATA.IFORMAT == IFORMAT_NPZ ) { strcat(tmpFile1,".NPZ"); }
    sprintf(tmpFile2,"%s.M0DIF",  prefix ); 
    sprintf(tmpFile3,"%s.COV",    prefix );     // Dec 2 2020
    sprintf(tmpFile4,"%s.CHI2GRID", prefix );   // May 27 2024
    
    prep_blindVal_strings();
    write_fitres_driver(tmpFile1);  // write result for each SN
    write_M0_fitres(tmpFile2);      // write M0 vs. redshift
    write_M0_cov(tmpFile3);         // write cov_stat matrix for CosmoMC
    write_chi2grid(tmpFile4);
    
    if ( INPUTS.write_yaml ) {
      sprintf(tmpFile,"%s.YAML", prefix );
      write_yaml_info(tmpFile);
    }
    if ( INPUTS.write_csv ) {
      sprintf(tmpFile,"%s.CSV", prefix );
      write_M0_csv(tmpFile);
    }

  } 
  else {  
    fprintf(FP_STDOUT, "\n PREFIX not specified --> no fitres output.\n");
    fflush(FP_STDOUT);
  }

  return ;

} // end outFile_driver

// ******************************************
void write_version_info(FILE *fp) {

  int ev;
  int lenkey = strlen(KEYNAME_VERSION_PHOTOMETRY);
  char KEY_TMP[120], KEY_NOCOLON[100];
  char fnam[] = "write_version_info" ; (void)fnam;

  // ----------- BEGIN --------------

  sprintf(KEY_NOCOLON, "%s", KEYNAME_VERSION_PHOTOMETRY);
  KEY_NOCOLON[lenkey-1] = 0 ;  // remove colon

  for(ev=1; ev < MXEVENT_TYPE; ev++ ) {
    if ( USE_EVENT_TYPE[ev] ) {
      sprintf(KEY_TMP, "%s(%s):", KEY_NOCOLON, STRING_EVENT_TYPE[ev]);
      fprintf(fp,"# %-28.28s  %s \n", 
	      KEY_TMP, VERSION_PHOTOMETRY_EVENT_TYPE[ev]);
    }
  }

  fprintf(fp,"# ISDATA_REAL:   %d \n", ISDATA_REAL);
  fprintf(fp,"# SNANA_VERSION: %s \n", SNANA_VERSION_CURRENT);
  fprintf(fp,"# PROGRAM:       %s \n", BBC_CODE);
  fprintf(fp,"# BBC_VERSION:   %d \n", BBC_VERSION);
  fprintf(fp,"\n");
  fflush(fp);

} // end write_version_info

// ******************************************
void write_yaml_info(char *fileName) {

  // Aug 12, 2020
  // Write summary info to YAML file; to be used by batch-sumit script.
  // Write value and error for every entry; if no error, write error=0.
  // 
  // Jun 7 2021: write subprocess iteration
  // Sep 18 2021: write stats_bySAMPLE
  // Oct 06 2021: write ISDATA_REAL
  // Sep 21 2022: write NWARN_CRAZYERR
  // Aug 22 2023: replace -12.12s format with -20s to avoid truncation from long varnames
  // Jul 24 2024: write CONTAM_TRUE for sim data
  // Dec 01 2024: fix CONTAM_[DATA,TRUE] to exclude spec-Ia from denominator
  // Feb 06 2025: write BAD_OUTPUT flag if NWARN_CRAZYERR > 0
  // May 02 2025: write NREJECT_[CUTWIN,BIASCOR]_BY_SAMPLE
  // Jun 05 2026: write FITRESULT.CHI2RED_IA

  int  NDATA_REJECT_BIASCOR = NSTORE_CUTBIT[EVENT_TYPE_DATA][CUTBIT_BIASCOR] ;
  int  NDATA_PASS  = *NPASS_CUTMASK_POINTER[EVENT_TYPE_DATA]; 
  int  NERR        = NWARN_CRAZYERR[NCALL_SALT2mu_DRIVER_EXEC] ;

  double t_cpu = (t_end_fit-t_start)/60.0 ;

  FILE *fp;
  int  NSN_PASS, NSN_PASS_LIST[10], NDATA_REJECT_CUTWIN=0,  evtype, idsample ;
  char KEY[60], ctmp[100], *str ;
  char fnam[] = "write_yaml_info" ;

  // -------------- BEGIN ----------------

  print_banner(fnam);

  fp = fopen(fileName,"wt");
  check_file_pointer(fp, fileName, "wt", fnam);


  for(evtype=1; evtype < MXEVENT_TYPE; evtype++ ) {
    if ( USE_EVENT_TYPE[evtype] )
      { NSN_PASS  =  *NPASS_CUTMASK_POINTER[evtype]; }  // pass cuts
    else
      { NSN_PASS = 0 ; }
    str       =   STRING_EVENT_TYPE[evtype] ;
    NSN_PASS_LIST[evtype] = NSN_PASS; // used below for 'ALL' bySAMPLE
    sprintf(KEY,"NEVT_%s:", str);
    fprintf(fp,"%-22.22s %d \n", KEY, NSN_PASS );
  }


  for(idsample=0; idsample < NSAMPLE_BIASCOR; idsample++ ) 
    { NDATA_REJECT_CUTWIN += NREJECT_CUTWIN_BYSAMPLE[EVENT_TYPE_DATA][idsample] ; } // May 2025

  sprintf(KEY,"NEVT_REJECT_CUTWIN:");
  fprintf(fp,"%-22.22s %d\n", KEY, NDATA_REJECT_CUTWIN );

  sprintf(KEY,"NEVT_REJECT_BIASCOR:");
  fprintf(fp,"%-22.22s %d\n", KEY, NDATA_REJECT_BIASCOR );

  sprintf(KEY,"%s:", YAMLKEY_ABORT_IF_ZERO);
  fprintf(fp,"%-22.22s %d\n", KEY, NDATA_PASS );

  sprintf(KEY,"NWARN_CRAZYERR:");
  fprintf(fp,"%-22.22s %d\n", KEY, NERR);

  sprintf(KEY,"NFIT_EXEC:");
  fprintf(fp,"%-22.22s %d\n", KEY, NCALL_SALT2mu_DRIVER_EXEC );

  // Aug 2026: provenance, written only when the chi2max re-score actually ran
  if ( DID_CHI2MAX_RESCORE ) {
    sprintf(KEY,"OPT_CHI2MAX:");
    fprintf(fp,"%-22.22s %d\n", KEY, INPUTS.opt_chi2max );
    sprintf(KEY,"NREJ_CHI2MAX_PASS1:");
    fprintf(fp,"%-22.22s %d\n", KEY, NREJ_CHI2MAX_PASS1 );
    sprintf(KEY,"NREJ_CHI2MAX_PASS2:");
    fprintf(fp,"%-22.22s %d\n", KEY, NREJ_CHI2MAX_PASS2 );

    // opt_chi2max=3 only: the membership iteration's trajectory
    if ( INPUTS.opt_chi2max >= 3 ) {
      int k;
      sprintf(KEY,"NITER_RESCORE:");
      fprintf(fp,"%-22.22s %d\n", KEY, NITER_CHI2MAX_RESCORE );
      sprintf(KEY,"NREJ_CHI2MAX_ITER:");
      fprintf(fp,"%-22.22s [", KEY );
      for(k=1; k <= NITER_CHI2MAX_RESCORE; k++ ) {
	fprintf(fp,"%d%s", NREJ_CHI2MAX_ITER[k],
		(k < NITER_CHI2MAX_RESCORE) ? ", " : "" );
      }
      fprintf(fp,"]\n");
      sprintf(KEY,"RESCORE_CONVERGED:");
      fprintf(fp,"%-22.22s %d\n", KEY, CONVERGED_CHI2MAX_RESCORE ? 1 : 0 );
      sprintf(KEY,"RESCORE_TWOCYCLE:");
      fprintf(fp,"%-22.22s %d\n", KEY, TWOCYCLE_CHI2MAX_RESCORE ? 1 : 0 );
    }
  }

  sprintf(KEY,"CPU_MINUTES:");
  fprintf(fp,"%-22.22s %.2f\n", KEY, t_cpu);

  sprintf(KEY,"ISDATA_REAL:");
  fprintf(fp,"%-22.22s %d\n", KEY, ISDATA_REAL );

  // alpha0-alpha1 covariance (Aug 2026 TZ Tang); RHO=-9 -> not computed
  if ( INPUTS.USE_ALPHA1 && FITRESULT.RHO_ALPHA0_ALPHA1 > -8.0 ) {
    sprintf(KEY,"COV_alpha0_alpha1:");
    fprintf(fp,"%-22.22s %.6e\n", KEY, FITRESULT.COV_ALPHA0_ALPHA1 );
    sprintf(KEY,"RHO_alpha0_alpha1:");
    fprintf(fp,"%-22.22s %.4f\n", KEY, FITRESULT.RHO_ALPHA0_ALPHA1 );
  }

  // - - - - - - - -
  // write NEVT_[WHAT]_bySAMPLE (e.g., LOWZ, SDSS, PS1, DES)
  if ( NSAMPLE_BIASCOR > 0 ) {
    fprintf(fp,"\n") ;  

    char STR_SAMPLE_LIST[400], STR_NEVT_LIST[MXEVENT_TYPE][100];
    char STR_IDSAMPLE_LIST[200];

    STR_SAMPLE_LIST[0] = STR_IDSAMPLE_LIST[0] = 0;

    for(evtype=1; evtype < MXEVENT_TYPE; evtype++ )
      { STR_NEVT_LIST[evtype][0] = 0 ; }

    // idsample = -1 is for 'ALL'
    for(idsample=-1; idsample < NSAMPLE_BIASCOR; idsample++ ) {

      if ( idsample < 0 ) 
	{ sprintf(ctmp,"ALL"); }
      else
	{ sprintf(ctmp," %s", SAMPLE_BIASCOR[idsample].NAME); }
      catVarList_with_comma(STR_SAMPLE_LIST, ctmp);

      sprintf(ctmp," %d", idsample); 
      catVarList_with_comma(STR_IDSAMPLE_LIST, ctmp);  // May 2025


      for(evtype=1; evtype < MXEVENT_TYPE; evtype++ ) {
	if(idsample < 0 ) { 
	  NSN_PASS = NSN_PASS_LIST[evtype]; // ALL samples combined
	} 
	else { 
	  NSN_PASS = NPASS_CUTMASK_BYSAMPLE[evtype][idsample] ; 
	}
	sprintf(ctmp," %d", NSN_PASS);
	catVarList_with_comma(STR_NEVT_LIST[evtype], ctmp);	
      }      
    }


    sprintf(KEY,"SAMPLE_LIST:");
    fprintf(fp,"%-25.25s %s\n", KEY, STR_SAMPLE_LIST);

    sprintf(KEY,"IDSAMPLE_LIST:");
    fprintf(fp,"%-25.25s %s\n", KEY, STR_IDSAMPLE_LIST);

    for(evtype=1; evtype < MXEVENT_TYPE; evtype++ ) {
      str       =   STRING_EVENT_TYPE[evtype] ;
      sprintf(KEY,"NEVT_%s_bySAMPLE:", str);
      write_yaml_line_by_idsample(fp, KEY, NPASS_CUTMASK_BYSAMPLE[evtype]);
    }

    fprintf(fp, "\n");

    sprintf(KEY,"NREJECT_CUTWIN_bySAMPLE:");
    write_yaml_line_by_idsample(fp, KEY, NREJECT_CUTWIN_BYSAMPLE[EVENT_TYPE_DATA] );

    sprintf(KEY,"NREJECT_BIASCOR_bySAMPLE:");
    write_yaml_line_by_idsample(fp, KEY, NREJECT_BIASCOR_BYSAMPLE);

  } // end NSAMPLE_BIASCOR>0

  
  
  if ( SUBPROCESS.ITER >= 0 ) {
    sprintf(KEY,"SUBPROCESS_ITERATION:");
    fprintf(fp,"%-22.22s %d\n", KEY, SUBPROCESS.ITER);
  }

  fprintf(fp,"\n") ;

  fprintf(fp,"BBCFIT_RESULTS:\n") ;

  int SIG_NSNFIT = (int)(sqrt(FITRESULT.NSNFIT)+0.5);
  fprintf(fp,"  - NSNFIT:            %5d     %d\n",   
	  FITRESULT.NSNFIT, SIG_NSNFIT ) ;

  fprintf(fp,"  - SIGINT:            %.5f    0\n", 
	  FITINP.COVINT_PARAM_FIX ) ;

  fprintf(fp,"  - CHI2RED_IA:        %.3f    0\n",   // added Jun 5 2026
	  FITRESULT.CHI2RED_IA);

  //fprintf(fp,"\n") ;
  
  bool ISFLOAT, ISM0;
  int n;   double VAL,ERR;  char tmpName[40];
  for ( n=0; n < FITINP.NFITPAR_ALL ; n++ ) {

    ISFLOAT = FITINP.ISFLOAT[n] ;
    ISM0    = n >= MXCOSPAR ; // it's z-binned M0
    if ( !ISFLOAT ) { continue ; }
    if ( ISM0     ) { continue ; }

    VAL = FITRESULT.PARVAL[NJOB_SPLITRAN][n] ;
    ERR = FITRESULT.PARERR[NJOB_SPLITRAN][n] ;
    sprintf(tmpName, "%s", FITRESULT.PARNAME[n]);
    trim_blank_spaces(tmpName);       strcat(tmpName,":") ;
    
    fprintf(fp,"  - %-20s  %.5f  %.5f \n", tmpName, VAL, ERR ) ;
    fflush(fp);
  }


  double XNIa, XNCC, XNSPECIa, XNTOT ;
  if ( INFO_CCPRIOR.USE ) {
    char comment[] = "photo-classified subset" ;
    XNCC     = FITRESULT.NSNFIT_CC;
    XNIa     = FITRESULT.NSNFIT_IA ;
    XNSPECIa = FITRESULT.NSNSPEC_IA ; // Dec 1 2024
    XNTOT    = (XNIa-XNSPECIa) + XNCC ;
    VAL  = XNCC / XNTOT;
    ERR  = 0.0 ;
    fprintf(fp,"  - %-20s  %.5f  %.5f   # %s \n",
	    "CONTAM_DATA:", VAL, ERR, comment ) ;

    // write true contam for sim even though it's not a fit result
    if ( INFO_DATA.TABLEVAR.IS_SIM ) {
      XNCC     = (double)INFO_DATA.TABLEVAR.NCONTAM_PASSCUTS ;
      XNSPECIa = (double)INFO_DATA.TABLEVAR.NSN_SPECIA ;
      XNTOT    = (double)INFO_DATA.TABLEVAR.NSN_PASSCUTS - XNSPECIa ;
      VAL =  XNCC / XNTOT  ;
      ERR =  sqrt(XNCC)/ XNTOT ;

      //      printf("\n xxx %s: XNCC=%.0f  XNSPECIa=%.0f  NXTOT=%.0f \n", 
      //     fnam,  XNCC, XNSPECIa, XNTOT);      fflush(stdout);

      fprintf(fp,"  - %-20s  %.5f  %.5f    # %s (sim data only) \n",
	      "CONTAM_TRUE:", VAL, ERR, comment ) ;
    }
  } 

  fclose(fp);

  return;

} // end write_yaml_info

void write_yaml_line_by_idsample(FILE *fp, char *KEY, int *NEVT_BY_SAMPLE) {
  
  // write one line to fp of the form
  // KEY  N_ALL N_SAMPLE[0], N_SAMPLE[1], N_SAMPLE[2] ...

  int N, N_ALL = 0 ;
  int idsample ;
  char STR_NEVT_LIST[200], ctmp[40] ;

  for (idsample=0; idsample < NSAMPLE_BIASCOR; idsample++ ) 
    {  N_ALL += NEVT_BY_SAMPLE[idsample] ;  }

  sprintf(STR_NEVT_LIST, "%d", N_ALL);

  for (idsample=0; idsample < NSAMPLE_BIASCOR; idsample++ ) {
    N = NEVT_BY_SAMPLE[idsample] ;
    sprintf(ctmp," %d", N);
    catVarList_with_comma(STR_NEVT_LIST, ctmp);	
  }

  fprintf(fp, "%-25.25s  %s\n", KEY, STR_NEVT_LIST );
  fflush(fp);

  return ;

} // end write_yaml_line_by_idsample

// ******************************************
void  write_M0_fitres(char *fileName) {

  // write M0 vs. z to fitres-formatted file.
  //
  //  VARNAME:  ROW  z  M0 M0err
  //
  // Jun 21 2017: 
  //  + NVAR->6 (not 4) to fix aweful bug
  // Jun 26 2017:
  //  + use get_M0_data() to get zM0 values.
  //
  // Jun 27 2017: REFACTOR z bins
  // Mar 26 2018: write MUREF column (NVAR->8)
  //
  // Oct 13 2019: check bad bins to write MUDIFERR_ZERO[EMPTY]
  // Dec 02 2020: write redshift with %.5f instad of %.4f
  // Apr 22 2022: write %.5f format for distances/error instead of %.4f
  //               (for high-precision consistency tests)
  //
  // Nov 9 2022: rename z -> zHD, zMIN[MAX] -> zHDMIN[MAX], 

  int iz, irow, NFIT ;
  double z, zMIN, zMAX, VAL, ERR, dl, MUREF;
  char *tmpName, strval_OL[80], strval_w0[80];
  FILE *fp;
  char fnam[] = "write_M0_fitres" ;

  // ---------- BEGIN -----------

  if ( INPUTS.cutmask_write == -9 ) { return ; } // July 2016

  if ( INPUTS.cutwin_only ) { return; }

  calc_zM0_data(); // fill FITRESULT.zM0[iz]

  fp = fopen(fileName,"wt");
  check_file_pointer(fp, fileName, "wt", fnam);

  fprintf(FP_STDOUT, "\n Write MUDIF vs. redshift to %s\n" , fileName); 

  // - - - - 
  write_version_info(fp);

  fprintf(fp,"# Reference cosmology params for MUDIF: \n");

  if ( (INPUTS.blindFlag & BLINDMASK_FIXPAR)>0 ) {
    sprintf(strval_OL, "%s", INPUTS.blindString[IPAR_OL] );
    sprintf(strval_w0, "%s", INPUTS.blindString[IPAR_w0] );
  }
  else {
    sprintf(strval_OL, "%.3f", FITRESULT.PARVAL[NJOB_SPLITRAN][IPAR_OL]) ;
    sprintf(strval_w0, "%.3f", FITRESULT.PARVAL[NJOB_SPLITRAN][IPAR_w0]) ;
  }


  tmpName = FITRESULT.PARNAME[IPAR_OL];
  fprintf(fp,"#   REF %10s:  %s \n", tmpName, strval_OL );

  tmpName = FITRESULT.PARNAME[IPAR_w0];
  fprintf(fp,"#   REF %10s:  %s \n", tmpName, strval_w0 );

  tmpName = FITRESULT.PARNAME[IPAR_ALPHA0];
  fprintf(fp,"#   FIT %10s:  %.4f +- %0.4f \n", tmpName,
	  FITRESULT.PARVAL[NJOB_SPLITRAN][IPAR_ALPHA0],
	  FITRESULT.PARERR[NJOB_SPLITRAN][IPAR_ALPHA0]  );

  tmpName = FITRESULT.PARNAME[IPAR_BETA0];
  fprintf(fp,"#   FIT %10s:  %.4f +- %0.4f \n", tmpName,
	  FITRESULT.PARVAL[NJOB_SPLITRAN][IPAR_BETA0],
	  FITRESULT.PARERR[NJOB_SPLITRAN][IPAR_BETA0]  );

  fprintf(fp,"# \n");
  fflush(fp);

  // write blindFlag info (Mar 1 2017)
  if ( INPUTS.blindFlag > 0 && ISDATA_REAL ) 
    { write_blindFlag_message(fp); }

  write_NWARN(fp,0);
  write_MUERR_INCLUDE(fp);

  fprintf(fp,"# For cosmology fit: zHD, MU=MUREF+MUDIF, MUERR=MUDIFERR\n\n");
  
  fprintf(fp,"VARNAMES: ROW  zHDMIN zHDMAX   zHD        "
	  "MUDIF  MUDIFERR   MUREF  NFIT \n");

  irow = 0 ;

  for(iz=0; iz < INPUTS.nzbin; iz++ ) {

    irow++ ;    

    if ( INPUTS.opt_biasCor > 0 ) { 
      z     = FITRESULT.zM0[iz]; 
      MUREF = FITRESULT.MUREF_M0[iz]; 
    }  
    else {
      z = INPUTS.BININFO_z.avg[iz] ;
      dl    = cosmodl_forFit(z, z, INPUTS.COSPAR) ; // must use zhel->zhd approx for binned z
      MUREF = 5.0*log10(dl) + 25.0 ;
    }

    zMIN   = INPUTS.BININFO_z.lo[iz] ;
    zMAX   = INPUTS.BININFO_z.hi[iz] ;

    VAL   = FITRESULT.M0DIF[iz];
    ERR   = FITRESULT.M0ERR[iz];	

    NFIT = FITINP.NEVT_zFIT[iz] ;

    fprintf(fp, "ROW:     "
	    "%2d  %7.5f %7.5f %7.5f  "
	    "%9.5f %9.5f  %.5f %4d\n",
	    irow, zMIN, zMAX, z, 
	    VAL, ERR, MUREF, NFIT );
    fflush(fp);
  }

  fclose(fp);

  return ;

} // end write_M0_fitres


// ******************************************
void  write_M0_csv(char *fileName) {

  // Created Dec 4 2020
  // write M0 vs. z to csv file ; formatted for input to CosmoMC
  //
  // Dec 1 2023 comment: 
  //   this routine should be obsolete since we use cosmoSIS and wfit,
  //   and no longer use CosmoMC.
  //             

  int iz ;
  double z, M0DIF, M0ERR, dl, MUREF, MU, MUERR, zerr=0.0 ;
  FILE *fp ;
  char NAME[40];
  char fnam[] = "write_M0_fitres" ;

  // ---------- BEGIN -----------

  if ( INPUTS.cutmask_write == -9 ) { return ; } // July 2016

  fp = fopen(fileName,"wt");
  check_file_pointer(fp, fileName, "wt", fnam);


  fprintf(FP_STDOUT, "\n Write input HD for CosmoMC to %s\n" , fileName); 

  // - - - - 
  // write_version_info(fp);

  
  fprintf(fp,"# name   zcmb zhel zerr   mu muerr \n");

  for(iz=0; iz < INPUTS.nzbin; iz++ ) {

    sprintf(NAME,"BIN%2.2d", iz);

    z   = INPUTS.BININFO_z.avg[iz] ;
    if ( INPUTS.opt_biasCor > 0 ) { z = FITRESULT.zM0[iz]; }

    M0DIF   = FITRESULT.M0DIF[iz];
    M0ERR   = FITRESULT.M0ERR[iz];
    dl    = cosmodl_forFit(z, z, INPUTS.COSPAR) ; // must use zhel->zhd approx for binned z
    MUREF = 5.0*log10(dl) + 25.0 ;
    
    MU    = MUREF + M0DIF;
    MUERR = M0ERR ;

    fprintf(fp, "%s   %.5f %.5f %.1f   %.4f %.4f \n",
	    NAME, z, z, zerr, MU, MUERR);
    fflush(fp);
  }

  fclose(fp);

  return ;

} // end write_M0_csv


// ******************************************
void write_M0_cov(char *fileName) {

  // Created Dec 2, 2020
  // write M0 cov_stat (Nz x Nz) from fit to text file.
  // Write format for CosmoMC to read:
  //

  int NFITPAR_ALL =  FITINP.NFITPAR_ALL ;
  int iz0, iz1, ipar0, ipar1, iMN0, iMN1 ;
  double COV ;
  FILE *fp;
  char fnam[] = "write_M0_cov" ;

  // ---------- BEGIN -----------

  if ( INPUTS.cutmask_write == -9 ) { return ; } 
  if ( INPUTS.cutwin_only )         { return; }

  fp = fopen(fileName,"wt");
  check_file_pointer(fp, fileName, "wt", fnam);


  fprintf(FP_STDOUT, "\n Write COV_stat matrix to %s\n" , fileName); 

  // - - - - 
  //  write_version_info(fp);

  fprintf(fp,"%d\n", INPUTS.nzbin );

  for ( ipar0=MXCOSPAR ; ipar0 < NFITPAR_ALL ; ipar0++ ) {

    iz0  = INPUTS.izpar[ipar0] ; 
    if ( iz0 >= INPUTS.nzbin ) { continue; }

    fprintf(fp, "# ---------- begin row %d ------------ \n", iz0 );
    for ( ipar1=MXCOSPAR ; ipar1 < NFITPAR_ALL ; ipar1++ ) {

      iz1  = INPUTS.izpar[ipar1] ; 
      if ( iz1 >= INPUTS.nzbin ) { continue; }

      iMN0 = FITINP.IPARMAPINV_MN[ipar0];
      iMN1 = FITINP.IPARMAPINV_MN[ipar1];
      if ( iMN0 >=0 && iMN1 >= 0 ) 
	{ COV = FITRESULT.COVMAT[iMN0][iMN1]; }
      else  { 
	COV = 0.0 ;
	if ( ipar0==ipar1 ) { COV = 1.0E5 ; } // huge for diagonal
      }

      fprintf(fp, "%le\n", COV);      
    } // end ipar1
    fflush(fp);
  }  // end ipar0


  fclose(fp);

  return ;

} // end write_M0_cov


// ================================================
void write_chi2grid(char *chi2grid_file) {

  // Created May 27 2024
  // Write 1D chi2 map for alpha, beta, gamma, etc ...
  // For diagnostic to study crazy errors.

  FILE *fp;
  double a_save, b_save;
  double a, b, a_bin, b_bin;
  double a_range[2] = { 0.10, 0.20 } ;
  double b_range[2] = { 2.00, 4.00 } ;
  
  int    nbin = INPUTS.write_chi2grid ;
  int    npar = FITINP.NFITPAR_ALL ;
  
  double xval[100], grad[100], chi2_a, chi2_b;
  int    i, ipar, iflag=3, rownum=0 ;
  void  *not_used = xval;  // set not_used to anything to avoid -Wall warnings
  char fnam[] = "write_chi2grid";   (void)fnam;

  // ------------- BEGIN --------------


  //  abin *= 10.0; bbin *=10.0 ; nbin /= 10; // xxx temp REMOVE
  
  if ( nbin <= 0 ) { return; }

  a_bin = (a_range[1] - a_range[0]) / (double)nbin ;
  b_bin = (b_range[1] - b_range[0]) / (double)nbin ;
    
  fprintf(FP_STDOUT, "\n Write %d chi2 grid values to %s\n" , nbin, chi2grid_file); 
  fflush(FP_STDOUT);
  
  fp = fopen(chi2grid_file,"wt");
  check_file_pointer(fp, chi2grid_file, "wt", fnam);

  fprintf(fp,"VARNAMES:  ROW  alpha  beta chi2_alpha chi2_beta \n");

  for ( ipar=0; ipar < npar ; ipar++ ) {
    xval[ipar] = FITRESULT.PARVAL[NJOB_SPLITRAN][ipar] ;
    grad[ipar] = 0.0 ;

    if ( FITINP.ISFLOAT[ipar] ) 
      { printf("\t xval[%2d] = %f \n", ipar, xval[ipar] ); }
  }
  fflush(FP_STDOUT);
  
  a_save = xval[IPAR_ALPHA0];
  b_save = xval[IPAR_BETA0];

  // - - - - - - - -
  for(i=0; i < nbin; i++ ) {
    rownum++ ;
    a = a_range[0] + a_bin * (double)i;
    b = b_range[0] + b_bin * (double)i;
    
    xval[IPAR_ALPHA0] = a;
    xval[IPAR_BETA0]  = b_save;    
    fcn(&npar, grad, &chi2_a, xval, &iflag, not_used);

    xval[IPAR_ALPHA0] = a_save;
    xval[IPAR_BETA0]  = b;
    fcn(&npar, grad, &chi2_b, xval, &iflag, not_used);

    fprintf(fp,"ROW: %5d  %.4f %.4f   %.6le  %.6le \n",
	    rownum, a, b, chi2_a, chi2_b ); fflush(fp);
  }
  
  fclose(fp);
  
  return;
  
} // end write_chi2grid

// ******************************************
void write_fitres_driver(char* fileName) {

  // Write output table with original columns from the input data table(s)
  // plus SALT2mu/BBC columns. Output format (TEXT or NPZ) is the same 
  // as the input data-table format (INFO_DATA.IFORMAT).
  //
  // History:
  // Mar 01 2018: add M0 to output
  // Jun 10 2019: call printCOVINT 
  // Jan 09 2019: fix to loop over each datafile instead of only the first.
  // May 09 2020: 
  //   + refactor to write columns defined in OUTPUT_VARNAMES struct.
  //   + call define_varnames_append()
  //   + check cat_only option that skips fit and just catenates
  //
  // Nov 26 2026: refactor to use the SNTABLE_APPENDCOL tools in sntools_table,
  //   which append entire columns to the input table(s), and work for both
  //   TEXT and NPZ formats.
  //   + cat_only option is still done here, row by row, for TEXT format only
  //     (see write_fitres_cat).
  //   + header comments are limited to the version info;
  //     see write_fitres_appendcol.

  char fnam[] = "write_fitres_driver" ; (void)fnam;

  bool LEGACY = ( INPUTS.debug_flag == -1127 );
  // ------------------ BEGIN ----------------

  // set SNMAG0 needed to convert mu for output.
  if ( INPUTS.uave)
    { FITRESULT.SNMAG0 = FITRESULT.AVEMAG0; }
  else 
    { FITRESULT.SNMAG0 = M0_DEFAULT; }

#ifdef USE_LEGACY_WRITE_FITRES
  if ( LEGACY ) { write_fitres_driver_legacy(fileName); return;  }
#endif


  if ( INPUTS.cat_only )  { write_fitres_cat(fileName); }
  else                    { write_fitres_appendcol(fileName); }

  
  return ;

} // end of write_fitres_driver




// ******************************************
void write_fitres_cat(char *fileName) {

  // Catenate input data tables (cat_only option).
  // Rows are not stored in memory, so the SNTABLE_APPENDCOL tools
  // cannot be used. Works for TEXT-format tables only.
  //
  // Nov 26 2026: moved from write_fitres_driver.

  int   IWD_KEY  = 0;
  int   IWD_CCID = 1;
  FILE  *fout, *finp;
  int   ivar, NWR, NLINE, GZIPFLAG, nfile, ifile, MSKOPT_PARSE_WORDS, indx;
  bool  VALID_ROWKEY, IS_RECYCLE ;
  char  line[MXCHAR_LINE], *ptrFile, *ptrName ;
  char  KEY[MXCHAR_VARNAME] ;
  char  fnam[] = "write_fitres_cat" ;

  // ------------------ BEGIN ----------------

  if ( INFO_DATA.IFORMAT == IFORMAT_NPZ ) {
    sprintf(c1err,"cat_only option is not implemented for NPZ tables");
    sprintf(c2err,"Use TEXT-format input tables for cat_only.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  define_varnames_append();  // sets NVAR_APPEND=0 for cat_only

  fprintf(FP_STDOUT, "\n Open output file with  cutmask_write=%d : \n", 
	  INPUTS.cutmask_write );
  fprintf(FP_STDOUT, "\t %s \n", fileName );  
  fflush(FP_STDOUT);

  fout = fopen(fileName,"wt");
  if (!fout ) {
    sprintf(c1err,"Could not open catfile_out='%.*s'", 
	    MXCHAR_MSGERR-20, INPUTS.cat_file_out);
    sprintf(c2err,"Check cat_file_out key." );
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  write_cat_info(fout); // write cat info to output file header

  if ( INPUTS.cutmask_write != -9 ) { 
    fprintf(fout,"VARNAMES: ");
    IS_RECYCLE = false;
    for ( ivar=0; ivar < OUTPUT_VARNAMES.NVAR_TOT; ivar++ ) {
      ptrName = OUTPUT_VARNAMES.LIST[ivar];
      if ( IS_APPEND_VARNAME(ptrName) ) { IS_RECYCLE = true; }
      if ( !IS_RECYCLE ) { fprintf(fout,"%s ", ptrName ); }
    }
    fprintf(fout, "\n\n");
  }

  // ignore comma in case sntable_cat.py utility is used for HOSTLIB
  // that can have commas in the NBR_LIST column.
  MSKOPT_PARSE_WORDS = 
    MSKOPT_PARSE_WORDS_STRING + MSKOPT_PARSE_WORDS_IGNORECOMMA ;

  indx = NWR  = NLINE = 0;
  nfile = INPUTS.nfile_data;
  for(ifile=0; ifile < nfile; ifile++ ) {

    ptrFile = INPUTS.dataFile[ifile];
    finp  = open_TEXTgz(ptrFile, "rt", 0, &GZIPFLAG, fnam); 

    while ( fgets (line, MXCHAR_LINE, finp) !=NULL  ) {

      if ( line[0] == ' '    ) { continue ; }
      if ( strlen(line) < 3  ) { continue ; }
      if ( commentchar(line) ) { continue ; }

      store_PARSE_WORDS(MSKOPT_PARSE_WORDS,line, fnam);

      // skip if first wd of line is not a valid row key
      get_PARSE_WORD(0, IWD_KEY, KEY, fnam);
      VALID_ROWKEY = 
	( strcmp(KEY,"SN:" )    == 0 ) ||
	( strcmp(KEY,"ROW:")    == 0 ) ||
	( strcmp(KEY,"GAL:")    == 0 ) ;
      if ( !VALID_ROWKEY ) { continue ; }

      // check prescale
      NLINE++ ;
      if ( NLINE % INPUTS.cat_prescale != 0 ) { continue ; }

      NWR += write_fitres_line(indx,ifile, KEY,line,fout);
    }  // end reading line with fgets

    fclose(finp);   
  } // end ifile

  fclose(fout);

  fprintf(FP_STDOUT, " Wrote %d events to cat table.\n", NWR); 
  fflush(FP_STDOUT);

  (void)IWD_CCID;
  return ;

} // end of write_fitres_cat

// ******************************************
void write_header_appendcol(void) {

  // Nov 26 2026
  // Pass version info to header dictionary of output table.
  // Same information as write_version_info, but for SNTABLE_APPENDCOL tools.
  // These are the only header items written to the output FITRES table.

  int  ev;
  char KEY[100], VAL[100];
  char fnam[] = "write_header_appendcol" ; (void)fnam;

  // ----------- BEGIN --------------

  for(ev=1; ev < MXEVENT_TYPE; ev++ ) {
    if ( USE_EVENT_TYPE[ev] ) {
      sprintf(KEY, "%s(%s)", "VERSION_PHOTOMETRY", STRING_EVENT_TYPE[ev]);
      SNTABLE_APPENDCOL_HEADER(KEY, VERSION_PHOTOMETRY_EVENT_TYPE[ev]);
    }
  }

  sprintf(VAL, "%d", ISDATA_REAL);
  SNTABLE_APPENDCOL_HEADER("ISDATA_REAL",   VAL);

  SNTABLE_APPENDCOL_HEADER("SNANA_VERSION", SNANA_VERSION_CURRENT);

  SNTABLE_APPENDCOL_HEADER("PROGRAM",       BBC_CODE);

  sprintf(VAL, "%d", BBC_VERSION);
  SNTABLE_APPENDCOL_HEADER("BBC_VERSION",   VAL);

  write_header_appendcol_cutwin();

  write_header_appendcol_bcor_loss();

  write_header_appendcol_notes();

  write_header_appendcol_fitpar();

  return;
} // end write_header_appendcol



void write_header_appendcol_cutwin(void) {

  char KEY[100], VAL[100];
  int NCUTWIN = INPUTS.SELECT_CUTWIN.NVAR ;
  char fnam[] = "write_header_appendcol_cutwin" ; (void)fnam;
 
  // ---------- BEGIN ------------

  if ( NCUTWIN > 0 ) {
    SNTABLE_APPENDCOL_HEADER("SECTION_CUTWIN", ""); // start nested dictionary
    int icut;   char *NAME ;     double *RANGE;
    for ( icut=0; icut < NCUTWIN; icut++ ) {
      NAME  = INPUTS.SELECT_CUTWIN.NAME_LIST[icut];
      RANGE = INPUTS.SELECT_CUTWIN.RANGE_LIST[icut];     
      sprintf(KEY, "CUTWIN(%s)", NAME );
      sprintf(VAL, "%10.4f  %10.4f", RANGE[0], RANGE[1] );
      SNTABLE_APPENDCOL_HEADER(KEY, VAL);
    }
    SNTABLE_APPENDCOL_HEADER("END_SECTION_CUTWIN", "");  // end nested dictionary
  }

  return;
} // end write_header_appendcol_cutwin



void write_header_appendcol_bcor_loss(void) {

  // ---- BCOR loss by sample ----  

  int idsample, NREJ, NTOT, NPASS; 
  double frac, frac_warn = INPUTS.frac_warn_nobiasCor;
  char *NAME, str_warn[40], KEY[100], VAL[100];
  char fnam[] = "write_header_appendcol_bcor_loss" ; (void)fnam;
 
  // ---------- BEGIN ------------

  if ( NSAMPLE_BIASCOR > 0 ) 
    { SNTABLE_APPENDCOL_HEADER("SECTION_BCOR_LOSS", ""); }  // start nested dictionary

  for(idsample=0; idsample < NSAMPLE_BIASCOR; idsample++ ) {
    NAME  = SAMPLE_BIASCOR[idsample].NAME ;       
    NPASS = NPASS_CUTMASK_BYSAMPLE[EVENT_TYPE_DATA][idsample];
    NREJ  = NREJECT_BIASCOR_BYSAMPLE[idsample];
    NTOT  = NPASS + NREJ;

    if ( NTOT > 0 ) { frac = (double)NREJ / (double)NTOT; }  else { frac = 0.0 ; }
    if ( frac > frac_warn ) { sprintf(str_warn,"***** WARNING *****"); } else { str_warn[0]=0; }

    sprintf(KEY, "BCOR_LOSS(%s)", NAME);
    sprintf(VAL, "%d/%d = %.3f     %s",  NREJ, NTOT, frac, str_warn ); 
    SNTABLE_APPENDCOL_HEADER(KEY, VAL);
  }

  if ( NSAMPLE_BIASCOR > 0 ) 
    { SNTABLE_APPENDCOL_HEADER("END_SECTION_BCOR_LOSS", ""); }  // end nested dictionary

  return;
} // end write_header_appendcol_bcor_loss


void  write_header_appendcol_notes(void) {

  // misc notes

  int inote = 0;
  char KEY[100], VAL[130];
  char fnam[] = "write_header_appendcol_notes" ; (void)fnam;

  // ------------- BEGIN ----------

  SNTABLE_APPENDCOL_HEADER("SECTION_NOTES", "");

  inote++ ;   sprintf(KEY, "NOTE_%02d", inote);
  sprintf(VAL,"Hubble diagram is zHD, MU, MUERR_RENORM(Eq 10 of arXiv:2306.05819) ");
  SNTABLE_APPENDCOL_HEADER(KEY,VAL);

  inote++ ;   sprintf(KEY, "NOTE_%02d", inote);
  sprintf(VAL,"MURES = MU-MUMODEL" );
  SNTABLE_APPENDCOL_HEADER(KEY,VAL);

  // - - - - - -
  double tmpErr; 
  tmpErr = INPUTS.zpecerr ;
  if ( tmpErr > 0.0 ) {
    inote++ ;   sprintf(KEY, "NOTE_%02d", inote);
    sprintf(VAL, "MUERR includes zPECERR=%.5f", tmpErr );
    SNTABLE_APPENDCOL_HEADER(KEY, VAL);
  }
  
  tmpErr = INPUTS.lensing_zpar;
  if ( tmpErr > 0.0 ) {
    inote++ ;   sprintf(KEY, "NOTE_%02d", inote);
    sprintf(VAL, "MUERR includes SIGMA_LENS=%4f*z", tmpErr );
    SNTABLE_APPENDCOL_HEADER(KEY, VAL);
  }


  // - - - - -
  inote++ ;   sprintf(KEY, "NOTE_%02d", inote);
  sprintf(VAL,"See z-binned MUDIF in %s.M0DIF", INPUTS.PREFIX );
  SNTABLE_APPENDCOL_HEADER(KEY,VAL);


  SNTABLE_APPENDCOL_HEADER("END_SECTION_NOTES", "");
  return ;
} // end write_header_appendcol_notes

// ===============================================
void write_header_appendcol_fitpar(void) {

  // write fit pars to header.
  
  char   KEY[40], VAL[100];
  bool   IS_SIM = INFO_DATA.TABLEVAR.IS_SIM ;
  double chi2min, chi2red, SIGINT_AVG ;
  int    NDOF, NSNFIT, USE_CCPRIOR, NSN_BIASCOR ;
  BININFO_DEF  *BININFO_SIM_ALPHA, *BININFO_SIM_BETA ;

  char fnam[] = "write_header_appendcol_fitpar" ; (void)fnam;
  // ------------- BEGIN -----------

  NSN_BIASCOR = INFO_BIASCOR.TABLEVAR.NSN_PASSCUTS ;
  USE_CCPRIOR = INFO_CCPRIOR.USE ; 
  SIGINT_AVG  = INFO_BIASCOR.SIGINT_AVG;
  BININFO_SIM_ALPHA = &INFO_BIASCOR.BININFO_SIM_ALPHA ;
  BININFO_SIM_BETA  = &INFO_BIASCOR.BININFO_SIM_BETA ;
  

  if ( !USE_CCPRIOR  ) {
    chi2min = FITRESULT.CHI2SUM_IA; 
    chi2red = FITRESULT.CHI2RED_IA; 
    NDOF    = FITRESULT.NDOF;
    NSNFIT  = FITRESULT.NSNFIT ;
  }
  else {
    chi2min = FITRESULT.CHI2SUM_IA ;
    chi2red = FITRESULT.CHI2RED_IA ; 
    NDOF    = (int)FITRESULT.NSNFIT_IA - FITINP.NFITPAR_FLOAT ;
    NSNFIT  = FITRESULT.NSNFIT ;
  }

  int NDIM =  INFO_BIASCOR.NDIM ;    // default number of biasCor dimensions
  char comment[80];

  SNTABLE_APPENDCOL_HEADER("SECTION_FITPAR", ""); // start nested dictionary

  sprintf(KEY,"NSNFIT");   sprintf(VAL,"%d", NSNFIT);
  SNTABLE_APPENDCOL_HEADER(KEY, VAL);

  if ( INPUTS.opt_biasCor > 0 ) {

    comment[0] = 0;
    if ( INPUTS.ISMODEL_LCFIT_SALT2 ) 
      { sprintf(comment, "(N_alpha x N_beta = %d x %d)", (*BININFO_SIM_ALPHA).nbin,(*BININFO_SIM_BETA).nbin ); }
    else if ( INPUTS.ISMODEL_LCFIT_BAYESN ) 
      { comment[0] = 0; }

    sprintf(KEY,"NSN_BIASCOR");    sprintf(VAL,"%d", NSN_BIASCOR);
    SNTABLE_APPENDCOL_HEADER(KEY, VAL);

    sprintf(KEY,"NDIM_BIASCOR");    sprintf(VAL,"%d   %s", NDIM, comment);
    SNTABLE_APPENDCOL_HEADER(KEY, VAL);

    sprintf(KEY,"SIGINT_BIASCOR");   sprintf(VAL,"%.3f", SIGINT_AVG);
    SNTABLE_APPENDCOL_HEADER(KEY, VAL);
  
  }



  // xxxx  .xyz


  if ( USE_CCPRIOR ) { // write out contamination info
    double xn1a      = FITRESULT.NSNFIT_IA - FITRESULT.NSNSPEC_IA;
    double xncc      = FITRESULT.NSNFIT_CC;
    double xncc_true = (double)FITRESULT.NSNFIT_TRUECC ;
    double xnsn      = (double)FITRESULT.NSNFIT - (double)FITRESULT.NSNSPEC_IA ;
    double contam = xncc/(xn1a+xncc);
    double contam_true = xncc_true/xnsn;
    char comment[] = "photo-classified subset";

    sprintf(KEY,"SUM_PROBIa"); sprintf(VAL,"%.2f   %s", xn1a, comment);
    SNTABLE_APPENDCOL_HEADER(KEY, VAL);

    sprintf(KEY,"SUM_PROBCC"); sprintf(VAL,"%.2f ", xncc);
    SNTABLE_APPENDCOL_HEADER(KEY, VAL);

    sprintf(KEY,"CONTAM_DATA"); sprintf(VAL,"%.4f", contam);
    SNTABLE_APPENDCOL_HEADER(KEY, VAL);

    if ( IS_SIM ) {
      sprintf(KEY,"CONTAM_TRUE"); sprintf(VAL,"%.4f ", contam_true);
      SNTABLE_APPENDCOL_HEADER(KEY, VAL);
    }
  }


  // - - - -
  sprintf(KEY,"CHI2MIN"); sprintf(VAL,"%.2f ", FITRESULT.CHI2SUM_MIN);
  SNTABLE_APPENDCOL_HEADER(KEY, VAL);

  sprintf(KEY,"dCHI2RED_dSIGINT"); sprintf(VAL,"%.2f ", FITINP.DCHI2RED_DSIGINT);
  SNTABLE_APPENDCOL_HEADER(KEY, VAL);

  sprintf(KEY,"CHI2RED_Ia"); sprintf(VAL,"%.2f/%i = %.3f ", chi2min, NDOF, chi2red );
  SNTABLE_APPENDCOL_HEADER(KEY, VAL);


  // - - - - - - sigint - - - - -
  if ( strlen(INPUTS.sigint_fix) == 0 ) {
    // nominal fitted sigint

    sprintf(KEY,"%s", FITRESULT.PARNAME[IPAR_COVINT_PARAM]); 
    sprintf(VAL,"%.3f", FITINP.COVINT_PARAM_FIX);
    SNTABLE_APPENDCOL_HEADER(KEY, VAL);

    sprintf(KEY, "NFIT_ITERATION");    sprintf(VAL,"%d", FITRESULT.NFIT_ITER);
    SNTABLE_APPENDCOL_HEADER(KEY, VAL);
  
  }
  else {
    // print user specified sigint for each IDSAMPLE
    char *NAME;     double sigint;  int idsample;
    for(idsample=0; idsample < NSAMPLE_BIASCOR; idsample++ ) {
      NAME   = SAMPLE_BIASCOR[idsample].NAME ;
      sigint = SNDATA_INFO.sigint_fix[idsample]* FITINP.COVINT_PARAM_FIX; 

      sprintf(KEY,"sigint(%s)", NAME);  sprintf(VAL,"%6.4f", sigint);
      SNTABLE_APPENDCOL_HEADER(KEY, VAL);  // this one is not yet tested (Nov 27 2026)

      // xxx mark fprintf(fout,"#  sigint(%s) = %6.4f   [sigint(user) * %.3f]\n",
      // xxx mark     NAME, sigint, FITINP.COVINT_PARAM_FIX );
    }

  }

  // - - - - -
  // store fitted params that are NOT M0DIFF(z)
  int    n, ISFLOAT, ISM0;
  double PARVAL, PARERR ;
  for ( n=0; n < FITINP.NFITPAR_ALL ; n++ ) {
    
    ISFLOAT = FITINP.ISFLOAT[n] ;
    ISM0    = (n >= MXCOSPAR) ; // it's z-binned M0
    if ( !ISFLOAT || ISM0 ) { continue ; }

    PARVAL = FITRESULT.PARVAL[NJOB_SPLITRAN][n] + BLIND_OFFSET(n);
    PARERR = FITRESULT.PARERR[NJOB_SPLITRAN][n] ;
    
    sprintf(KEY, "%s", FITRESULT.PARNAME[n] );   trim_blank_spaces(KEY);
    sprintf(VAL,"%8.5f +_ %8.5f", PARVAL, PARERR);
    SNTABLE_APPENDCOL_HEADER(KEY, VAL);    
    
  } // end loop over fit params

  // - - - - 
  SNTABLE_APPENDCOL_HEADER("END_SECTION_FITPAR", "");  // end nested dictionary

  return ;

} // end write_header_appendcol_fitpar


// ******************************************
void write_fitres_appendcol(char *fileName) {

  // Created Nov 26 2026
  // Write FITRES table using SNTABLE_APPENDCOL tools:
  //   + columns of input data table(s) [OUTPUT_VARNAMES], with original
  //       TEXT words preserved (no change from numerical round-off)
  //   + columns replaced by data override or parshift
  //   + SALT2mu/BBC columns [VARNAMES_APPEND], appended at the end
  // Only events passing cutmask_write are written.
  // Format of output table is same as for input table (TEXT or NPZ);
  // see SNTABLE_APPENDCOL_INIT.
  //
  // For cutwin_only option, append only IDSAMPLE.
  //

  bool  cutwin_only = INPUTS.cutwin_only ;
  bool  DO_BIASCOR_MU = (INPUTS.opt_biasCor & MASK_BIASCOR_MU );
  bool  DO_COVADD     = (INPUTS.opt_biasCor & MASK_BIASCOR_MUCOVADD) > 0;
  TABLEVAR_DEF *TABLEVAR = &INFO_DATA.TABLEVAR ;
  int   NSN_DATA  = TABLEVAR->NSN_ALL;
  int   NSN_BIASCOR = INFO_BIASCOR.TABLEVAR.NSN_ALL;
  int   NFILE     = INPUTS.nfile_data ;
  int   NVAR_TOT  = OUTPUT_VARNAMES.NVAR_TOT ;
  int   NVAR_OVERRIDE = INFO_DATA.NVAR_OVERRIDE ;
  int   NPARSHIFT     = INPUTS.SELECT_PARSHIFT.NVAR ;

  int   isn, i, n, ifile, ivar, NKEEP, NSELECT, NWR, ivar_over, ivar_parshift ;
  int   LEN_INPFILE=0 ;
  char  *INPFILE, *ptrName, **VARNAME_SELECT ;
  char  *CID_LIST ;
  int   *ISN_LIST ;
  char  tmpName[MXCHAR_VARNAME], fmt[40];

  // pointers for appended columns
  void *PTR_FREE[200] ;  int NFREE = 0 ;
  int    *cutmask_l, *nevt_l, *idsample_l, *izbin_l ;
  double *mu_l, *mumodel_l, *muerr_l, *muerr_renorm_l, *muerr_raw_l, *muerr_vpec_l ;
  double *mures_l, *pull_l, *m0dif_l, *m0err_l, *chi2_l, *probcc_l ;
  double *mubias_l, *mubiaserr_l, *covscale_l, *covadd_l, *bias_d_l, *bias_s_l, *bias_c_l ;
  char  fnam[] = "write_fitres_appendcol" ;

  // ---------------- BEGIN -----------------

  // check option to NOT write each SN to have smaller file
  if ( INPUTS.cutmask_write == -9 ) { 
    fprintf(FP_STDOUT, " Nothing written out  (%d/%d used in fit) \n", 
	    FITRESULT.NSNFIT , NSN_DATA );  fflush(FP_STDOUT);    
    return ;
  }

  // define SALT2mu variables to append: sets NVAR_APPEND and VARNAMES_APPEND
  define_varnames_append();  

  fprintf(FP_STDOUT, "\n Open output file with  cutmask_write=%d : \n", 
	  INPUTS.cutmask_write );
  fprintf(FP_STDOUT, "\t %s \n", fileName );  
  fflush(FP_STDOUT);

  // - - - - - - - - - - - - - - - - - - - - - - - -
  // select events to write: list of data indices (ISN_LIST), and file index 

  NKEEP = 0;
  ISN_LIST   = (int*) malloc( (NSN_DATA+1) * sizeof(int) ); 
  for(isn=0; isn < NSN_DATA; isn++ ) {
    if ( keep_cutmask(TABLEVAR->CUTMASK[isn]) ) { ISN_LIST[NKEEP] = isn; NKEEP++; }
  }

  CID_LIST   = (char*) calloc( (size_t)(NKEEP+1)*MXCHAR_CCID, sizeof(char) );
  for(n=0; n < NKEEP; n++ ) {
    isn = ISN_LIST[n];
    snprintf(CID_LIST + (size_t)n*MXCHAR_CCID, MXCHAR_CCID, "%s", TABLEVAR->name[isn]);
  }

  // - - - - - - - - - - - - - - - - - - - - - - - -
  // comma-separated list of input files
  for(ifile=0; ifile < NFILE; ifile++ ) { LEN_INPFILE += strlen(INPUTS.dataFile[ifile]) + 2 ; }
  INPFILE = (char*) malloc( (LEN_INPFILE+2) * sizeof(char) );
  INPFILE[0] = 0 ;
  for(ifile=0; ifile < NFILE; ifile++ ) {
    if ( ifile > 0 ) { strcat(INPFILE,","); }
    strcat(INPFILE, INPUTS.dataFile[ifile]);
  }

  // input columns to carry over to output table; drop SALT2mu variables
  // if input is a recycled SALT2mu output.
  VARNAME_SELECT = (char**) malloc( (NVAR_TOT+1) * sizeof(char*) );
  NSELECT = 0 ;
  for ( ivar=0; ivar < NVAR_TOT; ivar++ ) {
    ptrName = OUTPUT_VARNAMES.LIST[ivar];
    if ( IS_APPEND_VARNAME(ptrName) ) { break ; }
    VARNAME_SELECT[NSELECT] = ptrName ;  NSELECT++ ;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - -
  // init, select, header, ID, and absolute row index. Rows are matched with the
  // absolute index isn (ISN_LIST) and not with CID, since the same CID can be used by
  // different surveys/files (a true duplicate is SNID+SURVEY+FIELD).
  SNTABLE_APPENDCOL_INIT(OPTMASK_APPENDCOL_SUBSET, VARNAME_SELECT[0], INPFILE, fileName);
  SNTABLE_APPENDCOL_SELECT(NSELECT, VARNAME_SELECT);
  write_header_appendcol();

  sprintf(tmpName, "%s:C*%d", VARNAME_SELECT[0], MXCHAR_CCID);
  SNTABLE_APPENDCOL_STORE_IROW(NKEEP, ISN_LIST);  // ISN_LIST = absolute row index in data table(s)
  SNTABLE_APPENDCOL_STORE(tmpName, NKEEP, CID_LIST);

  // - - - - - - - - - - - - - - - - - - - - - - - -
  // columns that replace values in input table (data override or parshift)
  if ( NVAR_OVERRIDE > 0 || NPARSHIFT > 0 ) {
    for ( ivar=0; ivar < NVAR_TOT; ivar++ ) {
      if ( ivar >= NSELECT ) { break; }
      ptrName   = OUTPUT_VARNAMES.LIST[ivar];
      float *PTRVAL = NULL ;

      ivar_over     = ( NVAR_OVERRIDE > 0 ) ? INFO_DATA.IVAR_OVERRIDE_OUTPUT_INVMAP[ivar] : -9 ;
      ivar_parshift = ( NPARSHIFT     > 0 ) ? INFO_DATA.IVAR_PARSHIFT_OUTPUT_INVMAP[ivar] : -9 ;

      // parshift takes precedence over override
      if      ( ivar_parshift >= 0 ) { PTRVAL = INFO_DATA.PTRVAL_PARSHIFT[ivar_parshift]; }
      else if ( ivar_over     >= 0 ) { PTRVAL = INFO_DATA.PTRVAL_OVERRIDE[ivar_over]; }
      if ( PTRVAL == NULL ) { continue; }

      float *fval = (float*) malloc( (NKEEP+1) * sizeof(float) );
      PTR_FREE[NFREE++] = fval ;
      for(n=0; n < NKEEP; n++ ) { fval[n] = PTRVAL[ISN_LIST[n]]; }

      sprintf(tmpName, "%s:F", ptrName);
      if ( ptrName[0] == 'z' )  { sprintf(fmt,"%%.5f"); }  // formatting for zHD, etc.
      else                      { sprintf(fmt,"%%.3f"); }
      SNTABLE_APPENDCOL_STORE_FMT(tmpName, fmt, NKEEP, fval);
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - -
  // SALT2mu variables to append. Order must match define_varnames_append().

  NWR = 0 ;

  // local macros: allocate array, store column, check name against VARNAMES_APPEND.
#define APPENDCOL_ALLOC(PTR,TYPE) { PTR = (TYPE*) malloc((NKEEP+1)*sizeof(TYPE)); PTR_FREE[NFREE++] = PTR; }
#define APPENDCOL_STORE(NAME,CAST,FMT,PTR) \
  { if ( strcmp(NAME,VARNAMES_APPEND[NWR]) != 0 ) { \
      snprintf(c1err,sizeof(c1err),"Appended column %d is '%.60s' but expected '%.60s'", NWR, NAME, VARNAMES_APPEND[NWR]); \
      sprintf(c2err,"Check define_varnames_append and write_fitres_appendcol"); \
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); } \
    sprintf(tmpName,"%s:%s",NAME,CAST);  \
    SNTABLE_APPENDCOL_STORE_FMT(tmpName, FMT, NKEEP, PTR);  NWR++ ; }

  if ( cutwin_only ) {
    // append only IDSAMPLE 
    APPENDCOL_ALLOC(idsample_l, int);
    for(n=0; n < NKEEP; n++ ) { idsample_l[n] = TABLEVAR->IDSAMPLE[ISN_LIST[n]]; }
    SNTABLE_APPENDCOL_STORE_FMT("IDSAMPLE:I", "%d", NKEEP, idsample_l);
    NWR = 0 ;   // NVAR_APPEND=0 for cutwin_only (see define_varnames_append)
  }
  else {

    APPENDCOL_ALLOC(cutmask_l, int);
    APPENDCOL_ALLOC(mu_l,      double);      APPENDCOL_ALLOC(mumodel_l,double);  
    APPENDCOL_ALLOC(muerr_l,   double);      APPENDCOL_ALLOC(muerr_raw_l,double);  
    APPENDCOL_ALLOC(muerr_vpec_l,double);    APPENDCOL_ALLOC(mures_l,double);  
    APPENDCOL_ALLOC(pull_l,    double);      APPENDCOL_ALLOC(m0dif_l,double);  
    APPENDCOL_ALLOC(m0err_l,   double);      APPENDCOL_ALLOC(chi2_l,double);

    bool DO_RENORM = ( INFO_CCPRIOR.USE && !SUBPROCESS.USE );
    muerr_renorm_l = NULL ;   probcc_l = NULL ;
    if ( DO_RENORM )         { APPENDCOL_ALLOC(muerr_renorm_l, double); } 
    if ( INFO_CCPRIOR.USE )  { APPENDCOL_ALLOC(probcc_l, double);  }

    nevt_l = idsample_l = izbin_l = NULL ;
    mubias_l = mubiaserr_l = covscale_l = covadd_l = bias_d_l = bias_s_l = bias_c_l = NULL ;
    APPENDCOL_ALLOC(idsample_l, int);   APPENDCOL_ALLOC(izbin_l, int);  
    if ( NSN_BIASCOR > 0 ) {
      APPENDCOL_ALLOC(nevt_l, int);
      APPENDCOL_ALLOC(mubias_l,double);   APPENDCOL_ALLOC(mubiaserr_l,double);  
      APPENDCOL_ALLOC(covscale_l,double);
      if ( !DO_BIASCOR_MU ) 
	{ APPENDCOL_ALLOC(bias_d_l,double);  APPENDCOL_ALLOC(bias_s_l,double);  APPENDCOL_ALLOC(bias_c_l,double); }
      if ( DO_COVADD ) { APPENDCOL_ALLOC(covadd_l, double); }
    }


    // fill column arrays (same values as legacy write_fitres_line_append)
    for(n=0; n < NKEEP; n++ ) {
      i = ISN_LIST[n] ;
      int izbin     = TABLEVAR->IZBIN[i] ;
      double pull   = INFO_DATA.mupull[i] ;
      if ( pull > 99.999 ) { pull = 99.999; }

      cutmask_l[n]   = TABLEVAR->CUTMASK[i] ;
      mu_l[n]        = INFO_DATA.mu[i] - FITRESULT.SNMAG0 ;
      mumodel_l[n]   = INFO_DATA.mumodel[i] ;
      muerr_l[n]     = INFO_DATA.muerr[i] ;
      muerr_raw_l[n] = INFO_DATA.muerr_raw[i] ;  // from LC fit only
      muerr_vpec_l[n]= INFO_DATA.muerr_vpec[i] ;
      mures_l[n]     = INFO_DATA.mures[i] ;
      pull_l[n]      = pull ;
      m0dif_l[n]     = INFO_DATA.M0[i] - FITRESULT.AVEMAG0 ;
      m0err_l[n]     = FITRESULT.M0ERR[izbin] ;
      chi2_l[n]      = INFO_DATA.chi2[i] ;
      idsample_l[n]  = TABLEVAR->IDSAMPLE[i] ;
      izbin_l[n]     = izbin ;

      // muerr_renorm is not malloced or filled for SUBPROCESS
      if ( DO_RENORM )  { muerr_renorm_l[n] = INFO_DATA.muerr_renorm[i]; }
      if ( INFO_CCPRIOR.USE ) { probcc_l[n] = INFO_DATA.probcc_beams[i]; }

      if ( NSN_BIASCOR > 0 ) {
	nevt_l[n]      = INFO_DATA.nevt_biascor[i] ;
	mubias_l[n]    = INFO_DATA.muBias[i] ;
	mubiaserr_l[n] = INFO_DATA.muBiasErr[i] ;
	covscale_l[n]  = INFO_DATA.muCOVscale[i] ;   // applied value
	if ( !DO_BIASCOR_MU ) {
	  bias_d_l[n] = INFO_DATA.fitParBias[i][INDEX_d] ;
	  bias_s_l[n] = INFO_DATA.fitParBias[i][INDEX_s] ;
	  bias_c_l[n] = INFO_DATA.fitParBias[i][INDEX_c] ;
	}
	if ( DO_COVADD ) { covadd_l[n] = INFO_DATA.muCOVadd[i]; }
      }
    }

    // store in same order as VARNAMES_APPEND
    APPENDCOL_STORE("CUTMASK",     "I", "%d",    cutmask_l);
    APPENDCOL_STORE("MU",          "D", "%8.5f", mu_l);
    APPENDCOL_STORE("MUMODEL",     "D", "%8.5f", mumodel_l);
    APPENDCOL_STORE("MUERR",       "D", "%8.5f", muerr_l);
    if ( DO_RENORM ) { APPENDCOL_STORE("MUERR_RENORM", "D", "%7.4f", muerr_renorm_l); }
    APPENDCOL_STORE("MUERR_RAW",   "D", "%7.4f", muerr_raw_l);
    APPENDCOL_STORE("MUERR_VPEC",  "D", "%7.4f", muerr_vpec_l);
    APPENDCOL_STORE("MURES",       "D", "%7.4f", mures_l);
    APPENDCOL_STORE("MUPULL",      "D", "%6.3f", pull_l);
    APPENDCOL_STORE("M0DIF",       "D", "%7.4f", m0dif_l);
    APPENDCOL_STORE("M0DIFERR",    "D", "%7.4f", m0err_l);
    if ( INFO_CCPRIOR.USE ) {
      APPENDCOL_STORE("CHI2_BEAMS",   "D", "%.2f", chi2_l);
      APPENDCOL_STORE("PROBCC_BEAMS", "D", "%.3e", probcc_l);
    }
    else
      { APPENDCOL_STORE("CHI2", "D", "%.2f", chi2_l); }

    if ( NSN_BIASCOR > 0 ) {
      APPENDCOL_STORE("biasCor_nevt",   "I", "%4d",   nevt_l);
      APPENDCOL_STORE("biasCor_mu",     "D", "%6.4f", mubias_l);
      APPENDCOL_STORE("biasCorErr_mu",  "D", "%6.3f", mubiaserr_l);
      if ( !DO_BIASCOR_MU ) {
	APPENDCOL_STORE("biasCor_mB", "D", "%6.4f", bias_d_l);
	APPENDCOL_STORE("biasCor_x1", "D", "%6.3f", bias_s_l);
	APPENDCOL_STORE("biasCor_c",  "D", "%6.4f", bias_c_l);
      }
      APPENDCOL_STORE("biasCor_muCOVSCALE", "D", "%6.3f", covscale_l);
      if ( DO_COVADD ) 
	{ APPENDCOL_STORE("biasCor_muCOVADD", "D", "%6.4f", covadd_l); }
      APPENDCOL_STORE("IDSAMPLE",     "I", "%d",  idsample_l);
      APPENDCOL_STORE(VARNAME_IZBIN,  "I", "%2d", izbin_l);
    }
  }

  if ( NWR != NVAR_APPEND ) {
    sprintf(c1err,"Expected to store NVAR_APPEND=%d SALT2mu variables", NVAR_APPEND);
    sprintf(c2err,"but stored only %d variables.", NWR);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  // - - - - - - - - - - - - - - - - - - - - - - - -
  // create output table
  SNTABLE_APPENDCOL_EXEC();

  // free memory
  for(i=0; i < NFREE; i++ ) { free(PTR_FREE[i]); }
  free(ISN_LIST);  free(CID_LIST);  free(INPFILE);  free(VARNAME_SELECT);

  if ( cutwin_only ) {
    double fcut = 100.*(double)NKEEP / (double)NSN_DATA ;
    fprintf(FP_STDOUT, " Wrote %d events passing cutwin_only (%.1f%% of %d input events). \n",
	    NKEEP, fcut, NSN_DATA );
  }
  else {
    fprintf(FP_STDOUT, " Wrote %d SN  (%d/%d used in fit) \n", 
	    NKEEP, FITRESULT.NSNFIT , NSN_DATA );
  }
  fflush(FP_STDOUT);

  return ;

} // end of write_fitres_appendcol


// =============================================
bool IS_APPEND_VARNAME(char *varName) {
  // Created Jun 26 2024
  // return true if inpu *varName is a SALT2mu-appended variable.
  // Beware that this function does not check every appended var ...
  // it checks the first few.

  bool IS_APPEND = false;

  if ( strcmp(varName,"CUTMASK") == 0 ) { IS_APPEND = true; }
  if ( strcmp(varName,"MU")      == 0 ) { IS_APPEND = true; }
  if ( strcmp(varName,"MUMODEL") == 0 ) { IS_APPEND = true; }

  return IS_APPEND;
  
} // end IS_APPEND_VARNAME

// ===============================================
int write_fitres_line(int indx, int ifile, char *rowkey, 
		      char *line, FILE *fout) {

  // for input 'ifile' and 'line', write to fout.
  // Note that store_PARSE_WORDS has already been called,
  // so here use get_PARSE_WORDS to retrieve.
  //
  // Each *line is split into words in case different files have
  // different columns.
  //  
  // Nov 14 2020: check for datafile_overrides.
  // Dec 28 2021: pass rowkey to allow for prescaling HOSTLIB
  //
  // Oct 02 2026: increase word size from MXCHAR_VARNAME to 2*MXCHAR_VARNAME
  //              to protect against long NBR_LIST strings
  //
  // Nov 26 2026: now used only for cat_only option (see write_fitres_cat);
  //              other output is done with SNTABLE_APPENDCOL tools.

  int NVAR_TOT = OUTPUT_VARNAMES.NVAR_TOT ;  
  int ISTAT = 0 ;
  int  ivar_tot, ivar_file, ivar_word ;
  bool IS_RECYCLED = false; 
  char word[2*MXCHAR_VARNAME], line_out[MXCHAR_LINE] ;  
  char blank[] = " ";
  char fnam[] = "write_fitres_line" ;
  int  LDMP = 0 ; // (strstr(line,"3200020316") != NULL ) || (GLOBAL_DEBUG_FLAG > 0);
  // ----------- BEGIN -----------

  if ( LDMP ) {
    GLOBAL_DEBUG_FLAG = 1;
    printf(" xxx %s DUMP ---------------------------------------- \n", fnam);
    printf(" xxx %s: line = '%s' \n", fnam, line);
    fflush(stdout);
  }

  sprintf(line_out,"%s ", rowkey);

  for(ivar_tot=0; ivar_tot < NVAR_TOT; ivar_tot++ ) {
    ivar_file = OUTPUT_VARNAMES.IVARMAP[ifile][ivar_tot];
    ivar_word = ivar_file + 1; // add 1 to skip SN: key
    if ( ivar_word >=0 ) 
      { get_PARSE_WORD(0, ivar_word, word, fnam ); }
    else 
      { sprintf(word,"-9.0"); }

    // Jun 26 2024: check if input file is recycled SALT2mu output
    //  Earlier SALT2mu output started with MU ... then CUTMASK was added ...
    //  so check both.
    if ( IS_APPEND_VARNAME(word) ) { IS_RECYCLED = true; }
    if ( IS_RECYCLED ) { continue; }
    
    if ( LDMP ) {
      printf(" xxx %s: ivar[tot,file,word]=%2d,%2d,%2d  word='%s' \n",
	     fnam, ivar_tot,ivar_file,ivar_word, word); fflush(stdout);
    }

    // Nov 15 2020: check for data override and parshift override
    write_word_override(ivar_tot,  indx, word);
    write_word_parshift(ivar_tot,  indx, word);     

    int n0 = strlen(line_out), n1=strlen(word);
    if ( (n0 + n1) >= MXCHAR_LINE ) {
      print_preAbort_banner(fnam);
      printf("\t line_out = '%s' \n", line_out);
      printf("\t next word to add = '%s' \n", word);
      sprintf(c1err,"len(line_out) + len(word = %d + %d = %d", n0, n1, n0+n1);
      sprintf(c2err,"but MXCHAR_LINE = %d", MXCHAR_LINE);
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }

    strcat(line_out, word  );  // <== crash here using table-dump mode
    strcat(line_out, blank );
  }

  fprintf(fout,"%s\n", line_out);

  ISTAT = 1;

  //  if ( LDMP ) { debugexit(fnam); }

  return(ISTAT);

} // end write_fitres_line

// ================================================
void  write_word_override(int ivar_tot, int indx, char *word) {

  // Nov 15 2020
  // Check to overwrite word for ivar_tot and SN indx.
  //
  // Inputs:
  //   ivar_tot : index of variable to check
  //   indx     : SN index
  //   word     : string containing original FITRES value
  //
  // Output
  //   word     : final string containing value;
  //               either original or override value.
  //
  
  // Jan 27 2021: write any zXXX variable with %.5f format.

  int NVAR_OVERRIDE  = INFO_DATA.NVAR_OVERRIDE ;
  int ivar_over ;
  bool IS_z;
  char *varName ;
  char fnam[] = "write_word_override";  (void)fnam;

  // ---------- BEGIN -------------

  if ( NVAR_OVERRIDE == 0 ) { return; }

  ivar_over = INFO_DATA.IVAR_OVERRIDE_OUTPUT_INVMAP[ivar_tot];
  if ( ivar_over < 0 ) { return; }

  // this variable gets an override value fval:
  float fval = INFO_DATA.PTRVAL_OVERRIDE[ivar_over][indx];

  // for formatting, check if variable contains zHD
  varName   = OUTPUT_VARNAMES.LIST[ivar_tot]; 
  IS_z      = ( varName[0] == 'z' );

  // replace word string
  if ( IS_z ) 
    { sprintf(word,"%.5f", fval); }
  else
    { sprintf(word,"%.3f", fval); }

  return;

} // end write_word_override

// ================================================
void  write_word_parshift(int ivar_tot, int indx, char *word) {

  // Nov 3 2024
  // Check to shift value in word for ivar_tot and SN indx.
  //
  // Inputs:
  //   ivar_tot  : absolute index of variable 
  //   indx      : SN index
  //   word      : string containing original FITRES value
  //
  // Output
  //   word     : final string containing value;
  //               either original or override value.
  //
  
  int NPARSHIFT = INPUTS.SELECT_PARSHIFT.NVAR;
  int ivar_parshift ;
  float fval ;
  bool IS_z;
  char *varName ;
  char fnam[] = "write_word_parshift";  (void)fnam;

  // ---------- BEGIN -------------

  if ( NPARSHIFT == 0 ) { return; }

  ivar_parshift = INFO_DATA.IVAR_PARSHIFT_OUTPUT_INVMAP[ivar_tot];
  if ( ivar_parshift < 0 ) { return; }

  // this variable gets an parshifted value fval:
  fval = INFO_DATA.PTRVAL_PARSHIFT[ivar_parshift][indx];

  // for formatting, check if variable contains zHD
  varName   = OUTPUT_VARNAMES.LIST[ivar_tot]; 
  IS_z      = ( varName[0] == 'z' );

  // replace word string
  if ( IS_z ) 
    { sprintf(word,"%.5f", fval); }
  else
    { sprintf(word,"%.3f", fval); }

  
  return;

} // end write_word_parshift

// ===============================================
void define_varnames_append(void) {

  // Nov 12 2020: add MUERR_VPEC
  // Dec 02 2020: add IZBIN & M0DIFERR
  // Apr 02 2025: write MUERR_RENORM only if INFO_CCPRIOR.USE=True

  bool DO_BIASCOR_MU  = (INPUTS.opt_biasCor & MASK_BIASCOR_MU );
  //bool DO_COVSCALE    = (INPUTS.opt_biasCor & MASK_BIASCOR_MUCOVSCALE) > 0;
  bool DO_COVADD      = (INPUTS.opt_biasCor & MASK_BIASCOR_MUCOVADD) > 0;

  int   NSN_BIASCOR       =  INFO_BIASCOR.TABLEVAR.NSN_ALL;
  char  tmpName[MXCHAR_VARNAME];
  char fnam[] = "define_varnames_append";  (void)fnam;

  // ----------- BEGIN -----------

  NVAR_APPEND = 0 ;
  if ( INPUTS.cat_only || INPUTS.cutwin_only ) { return; }

  sprintf(VARNAMES_APPEND[NVAR_APPEND],"CUTMASK");      NVAR_APPEND++ ;  
  sprintf(VARNAMES_APPEND[NVAR_APPEND],"MU");           NVAR_APPEND++ ;  
  sprintf(VARNAMES_APPEND[NVAR_APPEND],"MUMODEL");      NVAR_APPEND++ ;  

  // distance error from BBC
  sprintf(VARNAMES_APPEND[NVAR_APPEND],"MUERR");        NVAR_APPEND++ ;  

  // see ??
  if ( INFO_CCPRIOR.USE && !SUBPROCESS.USE )
    { sprintf(VARNAMES_APPEND[NVAR_APPEND],"MUERR_RENORM"); NVAR_APPEND++ ; }

  // contribution from LC fit only (no sigInt, no VPEC, no scale)
  sprintf(VARNAMES_APPEND[NVAR_APPEND],"MUERR_RAW");    NVAR_APPEND++ ;  

  // contribution from VPEC only, no scale
  sprintf(VARNAMES_APPEND[NVAR_APPEND],"MUERR_VPEC");   NVAR_APPEND++ ;  

  sprintf(VARNAMES_APPEND[NVAR_APPEND],"MURES");        NVAR_APPEND++ ;  
  sprintf(VARNAMES_APPEND[NVAR_APPEND],"MUPULL");       NVAR_APPEND++ ;  
  sprintf(VARNAMES_APPEND[NVAR_APPEND],"M0DIF");        NVAR_APPEND++ ;  
  sprintf(VARNAMES_APPEND[NVAR_APPEND],"M0DIFERR");     NVAR_APPEND++ ;  

  if ( INFO_CCPRIOR.USE ) 
    { sprintf(tmpName,"CHI2_BEAMS"); }
  else                    
    { sprintf(tmpName,"CHI2"); }
  sprintf(VARNAMES_APPEND[NVAR_APPEND],"%s",tmpName);   NVAR_APPEND++ ;  

  if ( INFO_CCPRIOR.USE ) 
    { sprintf(VARNAMES_APPEND[NVAR_APPEND],"PROBCC_BEAMS"); NVAR_APPEND++;  }


  if ( NSN_BIASCOR  > 0 ) {
    sprintf(VARNAMES_APPEND[NVAR_APPEND],"biasCor_nevt");     NVAR_APPEND++ ;  
    sprintf(VARNAMES_APPEND[NVAR_APPEND],"biasCor_mu");       NVAR_APPEND++ ;  
    sprintf(VARNAMES_APPEND[NVAR_APPEND],"biasCorErr_mu");    NVAR_APPEND++ ;  

    if ( DO_BIASCOR_MU == false ) {
      sprintf(VARNAMES_APPEND[NVAR_APPEND],"biasCor_mB");      NVAR_APPEND++ ;  
      sprintf(VARNAMES_APPEND[NVAR_APPEND],"biasCor_x1");      NVAR_APPEND++ ;  
      sprintf(VARNAMES_APPEND[NVAR_APPEND],"biasCor_c");       NVAR_APPEND++ ;  
    }
    sprintf(VARNAMES_APPEND[NVAR_APPEND],"biasCor_muCOVSCALE");   NVAR_APPEND++ ;  
    if ( DO_COVADD ) {
      sprintf(VARNAMES_APPEND[NVAR_APPEND],"biasCor_muCOVADD");   NVAR_APPEND++ ;
    }
    sprintf(VARNAMES_APPEND[NVAR_APPEND],"IDSAMPLE");          NVAR_APPEND++ ;  
    sprintf(VARNAMES_APPEND[NVAR_APPEND],VARNAME_IZBIN);     NVAR_APPEND++ ;  

  }

  return;
} // end define_varnames_append

// ===============================================
void write_NWARN(FILE *fp, int FLAG) {

  // FLAG=0 --> MUDIF file (1 row per z bin)
  // FLAG=1 --> FITRES file (1 row per SN)

  // ------------- BEGIN -------------

  if ( FLAG == 1 && INPUTS.cutmask_write != 0 ) {
    fprintf(fp,"# WARNING(MINOR): cutmask_write=%d "
	    "(grep CUTBIT SALT2mu.c | grep define) \n", INPUTS.cutmask_write );
    fflush(fp);
  }

  if ( NWARN_MUDIFERR_EMPTY > 0 ) {
    fprintf(fp,"# WARNING(MINOR): %d z bins excluded --> MUDIFFERR = %.0f\n", 
	    NWARN_MUDIFERR_EMPTY, MUDIFERR_EMPTY );
    fflush(fp);
  }

  if ( NWARN_MUDIFERR_ZERO > 0 ) {
    fprintf(fp,"# WARNING(SEVERE): %d z bins have MUDIFFERR = 0 --> %.0f\n", 
	    NWARN_MUDIFERR_ZERO, MUDIFERR_ZERO );
    fflush(fp);
  }

  // xxx NWARN_CRAZYERR[NCALL_SALT2mu_DRIVER_EXEC]
  int N_EXEC = NCALL_SALT2mu_DRIVER_EXEC;
  if ( NWARN_CRAZYERR[1] > 0 && N_EXEC > 1 ) {
    fprintf(fp,"# WARNING(MINOR): %d fit M0ERR had crazy values --> "
	    "fit repeated.\n", 	NWARN_CRAZYERR[1] );
    fflush(fp);
  }

  // give severe warning if last iteration has crazy errors
  if ( NWARN_CRAZYERR[N_EXEC] > 0 ) {
    fprintf(fp,"# WARNING(SEVERE): %d fitted M0ERR have crazy values "
	    "after final fit. \n", NWARN_CRAZYERR[N_EXEC] );
    fflush(fp);
  }

  // Apr 14 2020: check excessive loss from nobiascor cut
  int idsample, NREJ, NTOT, NPASS; 
  double frac, frac_percent;
  double frac_warn = INPUTS.frac_warn_nobiasCor;
  char *NAME, str_warn[40] ;
  for(idsample=0; idsample < NSAMPLE_BIASCOR; idsample++ ) {
    NPASS = NPASS_CUTMASK_BYSAMPLE[EVENT_TYPE_DATA][idsample];
    NREJ  = NREJECT_BIASCOR_BYSAMPLE[idsample];
    NTOT  = NPASS + NREJ;
    NAME  = SAMPLE_BIASCOR[idsample].NAME ;
    if ( NTOT > 0 ) { frac = (double)NREJ / (double)NTOT; }  else { frac = 0.0 ; }
    frac_percent = 100.0*frac;
    
    if ( frac > frac_warn ) { sprintf(str_warn,"***** WARNING *****"); } else { str_warn[0]=0; }

    fprintf(fp,"# BCOR_LOSS: %d of %d events (%.1f %%) "
	    "have no biasCor for %s   %s\n",
	    NREJ, NTOT, frac_percent, NAME, str_warn );	   
  }

  fprintf(fp,"\n"); fflush(fp);

  return ;

} // end write_NWARN

// ===============================================
void write_MUERR_INCLUDE(FILE *fp) {

  // Created Jun 25 2017
  // write vpec and lensing info in output file 
  // so that cosmology fitting program knows if/what
  // is already included in MUERR. Should help avoid
  // double-counting MUERR contributions.
  //
  // Oct 13 2019: write hash to make comment field
  // Oct 06 2021: remove obsolete line with zERR

  int USE=0;
  double tmpErr;
  char fnam[] = "write_MUERR_INCLUDE"; (void)fnam;

  // --------------- BEGIN ----------------

  tmpErr = INPUTS.zpecerr ;
  if ( tmpErr > 0.0 ) {
    fprintf(fp, "# MUERR_INCLUDE: zPECERR=%.5f \n", tmpErr );
    USE=1;
  }

  tmpErr = INPUTS.lensing_zpar;
  if ( tmpErr > 0.0 ) {
    fprintf(fp, "# MUERR_INCLUDE: SIGMA_LENS=%4f*z \n", tmpErr );
    USE=1;
  }

  if ( USE )  { fprintf(fp,"\n"); fflush(fp); }

  return ;

} // end write_MUERR_INCLUDE

// =====================================
void prep_blindVal_strings(void) {

  // Created Oct 22 2019
  // For each blinded param, create string of the form
  //   A + Bcos(C)
  //
  // so that the same blind-val can be written in
  // several different places.

  int ipar;
  double *blindpar, parval_orig; ;
  char *s;
  char fnam[] = "prep_blindVal_strings" ; (void)fnam;

  // --------- BEGIN ---------

  if ( (INPUTS.blindFlag & BLINDMASK_FIXPAR) == 0 ) { return; }

  for(ipar=0; ipar < MAXPAR; ipar++ ) {
    blindpar = INPUTS.blind_cosinePar[ipar];
    if ( blindpar[0] == 0.0 ) { continue; }
    s           = INPUTS.blindString[ipar] ;
    parval_orig = INPUTS.parval[ipar] - blindpar[0]*cos(blindpar[1]);
    sprintf(s, "%8.4f + %6.4f*cos(%f)", 
	    parval_orig, blindpar[0], blindpar[1] );     
  }

  return;

} // end prep_blindVal_strings

// ===============================================
void write_blindFlag_message(FILE *fout) {
  int  blindFlag = INPUTS.blindFlag ;
  int  ipar;
  double *blindpar ;
  // ----------- BEGIN --------------

  if ( !blindFlag ) { return; }

  fprintf(fout,"#\n");
  fprintf(fout,"#  *** WARNING: RESULTS ARE BLINDED *** \n");

  if ( (blindFlag & BLINDMASK_MUz)>0 ) {
    fprintf(fout,"#  m0_## values have blind offset = cos( z * %.3f ) \n",
	    INPUTS.blind_cosinem0 ); 
  }
  else {
    for(ipar=0; ipar < MAXPAR; ipar++ ) {
      blindpar = INPUTS.blind_cosinePar[ipar];
      if ( blindpar[0] != 0.0 ) {
	fprintf(fout,"#     %s = %s \n",
		FITRESULT.PARNAME[ipar], INPUTS.blindString[ipar] );
      }
    }
  }

  fprintf(fout,"#\n");
  return ;

} // end write_blindFlag_message


// ===============================================
void write_fitres_misc(FILE *fout) {

  // write misc info to fitres file depending on whether
  // CC prior is used.
  //
  // Sep 24 2019: write SUM_PROBIa and SUM_PROBCC
  //
  
  bool   IS_SIM = INFO_DATA.TABLEVAR.IS_SIM ;
  double chi2min, chi2red, SIGINT_AVG ;
  int    NDOF, NSNFIT, USE_CCPRIOR, NSN_BIASCOR ;
  BININFO_DEF  *BININFO_SIM_ALPHA, *BININFO_SIM_BETA ;

  // ------------- BEGIN -----------

  NSN_BIASCOR = INFO_BIASCOR.TABLEVAR.NSN_PASSCUTS ;
  USE_CCPRIOR = INFO_CCPRIOR.USE ; 
  SIGINT_AVG  = INFO_BIASCOR.SIGINT_AVG;
  BININFO_SIM_ALPHA = &INFO_BIASCOR.BININFO_SIM_ALPHA ;
  BININFO_SIM_BETA  = &INFO_BIASCOR.BININFO_SIM_BETA ;
  

  if ( !USE_CCPRIOR  ) {
    chi2min = FITRESULT.CHI2SUM_IA; 
    chi2red = FITRESULT.CHI2RED_IA; 
    NDOF    = FITRESULT.NDOF;
    NSNFIT  = FITRESULT.NSNFIT ;
  }
  else {
    chi2min = FITRESULT.CHI2SUM_IA ;
    chi2red = FITRESULT.CHI2RED_IA ; 
    NDOF    = (int)FITRESULT.NSNFIT_IA - FITINP.NFITPAR_FLOAT ;
    NSNFIT  = FITRESULT.NSNFIT ;
  }

  int MASK  = INPUTS.opt_biasCor ;
  int NUMD =  INFO_BIASCOR.NDIM ;    // default number of biasCor dimensions
  char comment[80];
  if ( MASK > 0 ) {

    comment[0] = 0;
    if ( INPUTS.ISMODEL_LCFIT_SALT2 ) 
      { sprintf(comment, "(N_alpha x N_beta = %d x %d)", (*BININFO_SIM_ALPHA).nbin,(*BININFO_SIM_BETA).nbin ); }
    else if ( INPUTS.ISMODEL_LCFIT_BAYESN ) 
      { comment[0] = 0; }
	
    fprintf(fout,"#  NSIM(%dD-BIASCOR)   = %d   %s\n",
	    NUMD, NSN_BIASCOR, comment);

    fprintf(fout,"#  sigint(%dD-BIASCOR) = %.3f \n",
	    NUMD, SIGINT_AVG );
     
  }
    
  fprintf(fout,"#  NSNFIT        = %d \n", NSNFIT );

  if ( USE_CCPRIOR ) { // write out contamination info
    double xn1a      = FITRESULT.NSNFIT_IA - FITRESULT.NSNSPEC_IA;
    double xncc      = FITRESULT.NSNFIT_CC;
    double xncc_true = (double)FITRESULT.NSNFIT_TRUECC ;
    double xnsn      = (double)FITRESULT.NSNFIT - (double)FITRESULT.NSNSPEC_IA ;
    double contam = xncc/(xn1a+xncc);
    double contam_true = xncc_true/xnsn;
    char comment[] = "photo-classified subset";
    fprintf(fout,"#  SUM_PROBIa    = %9.2f    "
	    "# %s \n", xn1a, comment);
    fprintf(fout,"#  SUM_PROBCC    = %9.2f    "
	    "# %s \n", xncc, comment);
    fprintf(fout,"#  CONTAM_DATA   = %.4f    "
	    "# SUM_PROB ratio for %s\n", contam, comment);
    if ( IS_SIM ) {
      fprintf(fout,"#  CONTAM_TRUE   = %.4f    "  
	      "# true NCC/(NIa+NCC) for %s (sim-data only)\n",
	      contam_true, comment );
    }
    
    fflush(FP_STDOUT);
  }

  fprintf(fout,"#  -2log(L)     = %.2f \n", FITRESULT.CHI2SUM_MIN );

  fprintf(fout,"#  dchi2red/dsigint = %.3f\n",
	  FITINP.DCHI2RED_DSIGINT);

  fprintf(fout,"#  chi2(Ia)/dof = %.2f/%i = %.3f  \n",
	  chi2min, NDOF, chi2red );
  
  fflush(fout);
  return ;

} // end write_fitres_misc

// ================================
void write_cat_info(FILE *fout) {

  // Write header info at top of file. If there is a DOCANA block
  // copy it and write new info in same YAML format.

  int NFILE = INPUTS.nfile_data; 
  int ifile, NWD, GZIPFLAG, FOUND_DOCANA = 0, FOUND_DOCANA_END=0 ;
  FILE *finp ;
  bool skip_line ;
  int  MEMC = MXCHAR_LINE * sizeof(char) ;
  char *line = (char*) malloc(MEMC);
  char nline_read=0,  KEY[100] ;
  char fnam[] = "write_cat_info" ;

  // --------- BEGIN --------

  // check for DOCUMENTATION block (Aug 21 2023)
  finp  = open_TEXTgz(INPUTS.dataFile[0], "rt", 0, &GZIPFLAG, fnam ); 
  while ( fgets (line, MXCHAR_LINE, finp) !=NULL  ) {

    NWD = store_PARSE_WORDS(MSKOPT_PARSE_WORDS_STRING,line, fnam);    
    skip_line = ( NWD == 0 || strlen(line)==0 );

    if ( !skip_line ) {

      nline_read++ ;
      // skip if first wd of line is not a valid row key
      get_PARSE_WORD(0, 0, KEY, fnam);

      if ( strcmp(KEY,KEYNAME_DOCANA_REQUIRED)==0 )  { FOUND_DOCANA = 1; }

      if ( strcmp(KEY,KEYNAME2_DOCANA_REQUIRED)==0 ) { FOUND_DOCANA_END = 1; }
    }

    // print DOCANA line
    if ( FOUND_DOCANA   && !FOUND_DOCANA_END ) { fprintf(fout,"%s", line); }

    // just before end of DOCANA, embed cat-file notes into DOCANA block 
    if ( FOUND_DOCANA_END ) { 

      char pad[] = "    "; // need to compute pad spacing from PURPOSE indentation
      fprintf(fout,"\n");
      fprintf(fout,"%sCAT_FILE_NOTES:\n", pad);
      fprintf(fout,"%s%sSNANA_VERSION: %s\n", pad, pad, SNANA_VERSION_CURRENT);

      if ( INPUTS.cat_prescale <= 1 ) {
	fprintf(fout,"%s%sCOLUMN_APPEND:  %s \n", pad, pad, 
		INPUTS.append_varname_missing);
	fprintf(fout,"%s%sCOLUMN_DROP:    %s \n", pad, pad, 
		OUTPUT_VARNAMES.DROPLIST );
      }
      else {
	fprintf(fout,"%s%sPRESCALE: %d\n",  pad, pad, INPUTS.cat_prescale);
      }

      fprintf(fout,"%s%sINPUT_CAT_FILES: \n", pad, pad);
      for(ifile=0; ifile < NFILE; ifile++ ) {
	fprintf(fout,"%s%s - %s \n", pad, pad, INPUTS.dataFile[ifile] );
      }

      fprintf(fout,"%s\n\n", line); 
      break;
    }

    if (nline_read > 0 && !FOUND_DOCANA ) { break; }
    
  } // end while

  fclose(finp);

  if ( FOUND_DOCANA ) { return; }

  // - - - - -
  // if we get here there is no DOCANA, so just write comment notes 
  // at top of file.
  if ( strlen(SNTABLE_VERSION_PHOTOMETRY) > 0 )  { 
    fprintf(fout,"# %s %s \n", 
	    KEYNAME_VERSION_PHOTOMETRY, SNTABLE_VERSION_PHOTOMETRY);
  }

  fprintf(fout,"# SNANA_VERSION: %s \n", SNANA_VERSION_CURRENT);

  fprintf(fout,"# Catenated data files: \n");
  for(ifile=0; ifile < NFILE; ifile++ ) {
    fprintf(fout,"#   + %s \n", INPUTS.dataFile[ifile] );
  }
  
  if ( INPUTS.cat_prescale <= 1 ) {
    fprintf(fout,"#\n# Appended columns: %s \n", 
	    INPUTS.append_varname_missing);
    fprintf(fout,"#\n# Dropped columns: %s \n", 
	    OUTPUT_VARNAMES.DROPLIST );
  }
  else {
    fprintf(fout,"# PRESCALE = %d\n",
	    INPUTS.cat_prescale);
  }

  fprintf(fout,"#\n");
  fflush(fout);

  return;
} // end write_cat_info


// ================================
void write_cutwin_info(FILE *fout) {

  // Write header info at top of file. 
  int NFILE = INPUTS.nfile_data; 
  int ifile, idsample ;
  // --------------- BEGIN -----------

  fprintf(fout,"# SNANA_VERSION: %s \n", SNANA_VERSION_CURRENT);

  fprintf(fout,"# Apply CUTWIN cuts to data files: \n");
  for(ifile=0; ifile < NFILE; ifile++ ) {
    fprintf(fout,"#   + %s \n", INPUTS.dataFile[ifile] );
  }

  fprintf(fout,"# and skip BBC fit. \n");
  fprintf(fout,"# This file is for DIAGNOSTIC only, and not used in any part of BBC task. \n");
  fprintf(fout,"#\n");
  fprintf(fout,"#   IDSAMPLE definition \n");

  for(idsample=0; idsample < NSAMPLE_BIASCOR; idsample++ ) {
    fprintf(fout, "#    %2d       %s \n", idsample, SAMPLE_BIASCOR[idsample].NAME);
  }
  fprintf(fout,"\n");
  fflush(fout);

  return;

} // end write_cutwin_info

// =====================================
int ISBLIND_FIXPAR(int ipar) {

  // Created Aug 2017
  // Returns 1 if this 'ipar' parameter is blinded
  
  int blindFlag = INPUTS.blindFlag ;
  int NOTBLIND=0, BLIND=1;
  int DATAFLAG;
  // --------------- BEGIN --------------

  // first check if blindFlag is set for FIXPAR option
  if ( (blindFlag & BLINDMASK_FIXPAR)==0 ) 
    { return(NOTBLIND); } 

  // continue for DATA or if special flag is set to blind sim.
  DATAFLAG = ( ISDATA_REAL || ( blindFlag & BLINDMASK_SIM)>0 );
  if ( DATAFLAG == 0 ) { return(NOTBLIND); }

  if ( INPUTS.blind_cosinePar[ipar][0] != 0.0 ) 
    { return(BLIND); } 
  else 
    { return(NOTBLIND); } 

} // end ISBLIND_FIXPAR


// =====================================
double BLIND_OFFSET(int ipar) {

  // Created Feb 2016
  // Input ipar is the MINUIT M0off parameter 
  // Returns blind offset for M0Off parameter.
  // This is called after fitting to blind the fitted M0
  // before printing.

  double zero = 0.0 ;
  // ---------------------
  // never blind for sims or if blindflag is turned off

  // bail of MU-vs-z blinding is NOT set
  if ( (INPUTS.blindFlag & BLINDMASK_MUz)== 0 ) 
    { return zero ; }

  // do NOT blind for nuissance parameters.
  if ( ipar < MXCOSPAR )   { return zero ; }

  // blind only for the magOff params
  double z, arg, off ;
  int iz ;
  iz  = INPUTS.izpar[ipar];
  z   = INPUTS.BININFO_z.lo[iz] ;  
  INPUTS.blind_cosinem0 = 10.0 ;
  arg = z * INPUTS.blind_cosinem0 ;
  off = cos(arg) ;
  return(off);

} // end BLIND_OFFSET


// ==========================================
void get_CCIDindx(char *CCID, int *indx) {

  // May 23, 2012
  // return integer *indx corresponding to CCID

  int n, NSN_DATA ;
  char fnam[] = "get_CCIDindx";

  // -------------- BEGIN -----------------

  n = *indx;

  while ( strcmp(INFO_DATA.TABLEVAR.name[n],CCID) != 0  ) {
    n++ ;  
    NSN_DATA = INFO_DATA.TABLEVAR.NSN_ALL ;
    if( n > NSN_DATA ) {
      sprintf(c1err,"Cannot find SALT2mu index for CCID='%s'", CCID);
      sprintf(c2err,"after checking all %d SN", NSN_DATA);
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }
  }


  *indx = n ; // load output arg

} // end of get_CCIDindx


// Nov 26 2026: write_fitres_line_append removed; replaced by write_fitres_appendcol.


// **************************************
double avemag0_calc(int opt_dump) {

  // Created Aug 22, 2012 
  // code moved from main and fixed bug.
  //
  // Jan 24, 2013: 
  //   fix aweful bug found by Y.Lo;  iz -> izuse to compute mag0.
  //   Fix affects fit when iz bins with too few events are skipped.
  //
  // Feb 2016: opt_dump>0 --> print result to stdout
  // Jun 27 2017: REFACTOR z bins

  int nzfit, iz, isplit, IOFF_MAG0 ;
  double norm, mag0, d_nzfit, ave ;
  char fnam[] = "avemag0_calc"; (void)fnam;

  // -------------- BEGIN -----------------

  norm    = 0.0;
  ave     = 0.0;
  isplit  = NJOB_SPLITRAN ;
  IOFF_MAG0 = MXCOSPAR ;

  for (iz=0; iz < INPUTS.nzbin; iz++ )     {

    if ( FITINP.ISFLOAT_z[iz] == 0 ) { continue ; }

    nzfit    = FITINP.NEVT_zFIT[iz] ;  // number of SN fitted in this z bin
    d_nzfit  = (double)nzfit ;
    mag0     = FITRESULT.PARVAL[isplit][IOFF_MAG0+iz] ;

    norm    += d_nzfit ;   
    ave     += d_nzfit * mag0 ;

    /*
    printf(" xxx iz=%d  nzbin=%d  norm=%f mag0=%f  \n", 
	   iz, nzfit , norm, mag0 );
    */
    
  }

  ave /= norm; // global
  
  if ( opt_dump ) {
    fprintf(FP_STDOUT,
	    "Average mag0 offset = %f  (wgted by NSN per z bin)\n", ave);
    fflush(FP_STDOUT);
  }

  return(ave);

}  // end of avemag0_calc


// *********************************************
void  M0dif_calc(void) {

  // compute M0dif[iz] = M0(iz) - AVEMAG0,
  // and apply optional blind offset.
  // Note that iz-index is sparse index from 0 to NZUSE-1
  //
  // Jun 27 2017: REFACTOR z bins
  // Oct 13 2019: if MUDIFERR=0, set to 999 or 666 and increment NWARN

  int iz, n;
  double VAL, ERR;

  // --------------- BEGIN --------------
  NWARN_MUDIFERR_ZERO   = 0 ;
  NWARN_MUDIFERR_EMPTY  = 0 ;

  for ( n=MXCOSPAR ; n < FITINP.NFITPAR_ALL ; n++ ) {

    VAL = FITRESULT.PARVAL[NJOB_SPLITRAN][n] ;
    ERR = FITRESULT.PARERR[NJOB_SPLITRAN][n] ;

    // one of the m0 params in a z bin
    VAL -= FITRESULT.AVEMAG0 ; 
    VAL += BLIND_OFFSET(n);

    iz  = INPUTS.izpar[n] ; 

    if ( FITINP.ISFLOAT_z[iz] == 0 )
      { VAL=0.0 ; ERR=MUDIFERR_EMPTY;  NWARN_MUDIFERR_EMPTY++; }
    else if ( ERR < 1.0E-12 )
      { ERR = MUDIFERR_ZERO ; NWARN_MUDIFERR_ZERO++; }

    FITRESULT.M0DIF[iz] = VAL ;
    FITRESULT.M0ERR[iz] = ERR ;

  }

} // end M0dif_calc


// *********************************************
void muerr_renorm(void) {

  // Created Dec  2020
  //
  // Compute *muerr_renorm for each event such that
  // in each BBC redshift bin,
  //
  //    sum [1/muerr_renorm^2] = 1/M0DIFERR^2
  //
  // Include BEAMS prob 1/sqrt(PIa_BEAMS) for each event and 
  // constant scale within each redshift bin.
  // 
  // As a diagnostic crosscheck:
  // For each z-bin, use unbinned values to compute weighted 
  // M0DIF-mean and M0DIF-error; flag discrepancies > 0.001 mag.
  //
  // Oct 17 2022: avoid pia=0 for WGT computation
  // Apr 02 2025: return if there is no CCPRIOR/BEAMS

  int NSN_DATA   = INFO_DATA.TABLEVAR.NSN_ALL ;  
  int MEMD       = NSN_DATA * sizeof(double);
  int debug_malloc = INPUTS.debug_malloc ;
  int iz, isn, cutmask ;
  double SUM_WGT[MXz], SUM_MURES[MXz], MURES_check[MXz], M0ERR_check[MXz];
  double RATIO_MUERR[MXz], DIF_MURES[MXz];
  double muerr, mures, WGT, ratio, dif, pcc, pia ;
  double tol_warn = 0.002; // increase .001 -> .002 June 17 2025
  double pia_min  = 1.0E-6;
  char star_mures[2] ;
  char fnam[] = "muerr_renorm" ;

  // --------- BEGIN -----------

#ifdef USE_SUBPROCESS
  if ( SUBPROCESS.USE ) { return; }
#endif

  if ( INPUTS.fixpar_all > 0 ) { return; }
  fprintf(FP_STDOUT,
	  "\n  %s: compute MUERR_RENORM to preserve M0DIF wgt per z bin\n", fnam );
  fflush(FP_STDOUT);
  
  print_debug_malloc(+1*debug_malloc,fnam);
  INFO_DATA.muerr_renorm = (double*) malloc(MEMD);
  
  for(iz=0; iz < MXz; iz++ )  { SUM_WGT[iz] = SUM_MURES[iz] = 0.0 ; }
  
  for(isn=0; isn < NSN_DATA; isn++ ) {
  
    cutmask    = INFO_DATA.TABLEVAR.CUTMASK[isn]  ;
    if ( cutmask ) { continue; }
    
    iz         = INFO_DATA.TABLEVAR.IZBIN[isn] ;
    muerr      = INFO_DATA.muerr[isn];
    mures      = INFO_DATA.mures[isn] ;
    pcc        = INFO_DATA.probcc_beams[isn];
    pia        = 1.0 - pcc;
    if ( pia < pia_min ) { pia = pia_min; } // avoid WGT=0, Oct 2022

    WGT             = pia / (muerr*muerr) ;
    SUM_WGT[iz]    += WGT;
    SUM_MURES[iz]  += (mures * WGT) ;
    
  } // end isn


  // - - - - -
  // compute diagnostic for each z bin
  for(iz=0; iz < INPUTS.nzbin ; iz++ ) {
    RATIO_MUERR[iz]  = 0.0;
    DIF_MURES[iz]    = 0.0;

    if ( SUM_WGT[iz] == 0.0 ) { continue ; }

    MURES_check[iz] = SUM_MURES[iz] / SUM_WGT[iz] ;
    M0ERR_check[iz] = 1.0 / sqrt(SUM_WGT[iz]) ;

    RATIO_MUERR[iz] = M0ERR_check[iz] / FITRESULT.M0ERR[iz] ;
    DIF_MURES[iz]   = MURES_check[iz] ; 
  }

  // - - - - - 
  // loop over data again and compute muerr_renorm
  for(isn=0; isn < NSN_DATA; isn++ ) {
    cutmask    = INFO_DATA.TABLEVAR.CUTMASK[isn]  ;
    if ( cutmask ) { continue; }
    muerr      = INFO_DATA.muerr[isn];
    iz         = INFO_DATA.TABLEVAR.IZBIN[isn] ;
    pcc        = INFO_DATA.probcc_beams[isn];
    pia        = 1.0 - pcc;
    if ( pia < pia_min ) { pia = pia_min; } // avoid divide-by-zero below

    ratio      = RATIO_MUERR[iz];
    INFO_DATA.muerr_renorm[isn] = (muerr/ratio)/sqrt(pia) ;
  }


  // print stuff
  int NERR = 0 ;
  for(iz=0; iz < INPUTS.nzbin ; iz++ ) {
    if ( SUM_WGT[iz] == 0.0 ) { continue ; }

    ratio = RATIO_MUERR[iz];
    dif   = DIF_MURES[iz];

    sprintf(star_mures," ");
    if ( fabs(dif) > tol_warn ) { NERR++; sprintf(star_mures,"*"); }

    fprintf(FP_STDOUT,
	     "    <z_%2.2d>=%.3f  muerr *= %.3f  [MURES check = %7.4f%s]\n", 
	   iz, INPUTS.BININFO_z.avg[iz], 1.0/ratio, dif, star_mures );
    fflush(FP_STDOUT);

    /* xxx
    printf("     %2d  %6.4f   %7.4f/%7.4f%s  \n",
	   iz, INPUTS.BININFO_z.avg[iz],
	   FITRESULT.M0DIF[iz], M0DIF_check[iz], star_avg );
    */
  }


  if ( NERR > 0 ) {
    fprintf(FP_STDOUT,
	    " WARNING: %d of %d z bins fail M0DIF check with tol=%f \n",
	   NERR, INPUTS.nzbin, tol_warn );
    fflush(FP_STDOUT);
  }



  return ;

} // end muerr_renorm



// *********************************************
 void printCOVMAT(FILE *fp, int NPAR_FLOAT, int NPARz_write, char *callFun) {

  // Created Nov 30 2017
  //   [move code out of main]
  //
  // Inputs:
  //   fp          : file pointer to write to
  //   NPAR_FLOAT  : total number of floated params
  //   NPARz_write : number of zM0 params to include
  //
  // Jun 2019: pass fp to allow writing to file or stdout.
  // Dec 9 2019: avoid truncating FITRESULTS.PARNAME to 10 chars.
  // Dec 2 2020: move mnemat_ call to exec_mnpout_mnerrs.

  int    iMN, jMN, i, j ;
  double cov, cov_diag, terr[MAXPAR], corr ;
  char tmpName[MXCHAR_VARNAME], msg[MXPATHLEN];

  char fnam[200];
  concat_callfun_plus_fnam(callFun, "printCOVMAT", fnam); // return fnam 

  // --------- BEGIN ----------

  if ( INPUTS.cat_only || INPUTS.cutwin_only ) { return; }

  if ( NPARz_write > MXCOSPAR ) 
    { sprintf(msg, "%s: Reduced COV matrix:", fnam); }
  else
    { sprintf(msg, "%s: Reduced COV matrix with %d m0_ bins:", 
	      fnam, NPARz_write); }

  fprintf(fp, "\n# %s\n", msg); fflush(fp);
  fflush(fp);

  for ( iMN=0 ; iMN < NPAR_FLOAT ; iMN++ )
    {
      i  = FITINP.IPARMAP_MN[iMN]  ;
      if ( i - MXCOSPAR >= NPARz_write ) { continue; }
      sprintf(tmpName, "%s", FITRESULT.PARNAME[i] );
      tmpName[10] = 0;    // force truncation of name
      cov_diag    = FITRESULT.COVMAT[iMN][iMN];
      terr[iMN] = sqrt(cov_diag);

      //      fprintf(fp,"%2i ",iMN+1); 
      fprintf(fp,"# %-10.10s ", tmpName ); 
      fflush(fp);

      for (jMN=0; jMN <= iMN; ++jMN)	{
	j  = FITINP.IPARMAP_MN[jMN]  ;
	if ( j - MXCOSPAR >= NPARz_write ) { continue; }
	cov  = FITRESULT.COVMAT[iMN][jMN];
	corr = cov/(terr[iMN]*terr[jMN]);
	fprintf(fp, "%6.3f ",corr);
      }
      fprintf(fp,"\n");  fflush(fp);
    }

  fprintf(fp,"#\n\n");  fflush(fp);

  return ;

} // end printCOVMAT

// *********************************************
int keep_cutmask(int cutmask) {

  // Returns 1 if this cutmask is allowed and the
  // SN is written to the output fitres file.
  // Returns 0 if this error code is not allowed;
  // the SN is not written out.
  //
  // User input 'cutmask_write' is a mask of
  // errocode bits that are allowed; if any other
  // bit is set then return 0.
  //

  int ovp;
  int cutmask_write = INPUTS.cutmask_write ;
  //  char fnam[] = "keep_cutmask" ;

  // ---------------- BEGIN -------------

  // -1 is the same as allowing all bits.
  if (cutmask_write == -1 )                { return 1 ; }
  if (cutmask_write == 0 && cutmask == 0 ) { return 1 ; }

  // check specific cut bits to keep
  ovp = ( INPUTS.cutmask_write & cutmask );
  
  if ( (cutmask - ovp) > 0 ) 
    { return 0 ; }
  else
    { return 1 ; }

} // end of keep_cutmask


// ==============================================
double cosmodl_forFit(double zhel, double zcmb, double *cosPar) {

  // Created Jan 2016.
  //
  // This is a shell function to avoid nan when Omega_L > 1 with
  // fixed curvature.  When OL > 0.97 do an extrapolation based
  // on the slope ddl/dOL near OL ~ 1.

  int ipar, i;
  int IPAR_OL = 0 ;
  double dl, DL[2], OL, slp, cosPar_local[10] ;
  double OL_extrap[2] = { 0.97, 0.99 } ;
  char fnam[] = "cosmodl_forFit" ;  (void)fnam;

  // -------------- BEGIN -------------

  OL = cosPar[0];

  if ( OL > OL_extrap[0] ) {
    for(ipar=0 ; ipar< NCOSPAR ; ipar++ ) 
      { cosPar_local[ipar] = cosPar[ipar] ; }

    for(i=0; i <2; i++ ) {
      cosPar_local[IPAR_OL] = OL_extrap[i] ;
      DL[i] = cosmodl(zhel,zcmb,cosPar_local); // orig zhel treatment correct here
    }

    slp = (DL[1] - DL[0]) / (OL_extrap[1] - OL_extrap[0]) ;
    dl  = DL[0] + ( OL - OL_extrap[0] )*slp ;
  }
  else {
    dl = cosmodl(zhel,zcmb,cosPar);  // orig zhel treatment correct here
  }

  /*
  if ( OL > 2.8 ) {
    printf(" zzz z=%.4f  OL = %.4f  dl=%f (dl0,dl1=%f,%f) \n", 
	   z, OL, dl, dl0, dl1 ); fflush(stdout);
    fflush(stdout);
  }
  */


  return(dl);

} // end cosmodl_forFit

double cosmodl(double zhel, double zhd, double *cosPar)
{
  // Dec 11 2020: 
  // pass both zhel and zhd, where zhd has both cmb and vpec corrections.
 
  const double  cvel = LIGHT_km; // 2.99792458e5;
  const double  tol  = 1.e-6;
  double dflat, distance, H0inv ;
  double omega_k, OK, dl  ;
  char fnam[] = "cosmodl" ;

  // ------------- BEGIN --------------

  // Feb 2023: check zpoly instead of LCDM.
  // For conceptual testing only; not for real analysis.
  if ( INPUTS.GENPOLY_MUREF.ORDER >= 0 ) {
    double muref = eval_GENPOLY(zhd, &INPUTS.GENPOLY_MUREF, fnam); 
    double arg = (0.2*muref-5.0);
    dl         = pow(10.0,arg);
    return (dl);
  }

  // - - - - - - - -
  //  omega_l = cosPar[0];  // not used
  omega_k = cosPar[1];
  //  wde     = cosPar[2]; // not used
  //  wa      = cosPar[3]; // not used

  if(fabs(omega_k)<tol) { omega_k = 0.0; }
  OK      = fabs(omega_k);

  //comoving distance to redshift
  dflat = rombint(inc, 0.0, zhd, cosPar, tol);

  H0inv = 1.0/INPUTS.H0 ;

  if( omega_k == 0.0  ) 
    { distance = cvel*H0inv*dflat; }
  else if(omega_k<0.0) 
    { distance = cvel*H0inv*(1.0/sqrt(OK))*sin(sqrt(OK)*dflat); }
  else 
    { distance = cvel*H0inv*(1.0/sqrt(OK))*sinh(sqrt(OK)*dflat); }

  dl = (1.0+zhel)*distance ;
  return( dl );

} // end cosmodl


double rombint(double f(double z, double *cosPar),
	       double a, double b, double *cosPar, double tol) {

  /*
    Rombint returns the integral from a to b of using Romberg integration.
                                                                               
    The method converges provided that f(x) is continuous in (a,b).
    f must be double precision and must be declared external in the 
    calling routine.  Input "tol" indicates the desired relative 
    accuracy in the integral.
  */
  
#define MAXITER 23
#define MAXJ 5
  double g[MAXJ+2];
  double h,gmax,error,g0,fourj,g1, ztmp;
  int nint,i,k,j,jmax;

  g0 = 0.0 ; // init outut value (Jan 2017)
  h = 0.5*(b-a);
  gmax = h*( f(a,cosPar) + f(b,cosPar) );
  g[0] = gmax;
  nint = 1;
  error = 1.0e20;
  for (i=1;i<=MAXITER;++i) {
    if (fabs(error)<tol) break;
    //Calculate next trapezoidal rule approximation to integral.
    g0=0.0;
    for (k=0;k<nint;++k) { 
      ztmp = a+(2*k+1)*h ;
      g0 += f(ztmp,cosPar) ; 
    }
    g0 = 0.5*g[0] + h*g0;
    h  = 0.5*h;
    nint = nint + nint;
    if (i<MAXJ) { jmax=i; }
    else        { jmax=MAXJ; }
    fourj=1.0;
    
    for (j=0;j<jmax;++j)      {
      //  ! Use Richardson extrapolation.
      fourj=4.0*fourj;
      g1=g0+(g0-g[j])/(fourj-1.0);
      g[j]=g0;
      g0=g1;
    }
    
    if (fabs(g0)>tol) 
      { error = 1.0 - gmax/g0; }
    else 
      { error = gmax; }
    
    gmax     = g0;
    g[jmax]  = g0;
  }
  
  if (i==MAXITER && fabs(error)>tol) {
    fprintf(FP_STDOUT, "Rombint failed to converge; integral = %e +- %e \n",
	   g0, error);
  }
  
  return(g0);
} // end rombint


double inc(double z, double *cosPar) {

  // Nov 22 2017: speed things up a little with fabs checks on zzpow and wa
  double hubble, rhode, omega_m, omega_k, omega_l, wde, wa ;
  double zz, zzpow;
  
  zz = 1.0 + z;
  
  omega_l = cosPar[0]; 
  omega_k = cosPar[1];
  wde     = cosPar[2];
  wa      = cosPar[3];

  if ( fabs(omega_k) < 1.0E-6 ) { omega_k = 0.0 ; }
  omega_m = 1.0 - omega_l - omega_k;

  zzpow = 3.0 * ( 1.0 + wde + wa ) ;

  rhode = omega_l; 
  if ( fabs(zzpow) > 1.0E-9 ) { rhode *= pow(zz,zzpow); }
  if ( fabs(wa)    > 1.0E-6 ) { rhode *= exp(-3.0*(wa*z/zz)); }
  
  hubble = sqrt( (omega_m*(zz*zz*zz)) + rhode + (omega_k*(zz*zz)) );
  
  return(1.0/hubble);

} // end inc


void ludcmp(double* a, const int n, const int ndim, int* indx, 
       double* d, int* icon)
{
  /* System generated locals */
  int i1, i2, i3;  (void)i3;

  /* Local variables */
  int imax = 0;
  int  i, j, k;
  double aamax, dum, sum;
  double vv[100] = { 0.0 };
    
  /* Function Body */
  *icon = 1;
  *d = 1.0;
  i1 = i2 = -9 ; // init to avoid compiler warnings (Jan 2017)

  for (i = 0; i < n; ++i) 
  {
    aamax = 0.0;
  
    for (j = 0; j < n; ++j) 
    {
      if (fabs(a[i + j * ndim]) > aamax) 
      {
	aamax = fabs(a[i + j * ndim]);
      }
    }

    /* MH       IF (AAMAX.EQ.0.) PAUSE 'Singular matrix.' */
    if (aamax == 0.0) 
    {
      fprintf(FP_STDOUT, 
	     "LU decomposition (ludcmp.c) : Singular matrix, but continue. "
	     "%d %d %d %d %d\n",i,j,i1,i2,ndim);
      *icon = -10;
      return;
      
    }

    vv[i] = 1.0 / aamax;
  }

  /* OK to HERE */
  i1 = n;
  for (j = 0; j < n; ++j) 
  {
    if (j > 0) 
    {
      for (i = 0; i < j; ++i) 
      {
	sum = a[i + j * ndim];
	if (i > 0) 
	{
	  i3 = i - 1;
	  for (k = 0; k < i; ++k) 
	  {
	    sum -= a[i + k * ndim] * a[k + j * ndim];
	  }
	  a[i + j * ndim] = sum;
	}
      }
    }

    aamax = 0.0;

    for (i = j; i < n; ++i) 
    {
      sum = a[i + j * ndim];
      if (j > 0) 
      {
     
	for (k = 0; k < j; ++k) 
	{
	  sum -= a[i + k * ndim] * a[k + j * ndim];
	}
	a[i + j * ndim] = sum;
      }

      dum = vv[i] * fabs(sum);
      if (dum >= aamax) 
      {
	imax = i;
	aamax = dum;
      }
    }

    if (j != imax) 
    {
    
      for (k = 0; k < n; ++k) 
      {
	dum = a[imax + k * ndim];
	a[imax + k * ndim] = a[j + k * ndim];
	a[j + k * ndim] = dum;
      }
      *d = - *d;
      vv[imax] = vv[j];
    }

    indx[j] = imax;
    if (j != (n-1)) 
    {
      /*          IF(A(J,J).EQ.0.)A(J,J)=TINY */
      if (fabs(a[j + j * ndim]) <= 1.e-20) 
      {
	if (a[j + j * ndim] > 0.0) 
	{
	  a[j + j * ndim] = 1.0e-20;
	} 
	else 
	{
	  a[j + j * ndim] = -1.0e-20;
	}
      }

      dum = 1.0 / a[j + j * ndim];
     
      for (i = j + 1; i < n; ++i) 
      {
	a[i + j * ndim] *= dum;
      }
    }
  }

  /*      IF(A(N,N).EQ.0.)A(N,N)=TINY */
  if (fabs(a[n-1 + (n-1) * ndim]) <= 1.0e-20) 
  {
    if (a[n-1 + (n-1) * ndim] > 0.0) 
    {
      a[n-1 + (n-1) * ndim] = 1.0e-20;
    }
    else 
    {
      a[n-1 + (n-1) * ndim] = -1.0e-20;
    }
  }
  return;
} /* ludcmp */

void lubksb(const double* a, const int n, const int ndim, 
	    const int* indx, double* b)
{
  /* System generated locals */
  int i, j, i1, ii, ll;
  double sum;

  
  /* Function Body */
  ii = -1;
  i1 = n;
  for (i = 0; i < i1; ++i) 
  {
    ll = indx[i];
    sum = b[ll];
    b[ll] = b[i];
    if (ii != -1) 
    {
      for (j = ii; j < i; ++j) 
      {
	sum -= a[i + j * ndim] * b[j];
      }
    } 
    else 
    {
      if (sum != 0.0) 
      {
	ii = i;
      }
    }
    b[i] = sum;
  }

  for (i = n-1; i >= 0; --i) 
  {
    sum = b[i];
    if (i < n-1) 
    {
   
      for (j = i + 1; j < n; ++j) 
      {
	sum -= a[i + j * ndim] * b[j];
      }
    }
    b[i] = sum / a[i + i * ndim];
  }
  return;
} /* lubksb */


// ======================================
void print_SALT2mu_HELP(void) {

  static char *help[] = {

    "",
    "\t ***** SALT2mu (BBC) help menu *****",
    "SALT2mu.exe <inputFile>   <keyopt1=arg1> <keyopt2=arg2> etc ...",
    "",
    "#   input file and command line key-options",
    "",
    " - - - - -  Input data - - - - - ",
    "",
    "datafile=<comma-sep list of fitres file names to analyze>",
    "",
    "datafile_override=<over1.dat,over2.dat,etc...>",
    "   comma-sep list of data-overrides enbled for",
    "   zHEL, VPEC, VPEC_ERR, HOST_LOGMASS",
    "   if VPEC [VPEC_ERR] is changed, so is zhd [zhderr]",
    "",
    "model_lcfit=SALT2 (default) or BAYESN",
    "",
    "nmax=100                 # select first 100 events only",
    "nmax=70(SDSS),200(PS1MD) # select 70 SDSS and 200 PS1MD",
    "nmax=300,200(PS1MD)      # select 300 total, with 200 in PS1MD sub-sample",
    "nmax=300,100(DEEP)       # select 300 total, with 100 in DEEP field",
    "     # note that nmax can operate on SURVEY and/or FIELD name",
    "",
    "cid_select_file=<file with CID accept-only list>",
    "cid_reject_file=<file with CID reject list>",
    "       (FITRES or unkeyed list format)",
    "izbin_from_cid_file=1        # use izbin in cid_selecr_file",
    "",
    "zVARNAME=zPHOT  # use zPHOT for redshift instead of default zHD",
    "varname_z=zPHOT # alternate key to define redshift variable",
    "varname_gamma=HOST_LOGMASS # default name of variable to fit gamma=HR step",
    "varname_gamma=HOST_LOGSFR  # use HOST_LOGSFR for HR step instead of LOGMASS",
    "uzsim=1                    # cheat and use true zCMB for redshift",

    "",
    "prescale_simdata=<preScale>  # pre scale for sim data",
    "prescale_simcc=<preScale>    # pre-scale only the simulated CC",
    "prescale_simIa=<preScale>    # pre-scale only the simulated Ia",
    "zrate_scale_file=<file>      # 2-col file with 'z scale' and scale<=1; applies to true SNIa in sims ",
    "",
    "iflag_duplicate=0   # 0=ignore, 1=abort, 2=merge with wgted avg",
    "",
    "NSPLITRAN=[NRAN] # number of independent sub-samples to run SALT2mu.",
    "                 # separate output is created for each sub-sample.",
    "JOBID_SPLITRAN=[JOBID] # do only this splitran job (in batch mode)",

    " - - - - -  biasCor options - - - - - ",
    "",
    "simfile_biascor=<name>           # sim fitres file to compute bias map",
    "simfile_biascor=name1,name2,etc  # idem with comma-sep list",
    "simfile_biascor=datafile         # use data as biascor; should be 1D and only for quick tests",
    "simfile_biascor=NONE             # optional command line override to disable biasCor",
    "",
    "opt_biascor=<option>    # grep MASK_BIASCOR  SALT2mu.c | grep define",
    "",
    "snrmin_sigint_biascor=60   # SNRMIN to compute siginit_biascor",
    "sigint_biascor=<sigint>    # set sigint_biascor instead of auto-compute",
    "",
    "prescale_biascor=<subset>,<prescale> ! select <subset> from <prescale>",
    "                                     ! <subset> can be 0,1,2 .. <prescale>-1",
    "",
    "fieldgroup_biascor='SHALLOW,MEDIUM,DEEP'     #  generic field names",
    "fieldgroup_biascor='C3+X3,X1+E1+S1,C2,X2+E2+S2+C2'  # DES; C3+X3 priority for field overlaps",
    "fieldgroup_biascor='WFD(zbin=.05),DDF(zbin=.10)'    # LSST; WFD priority for WFD+DDF overlap ",
    "fieldgroup_biascor='DDF(zbin=.10),WFD(zbin=.05)'    # LSST; DDF priority for WFD+DDF overlap ",
    "fieldgroup_biascor='DDF(zbin=.10),WFD(zbin=.05),|DDF+WFD|(zbin=.1)' # overlap has separate biasCor",
    "fieldgroup_biascor notes: ",
    "  - fieldgroup_biascor & fieldGroup_biascor keys both work",
    "  - each fieldgroup_biascor corresponds to IDSAMPLE value in output FITRES file",
    "  - to see fieldgroups in stdout; grep IDSAMPLE <stdout>",
    "",
    "surveygroup_biascor='CFA3+CSP,PS1MD'   # combine CFA3+CSP into one biasCor",
    "surveygroup_biascor='CFA3+CSP(zbin=.02),PS1MD' ",
    "surveygroup_biascor='CFA3+CSP(zbin=.02:cbin=.04:x1bin=.4),PS1MD' ",
    "surveygroup_biascor='CFA3+CSP(zbin=.02),SDSS(zbin=.04),PS1MD' ",
    "surveygroup_biascor and surveyGroup_biascor both work",
    "surveygroup_biascor_abortflag=1  # 0->allow survey(s) that are not in data",
    "min_per_cell_biascor=3   # min number of biasCor events per cell",
    "",
    "  # NOTE: if OPT_PHOTOZ column exists in the input FITRES tables, ",
    "  #       then each biasCor group  is automatically split into ",
    "  #       [GROUPNAME]-zSPEC and [GROUPNAME]-zPHOT groups. ",
    "  #       OPT_PHOTOZ is from &SNCLINP input SNTABLE_LIST='FITRES NOZPHOT'",
    "",
    " zspec_errmax_idsample=0.002  # defines zSpec subset in photometric sample",
    "    # IS_SPECZ = OPT_PHOTOZ==0 || zhelerr < zspec_errmax_idsample",
    "    # Thus if all events have OPT_PHOTOZ=2, BBC user input ",
    "    # zspec_errmax_idsample defines zSpec IDSAMPLE"
    "",
    "idsample_select=2+3              # fit only IDSAMPLE = 2 and 3",
    "idsample_select=2,3              # same as above",
    "surveylist_nobiascor='HST,LOWZ'  # no biasCor for these surveys",
    "interp_biascor_logmass=0         # turn OFF logmass interpolation",
    "",
    "ndump_nobiascor=20      # dump for first 20 data events with no biasCor",
    "dumpflag_nobiascor=20   # idem; legacy input variable ",
    "",
    "frac_warn_nobiascor=0.02 # print warning in output fitres file if nobiascor",
    "                         # cut-loss exceeds frac (for each IDSAMPLE)",
    "",
    "cidlist_debug_biascor  ! comma-sep list to dump biasCor info",
    "",
    " - - - - -  CC Prior options for BEAMS - - - - - ",
    "",
    "opt_ccprior=<opt>      # +1=default Gauss approx to PDF(DMU); +2=interp PDF(DMU); +4=update each fit-iter",
    "                       #  e.g., opt_ccprior=5 -> Gauss approx and update each fit-iter",
    "simfile_ccprior=name   # sim fitres file to compute CC prior and",
    "                       # flag to perform BEAMS-like fit",
    "simfile_ccprior=same   # --> use same file(s) as simfile_bias",
    "simfile_ccprior=name1,name2,etc  # comma-sep list",
    "simfile_ccprior=H11    # --> no sim; use CC MU-z function from Hlozek 2011",
    "BEWARE: CC prior does not work with 1D biasCor",
    "",
    "varname_pIa=name      # fitres column name containing pIa",
    "force_pIa=forced      # force fixed pIa value for every event",
    "force_pIa=perfect     # force pIa = 1/0 for true Ia/CC (sim only)",
    "",
    "#  Several optoins to force P(SNIa)=1 and P(CC)=0 for ",
    "#  spectroscopic-confirmed subset:",
    "",
    "type_list_probcc0=1,2,11   # e.g., force pIa=1 for types 1,2,11",
    "                           # (integer TYPE values in data header)",
    "idsurvey_list_probcc0=5,50,51,53  # force pIa=1 for these IDSURVEYs in $SNDATA_ROOT/SURVEY.DEF",
    "   or ",
    "idsurvey_list_probcc0=CSP,JRK07,KAIT,CFA3  # list by SURVEY names",
    "   or ",
    "idsurvey_list_probcc0=CSP,JRK07,51,53      # mix SURVEY names and IDSURVEYs ",
    "",
    "    Note: 'grep Force <stdout>'  to verify forcing pIa=1 ",
    "",
    "# to allow for missing data columns in some input FITRES data files, ",
    "# need to append -9 values in the FITRES output to avoid mis-aligned ",
    "# output columns. Default will append varname_pIa and anything with ",
    "# PROB_ prefix to allow for multiple classification probs in photometric ",
    "# sample, while these are missing in the spec-sample.",
    "append_varname_missing = 'PROB_*'        # default: wildcard for PROB_* ",
    "append_varname_missing = 'PROB_TEST'     # append only this one varname",
    "append_varname_missing = 'PROB_*,PIA_*'  #  wildcard for PROB_* or PIA_*",
    "",
    " - - - - -  Binning - - - - - ",
    "",
    "nzbin=20     # number of z bins to use (beware: some bins may be empty)",
    "nlogzbin=20  # number of log-spaced z bins",
    "zmin=0.01    # lower limit on redshift",
    "zmax=0.9     # upper limit on redshift",
    "",
    //    [constrained by nzbin,zmin,zmax.  Default powzbin=0 --> uniform bins]
    "powzbin=2.0     # binSize propto (1+z)^2 for all z-range (default=0).",
    "powzbin=2.0,0.4 # binSize propto (1+z)^2 for nzbin/2 and z<0.4,",
    "                #  then constant binsize for z>0.4.",
    "",
    "zbinuser=.01,0.012,0.1,0.2,0.3,0.4   # user-defined z-bins ",
    "",
    "min_per_zbin=1   # min number of SN in z-bin to keep z-bin (default=1)",
    "",
    "nzbin_ccprior=<number of redshift bins for CC prior>",
    "nsbin_ccprior=<number of stretch bins for CC prior>",
    "ncbin_ccprior=<number of colour bins for CC prior>",
    "",
    " - - - - -  Selection cuts - - - - - ",
    "",
    "x1min=-3.0     # lower limit on x1",
    "x1max=3.0      # upper limit on x1",
    "cmin=-0.3      # lower limit on color",
    "cmax=0.3       # upper limit on color",
    "",
    "logmass_min=-20      # min cut on logmass",
    "logmass_max=20       # max cut on logmass",
    "nbin_logmass=1       # number of logmass bins for BBC7D",
    "nbinc_mucovscale=3   # number of color bins for mucovscale ", 
    "",
    "sntype_select=120          # select type=120",
    "sntype_select=120,105,106  # select types 120,105,106",
    "sntype_select=120+105+106  # same as abvove",
    "",
    "idsurvey_select=10         # select IDSURVYE=10 (DES)",
    "idsurvey_select=10,150     # select IDSURVEY=10 and 150 (DES, FOUND)",
    "idsurvey_select=10+150     # same as abvove",
    "",
    "CUTWIN  <VARNAME>  <MIN> <MAX>  # see examples below",
    "CUTWIN  FITPROB  .01 1.0        # cut-window on FITPROB",
    "CUTWIN  SNRMAX3   8  999999     # cut-window on SNRMAX3",
    "CUTWIN(NOABORT)  SIM_x1  -2 2   # cut, but don't abort if missing SIM_x1",
    "CUTWIN(DATAONLY)    LOGMASS  5 12 # cut on data only (not on biasCor)",
    "CUTWIN(BIASCORONLY) LOGMASS  5 12 # cut on biasCor (not on data, nor CCprior)",
    "CUTWIN(CCPRIORONLY) LOGMASS  5 12 # cut on CCprior (not on data, nor biasCor)",
    "CUTWIN varname_pIa  0.9 1.0   # substitute argument of varname_pIa",
    "CUTWIN(FITWGT0) varname_pIa  0.9 1.0   ! MUERR->888 instead of cut",
    "CUTWIN NONE       #  command-line override to disable cuts",
    "                  #  exceptions applied for z, biasCor, sim-prescale, badcov",
    "                  #  e.g., useful with cid_select_file",
    "",
    "CUTWIN_IDSAMPLE(0,3,4)    zHD .01 .03  # apply cut only to IDSAMPLE 0,3 & 4",
    "CUTWIN_SURVEY(CFA3,CFA4)  zHD .01 .03  # apply cut only to CFA3 & CFA4 surveys",
    "",
    "cutwin_only       # apply cuts and skip fit",
    "",
    "PARSHIFT(DATAONLY)     zHD          1.0E-4   # shift all data zHD",  
    "PARSHIFT(DATAONLY)     HOST_LOGMASS 0.02     # shift all data LOGMASS",
    "PARSHIFT(BIASCORONLY)  VPEC         22       # shift all biasCor VPEC",
    "PARSHIFT               mB           1.0E-4   # shift mB in both DATA and BIASCOR",
    "# Beware that PARSHIFT in BBC is not the same as shifting parameter at LCFIT stage",
    "",
    "fieldlist=X1,X2   # select X1 and X2 fields",
    "fieldlist=X3      # select X3 field only",
    "fieldlist=X       # select any field with X in name",
    "",
    "# chi2max-outlier cut is applied before fit, using initial values. ",
    "# Beware that initial and final chi2 can differ, so allow slop in the cut.",
    "# Cut applied to -2log10(ProbIa_BEAMS+ProbCC_BEAMS); see Eq 6 of BBC paper.",
    "chi2max=16             # chi2max cut applied to all events",
    "chi2max(FITWGT0)=16    # no cut; instead set fit wgt=0 with large MUERR",
    "chi2max(DES,PS1)=12    # apply cut only to DES & PS1",
    "chi2max(CSP)=10        # apply cut to CSP only",
    "opt_chi2max=0          # default: do nothing; chi2max alone -> 1 (legacy)",
    "opt_chi2max=1          # legacy chi2max cut applied before fit",
    "opt_chi2max=2          # re-score chi2max cut once vs. converged fit, then",
    "                       # refit once (not with NSPLITRAN>1 or SUBPROCESS)",
    "opt_chi2max=3          # iterate membership to a fixed point; scoring MUERR^2",
    "                       # anchored at full-sample fit (spec samples; aborts",
    "                       # with CC prior or chi2max(FITWGT0))",
    "",
    "select_trueIa=1        # select only true SNIa, disable CC prior  (sim only)",
    "",
    " - - - - -  Output - - - - - ",
    "",
    "prefix=<prefix for output FITRES files>", 
    "",
    "cutmask_write=-1  # write all events (include those failing cuts)",
    "cutmask_write=0   # write only selected SN used in fit (default)",
    "cutmask_write=64  # include SNe that fail CUTWIN ",
    "",
    "write_yaml=1 -> write yaml info output for batch script",
    "write_csv=1  -> write M0DIF vs. z in csv format for CosmoMC input",
    "write_chi2grid=1 -> write chi2 vs. alpha and vs. beta (diagnostic)",
    "",
    "write_biascor=1 -> write CID IDSAMPLE IDSURVEY for bcor events passing cuts",
    "write_ccprior=1 -> write CID IDSAMPLE IDSURVEY for cc prior events passing cuts",
    "",
    " - - - - -  fit par initial values and float flags - - - - - ",
    "",
    "p1=alpha0        # initial value for alpha",
    "p2=beta0         # initial value for beta",
    "p3=alpha1        # alpha = alpha0 + z*alpha1 (default p3=0.0)",
    "p4=beta1         # beta  = beta0  + z*beta1  (default p4=0.0)",
    "p5=gamma0        # mag step across hostMass",
    "p6=gamma1        # z-dependence, gamma = gamma0 + z*gamma1 (default p6=0)",
    "p7=logmass_cen   # logmass split value",
    "p8=logmass_tau   # logmass width of transition between step",
    "p9=Omega_L       # Omega Lambda for muref",
    "p10=Omega_k      # Omega curvature for muref",
    "p11=w            # w_DE for muref",
    "p12=wa           # for w0waCDM model for muref",
    "muref_zpoly      # z-dependent polynom for muref (replace p9-p12)",
    "p13=scalePCC     # if u13=1 (scale P_CC in BEAMS-like chi2)",
    "p13=scalePIa     # if u13=2 (= A in Eq 4 of https://arxiv.org/abs/1111.5328)",
    "p14=sigint       # if using CC prior in BEAMS; WARNING-> DOES NOT WORK !!!",
    "p15=alphaHost    # dalpha/dlogMhost",
    "p16=betaHost     # dbeta/dlogMhost",
    "",
    "#     if simfile_biascor=H11, use params 17-22",
    "p17=H11mucc0     # Avg mures = mucc0 + mucc1*z + mucc2*z^2",
    "p18=H11mucc1  ",
    "p19=H11mucc2  ",
    "p20=H11sigcc0    # mures sig = sigcc0 + sigcc1*z + sigcc2*z^2",
    "p21=H11sigcc1  ",
    "p22=H11sigcc2  ",
    "",
    "u1=1    #  0,1 --> fix/float  parameter 1 (alpha)", 
    "u2=1    #  0,1 --> fix/float  parameter 2 (beta)",
    "u1=3    #      --> force 1 biasCor alpha bin with continuous distribution",
    "u2=3    #      --> force 1 biasCor beta  bin with continuous distribution",   
    " ... ",
    "u5=1    #  --> float gamma0",
    " ... ",    
    "u13=1   # 1 or 2 defines scalePCC above",
    " ... ",
    "u22=1   # 0,1 --> fix/float parameter 22",
    "sigmb=0.11         # initial guess for sigint",
    "",
    "uM0=0   # fix M0 params to INPUTS.mag0",
    "uM0=1   # float M0 in each z bin (default)",
    "uM0=2   # float M0 as knot with interpolation",
    "",
    "fixpar_all=1 # internally set all float logicals to false, even those set ",
    "             # true in input file. (i.e., force uM0=0, u1=0, u2=0, etc ...)",
    "             # This option turns BBC into a distance calculator.",
    "",
    " - - - - -  misc fit params and options - - - - - ",
    "",
    "minos=0          #  1 --> MINUIT minos errors (warning: very slow)",
    "minos2=0         #  1 --> use minos on repeat fit after crazy errors",    
    "fitflag_sigmb=1  #  find sigmB giving chi2(Ia)/N = 1 (or sig1fit=1)",
    "fitflag_sigmb=2  #  idem, with extra fit adding 2log(sigma)",
    "redchi2_tol=0.02 #  tolerance on chi2/dof-1",
    "",
    "sigint_fix=0.11           # fix sigint=0.11 for all data",
    "sigint_fix=0.11,0.09,0.08 # comma-sep list of sigint_fix for each IDSAMPLE",
    "",
    "sigint_step1=0.01  # size of first sigint step to measure chi2/sigint slope",
    "dchi2red_dsigint   # user-input slope instead of auto-compute (for speed)",
    "",
    " - - - - -  blinding params - - - - - ",
    "",
    "blindflag=0  # turn off blinding",
    "blindflag=1  # add cos(10*z)  to MUDIF(z)",
    "blindflag=2  # DEFAULT: apply random shift to ref OL,w0 (for data only)",
    "blindflag=66 # 2+64: apply blindflag=2 option to sim & real data",
    "",
    "#  With default blindflag=2, user can set blinding parameters with",
    "blindpar9=0.1,4522   #  OL -> OL + 0.1*cos(4522) ",
    "blindpar11=0.1,207   #  w  ->  w + 0.1*cos(207) ",
    "#     [defaults are 0.06,23434 for OL and 0.2,8432 for w]",
    "",
    "# - - - - - scatter and pec-velocity options - - - - - ",
    "",
    "zpecerr=0  # error on vpec/c, to REPLACE original vpec/c, not add.",
    "vpecerr=0  # error on vpec (km/sec), ",
    "           #  [replaces orig vpec (zpecerr=vpecerr/c)]",
    "#   if zpecerr==0 --> compute zpecerr from biasCor RMS(SIM_VPEC)",
    "",
    "zwin_vpec_check=0.01,0.05 # compute RMS(HR) for 0.01<z<0.05 using zHD and",
    "                          # again with vpec sign-flip; abort if sign-flip", 
    "                          # RMS(HR) is smaller than with nominal vpec.",
    "zwin_vpec_check=0,0 # disable check on sign-flip.",
    "",
    "lensing_zpar=0.055  # add  z*lensing_zpar to sigma_int",
    "",
    "# - - - - - SUBPROCESS options (for population fitter)  - - - - - ",
    "",
    "nthread=<n>                  # use pthread for multiple cores on same node",
    "SALT2mu.exe SUBPROCESS_HELP  # SUBPROCESS help menu",
    "",
    "",
    "# - - - - - catenate FITRES files with different columns - - - - - - ",
    "# In this example, columns missing in any FITRES file are discarded",
    "# except for PROB*; missing PROB* columns are appended with -9",
    "SALT2mu.exe cat_only  \\",
    "            datafile=<commaSepList> \\",
    "            append_varname_missing='PROB*'  \\ ",
    "            catfile_out=<cat_file_out>  ",
    "",
    "  or python utility",
    "      sntable_cat.py -h  # uses SALT2mu.exe ",
    "",
    "# - - - - - debug options  - - - - - ",
    "",
    "snid_mucovdump=5944   # after each fit iteration, full muCOV dump",
    "debug_mucovscale=44   # print info for j1d=44 (mucovscale cell), and also",
    "                      # write biasCor-fitres file with mucovScale info",
    "check_duplicates_biascor=1  # check SIM_z + SIM_c biasCor duplicates, allowing different SNID",
    "",
    "# restore_bug options:",
    "restore_bug_muzerr=1        # ignore vpec err in biasCor",
    "restore_bug_zmax_biascor=1  # no extra redshift range for biasCor-interp",
    "restore_bug_sigint0         # restore bug calling recalc_datacov when sigint=0 (Feb 2022)",       
    "restore_bug2_mucovadd=1     # use wrong sigint for covadd",
    "restore_bug_mumodel_zhel=1  # restore 1+zHD approx in mumodel calc (instead of 1+zhel)",
    "dustflag_keep_sim_alpha=1   # BS21 dust flag: keep per-event SIM_ALPHA (still force SIM_BETA=p2)",
    "restore_des5yr=1            # restore DES-SN5YR bug in which CC prior events are not bias-corrected.",
    "restore_sn_unite=1          # restore SN_UNITE with sigma_scat(STD) instead of using MAD.",
    "restore_bug_ccprior=1       # restore CC prior bug in #1839",
    0
  } ;


  int i;
  // ----------- BEGIN ------------                                            
  for (i = 0; help[i] != 0; i++)
    { printf ("%s\n", help[i]); }


  bool WAIT_TO_EXIT = false;

  if ( WAIT_TO_EXIT ) {
    printf("\n Hit any key to exit: ");
    getchar();
  }

  return;

} // end print_SALT2mu_HELP



#ifdef USE_SUBPROCESS

// =======================================================
//  SUBPROCESS functions to use SALT2mu as 
//  function to return chi2-info for higher-level
//  MCMC fitter for SN population parameters.
// =======================================================


void SUBPROCESS_MALLOC_INPUTS(int opt) {
  // malloc SUBPROCESS.INPUT_xxx arrays; called just before reading
  // SUBPROCESS_FILES argument
  int i;
  int debug_malloc = INPUTS.debug_malloc ;
  char fnam[] = "SUBPROCESS_MALLOC_INPUTS" ;

  
  print_debug_malloc(opt*debug_malloc,fnam);

  if ( opt > 0 ) {
    SUBPROCESS.INPUT_FILES = 
      (char*) malloc( MXCHAR_FILENAME*3*sizeof(char) );
    
    SUBPROCESS.INPUT_CID_REWGT_DUMP =
      (char*) malloc( 2*MXCHAR_VARNAME*MXVAR_GENPDF*sizeof(char) );

    SUBPROCESS.INPUT_VARNAMES_GENPDF_STRING = 
      (char*) malloc( 2*MXCHAR_VARNAME*MXVAR_GENPDF*sizeof(char) );

    SUBPROCESS.INPUT_SIMREF_FILE =
      (char*) malloc( MXCHAR_FILENAME*sizeof(char) );

    SUBPROCESS.N_OUTPUT_TABLE = 0 ;
    SUBPROCESS.INPUT_OUTPUT_TABLE =  (char**) malloc( 10*sizeof(char*) );
    for(i=0; i < 10; i++ ) {
      SUBPROCESS.INPUT_OUTPUT_TABLE[i] =  (char*) malloc( 100*sizeof(char) );
      SUBPROCESS.INPUT_OUTPUT_TABLE[i][0] =  0;
    }
    
    SUBPROCESS.INPUT_FILES[0]          = 0;
    SUBPROCESS.INPUT_CID_REWGT_DUMP[0] = 0 ;
    SUBPROCESS.INPUT_VARNAMES_GENPDF_STRING[0] = 0;
    SUBPROCESS.INPUT_SIMREF_FILE[0] = 0;
  }
  else {

  }

  return ;
} // end SUBPROCESS_MALLOC_INPUTS


void SUBPROCESS_MALLOC_OUTPUT_TABLE(int OPT, int ITABLE, int NBINTOT) {

  // Created Feb 26 2026
  //
  // Inputs:
  //   OPT:  > 0 -> malloc; <0 -> free
  //   ITABLE : table number
  //   NBINTOT : size of malloc

  int NVAR = SUBPROCESS.OUTPUT_TABLE[ITABLE].NVAR ;
  int MEMI  = NBINTOT * sizeof(int);
  int MEMD  = NBINTOT * sizeof(double);
  int MEMDD = NBINTOT * sizeof(double*);
  int ivar, i ;
  char fnam[] = "SUBPROCESS_MALLOC_OUTPUT_TABLE" ;

  // ----------- BEGIN -----------

  // allocate NBINTOT memory for each variable/dimension

  print_debug_malloc(OPT* INPUTS.debug_malloc,fnam);

  if ( OPT > 0 ) {
    for(ivar=0; ivar < NVAR; ivar++ ) {
      SUBPROCESS.OUTPUT_TABLE[ITABLE].INDEX_BININFO[ivar] = (int*)malloc(MEMI);
      for(i=0; i < NBINTOT; i++ )  
	{ SUBPROCESS.OUTPUT_TABLE[ITABLE].INDEX_BININFO[ivar][i] = -9 ; }
    }

    SUBPROCESS.OUTPUT_TABLE[ITABLE].NEVT          = (int   *)malloc(MEMI);
    SUBPROCESS.OUTPUT_TABLE[ITABLE].MURES_SQSUM   = (double*)malloc(MEMD);
    SUBPROCESS.OUTPUT_TABLE[ITABLE].MURES_SUM     = (double*)malloc(MEMD);
    SUBPROCESS.OUTPUT_TABLE[ITABLE].MURES_SUM_WGT = (double*)malloc(MEMD);
    SUBPROCESS.OUTPUT_TABLE[ITABLE].SUM_WGT       = (double*)malloc(MEMD);
    SUBPROCESS.OUTPUT_TABLE[ITABLE].MURES_STD        = (double*)malloc(MEMD);
    SUBPROCESS.OUTPUT_TABLE[ITABLE].MURES_STD_ROBUST = (double*)malloc(MEMD);
    SUBPROCESS.OUTPUT_TABLE[ITABLE].MURES_LIST       = (double**)malloc(MEMDD);
  }
  else {
    for(ivar=0; ivar < NVAR; ivar++ ) 
      { free(SUBPROCESS.OUTPUT_TABLE[ITABLE].INDEX_BININFO[ivar]); }
    free(SUBPROCESS.OUTPUT_TABLE[ITABLE].NEVT) ;
    free(SUBPROCESS.OUTPUT_TABLE[ITABLE].MURES_SQSUM);
    free(SUBPROCESS.OUTPUT_TABLE[ITABLE].MURES_SUM);
    free(SUBPROCESS.OUTPUT_TABLE[ITABLE].MURES_SUM_WGT);
    free(SUBPROCESS.OUTPUT_TABLE[ITABLE].SUM_WGT );
    free(SUBPROCESS.OUTPUT_TABLE[ITABLE].MURES_STD);
    free(SUBPROCESS.OUTPUT_TABLE[ITABLE].MURES_STD_ROBUST);
    free(SUBPROCESS.OUTPUT_TABLE[ITABLE].MURES_LIST);
  }


  return;

} // end SUBPROCESS_MALLOC_OUTPUT_TABLE

// ==================================
void  SUBPROCESS_HELP(void) {

  printf("\n");
  printf("\t   ********** SUBPROCESS HELP MENU ********** \n");
  printf("\n");
  printf("First argument is name of SALT2mu input file.\n"
	 "\n"
	 "SUBPROCESS_FILES=inpFile,outFile,stdoutFile \n"
	 "\t inpFile = name of file with input GENPDF maps (to read)\n"
	 "\t outFile = name of file with SALT2mu output (to write)\n"
	 "\t stdoutFile = name of log file containint stdout from SALT2mu\n"
	 "\n"
	 "SUBPROCESS_VARNAMES_GENPDF="
	 "<comma sep list of FITRES columns used for PDF maps>\n"
	 "\t e.g., SIM_x1,HOST_LOGMASS,SIM_c,SIM_RV,HOST_LOGMASS \n"
	 "\t Duplicate column names ok; they are internally handled.\n"
	 "\n"
	 "SUBPROCESS_OUTPUT_TABLE="
	 "<multiD output table: NBIN,min,max per dimension>\n"
	 "\t e.g., 'c(12,-0.3:0.3)*HOST_LOGMASS(2,0:20)'\n"
	 "\n"
	 "SUBPROCESS_CID_REWGT_DUMP=1,2,4,8654,9874    (optional) \n"
	 "\t list of CIDs to dump reweight info at each iteration.\n"
	 "\t CID < 10 -> isn index (e.g. CID=2 -> dump 2nd event)\n"
	 "\t CID > 10 -> dump this exact CID\n"
	 "\n" 
	 "Example of full SUBPROCESS command:\n"
	 "SALT2mu.exe SALT2mu_SIMDATA.input \\\n"
	 "   SUBPROCESS_FILES="
	 "SUBPROC_MAPS.DAT,SUBPROC_OUT.DAT,SUBPROC_LOG.STDOUT \\\n"
	 "   SUBPROCESS_VARNAMES_GENPDF="
	 "SIM_x1,HOST_LOGMASS,SIM_c,SIM_RV,HOST_LOGMASS \\\n"
	 "   SUBPROCESS_OUTPUT_TABLE="
	 "'c(12,-0.3:0.3)*RV(4,1:5)*HOST_LOGMASS(2,0:20)' \\\n"
	 "   SUBPROCESS_SNID_REWGT_DUMP=1,2,5177316\n"
	 );
	
  exit(0);
} // end SUBPROCESS_HELP

// ==================================
void  SUBPROCESS_INIT(void) {

  // Created July 2020
  // Parse SUBPROCESS.INPUT_FILES to get file names for:
  //   input PDF map file (written by python driver)
  //   output info        (passed from SALT2mu to python driver)
  //   log file           (std out created by SALT2mu)
  // These files communicate with python program.

  int NSN_DATA   = INFO_DATA.TABLEVAR.NSN_ALL ;
  int  MEMC      =  MXCHAR_FILENAME * sizeof(char) ;
  int debug_malloc = INPUTS.debug_malloc ;
  int  NSPLIT, itable ;
  char *tmpFiles[3];
  char fnam[] = "SUBPROCESS_INIT" ;

  // ------------- BEGIN ----------

  if ( !SUBPROCESS.USE ) { return; }

  printf("\n\n%s  Begin %s\n", KEYNAME_SUBPROCESS_STDOUT, fnam );

  print_debug_malloc(+1*debug_malloc,fnam);

  // break comma-sep FILES into INPFILE and OUTFILE
  SUBPROCESS.INPFILE     = (char*) malloc(MEMC);
  SUBPROCESS.OUTFILE     = (char*) malloc(MEMC);
  SUBPROCESS.STDOUT_FILE = (char*) malloc(MEMC);
  tmpFiles[0]   = SUBPROCESS.INPFILE ;
  tmpFiles[1]   = SUBPROCESS.OUTFILE ;
  tmpFiles[2]   = SUBPROCESS.STDOUT_FILE ;
  splitString(SUBPROCESS.INPUT_FILES, ",", fnam, 3, &NSPLIT, tmpFiles);
  
  // open INPFILE in read mode, but only for sim data.
  // skip for real data since there is nothing to rewgt.
  if ( !ISDATA_REAL ) {
    SUBPROCESS.FP_INP = fopen(SUBPROCESS.INPFILE, "rt");
    if ( !SUBPROCESS.FP_INP ) {
      sprintf(c1err,"Could not open input GENPDF file to read:" );
      sprintf(c2err," '%s' ", SUBPROCESS.INPFILE);
      SUBPROCESS_REMIND_STDOUT();
      errlog(stdout, SEV_FATAL, fnam, c1err, c2err); 
    }
    else {
      printf("%s  Opened input  file (GENPDF map): %s\n", 
	     KEYNAME_SUBPROCESS_STDOUT, SUBPROCESS.INPFILE );
      fflush(stdout);
    }
  }

  // open OUTFILE in write mode
  SUBPROCESS.FP_OUT = fopen(SUBPROCESS.OUTFILE, "wt");
  if ( !SUBPROCESS.FP_OUT ) {
    sprintf(c1err,"Could not open output file to write:" );
    sprintf(c2err," '%s' ", SUBPROCESS.OUTFILE) ;
    SUBPROCESS_REMIND_STDOUT();
    errlog(stdout, SEV_FATAL, fnam, c1err, c2err);
  }
  else {
    printf("%s  Opened output file (fit info): %s\n", 
	   KEYNAME_SUBPROCESS_STDOUT, SUBPROCESS.OUTFILE );
    fflush(stdout);
  }

  // open SALT2mu-LOGFILE in write mode
  FP_STDOUT = fopen(SUBPROCESS.STDOUT_FILE, "wt");
  if ( !FP_STDOUT ) {
    sprintf(c1err,"Could not open STDOUT file to write:" );
    sprintf(c2err," '%s' ", SUBPROCESS.STDOUT_FILE) ;
    SUBPROCESS_REMIND_STDOUT();
    errlog(stdout, SEV_FATAL, fnam, c1err, c2err);
  }
  else {
    fprintf(stdout, "%s  Opened STDOUT file (stdout): %s\n", 
	   KEYNAME_SUBPROCESS_STDOUT, SUBPROCESS.STDOUT_FILE );
    fflush(stdout);
  }

  // prepare optional dumps
  SUBPROCESS_INIT_DUMP();

  printf("\n");

  for(itable=0; itable < SUBPROCESS.N_OUTPUT_TABLE; itable++ )
    { SUBPROCESS_OUT_TABLE_PREP(itable) ; }
    // debugexit(fnam);
  
  // prep flat random for each event
  SUBPROCESS_INIT_RANFLAT(-1);

  // malloc logicals to keep/reject based on random re-wgt
  SUBPROCESS.KEEP_AFTER_REWGT = (bool*) malloc( NSN_DATA* sizeof(bool) );

  if ( !ISDATA_REAL ) { 
    SUBPROCESS_STORE_EBV(); 
    SUBPROCESS_READ_SIMREF_INPUTS();
  } 

  printf("%s  Finished %s\n", KEYNAME_SUBPROCESS_STDOUT, fnam );
  fflush(stdout);

  //  debugexit(fnam);
  return ;

} // end SUBPROCESS_INIT


// ==========================================================
void SUBPROCESS_READPREP_TABLEVAR(int IFILE, int ISTART, int LEN, 
				  TABLEVAR_DEF *TABLEVAR) {

  // Jul 2020
  // Called during read_data() [before SUBPROCESS_INIT] to 
  // read GENPDF varnames from FITRES file. This function
  //  + parses command-line input SUBPROCESS_VARNAMES_GENPDF to get list
  //    of GENPDF varNames and load SUBPROCESS.VARNAMES_GENPDF[ivar].
  //  + malloc arrays for GENPDF VARNAMES
  //  + call SNTABLE_READPREP_VARDEF to prep table read.
  // 
  // GENPDF varnames are read & stored here regardless of whether
  // they have already been read for SALT2mu fit. Reading is done
  // only for sim-data, so doesn't take much extra memory if a few
  // duplicate colummns are read.
  //
  // Apr 18 2022: set better abort trap for NVAR_ALL
  // Jan 8 2023: bugfix: call malloc_TABLEVAR_HOST() only for IFILE==0

  int  EVENT_TYPE       = TABLEVAR->EVENT_TYPE ;
  char *VARNAMES_STRING = SUBPROCESS.INPUT_VARNAMES_GENPDF_STRING ; 
  int  LEN_MALLOC       = TABLEVAR->LEN_MALLOC ;
  int  debug_malloc     = INPUTS.debug_malloc ;
  int  MEMF             = LEN_MALLOC*sizeof(float) ;
  int  N_TABLE          = SUBPROCESS.N_OUTPUT_TABLE ;
  
  char *ptrVarAll[MXVAR_GENPDF], *varName, varCast[60] ;
  char *VARLIST_READ = (char*) malloc(100*sizeof(char));
  char VARNAME[60], *OUTPUT_TABLE;
  int  VBOSE  = 3;         // print each var; abort on missing var
  int  ivar, ivar2, IVAR_TABLE, NVAR_GENPDF, NVAR_ALL, i, itab, MEM=0 ;
  bool SKIP, MATCH ;
  char fnam[] = "SUBPROCESS_READPREP_TABLEVAR" ;

  // ---------- BEGIN -----------

  // start by adding optional HOST_XXX TABLEVAR columns for both data and sim.
  // logmass is already read by default, so ignore logmass here.
#define  NVAR_HOST 3
  char VARNAMES_HOST[NVAR_HOST][40] = 
    { VARNAME_LOGSFR, VARNAME_LOGsSFR, VARNAME_COLOR } ;

  for(i=0; i < NVAR_HOST; i++ ) {
    sprintf(VARNAME,"%.40s", VARNAMES_HOST[i] );
    MATCH = false;

    // check if VARNAME appears in any output table
    for(itab=0; itab < N_TABLE; itab++ ) {
      OUTPUT_TABLE = SUBPROCESS.INPUT_OUTPUT_TABLE[itab];
      if ( strstr(OUTPUT_TABLE,VARNAME) != NULL )  { MATCH = true; }
    }

    // if varname appears, read it
    if ( MATCH ) {
      if ( IFILE == 0 ) { 
	MEM = malloc_TABLEVAR_HOST(LEN_MALLOC,TABLEVAR,VARNAME); 
	(void)MEM;
      }

      ivar = SNTABLE_READPREP_HOST(VARNAME, ISTART, LEN, TABLEVAR);
      if ( ivar < 0 ) {
	sprintf(c1err,"Output table includes VARNAME=%s", VARNAME);
	sprintf(c2err,"but %s is not in %s FITRES file", 
		VARNAME, STRING_EVENT_TYPE[EVENT_TYPE] );
	SUBPROCESS_REMIND_STDOUT();
	errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
      }
    } // end MATCH

  } // end ivar loop over HOST_xxx columns

  if ( TABLEVAR->IS_DATA ) { return; } // return on REAL data


  // - - - - - - - - - 
  // Below is for SIM data only
  if ( EVENT_TYPE != EVENT_TYPE_DATA ) { return; }

  SUBPROCESS.NVAR_GENPDF =  0;
  SUBPROCESS.IVAR_EBV    = -9;
  if ( strlen(VARNAMES_STRING) == 0 ) { return; }

  if ( ISDATA_REAL ) {
    sprintf(c1err,"Woah! Cannot process real data here.");
    sprintf(c2err,"Only SIM data allowed here.");
    SUBPROCESS_REMIND_STDOUT();
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }

  fprintf(FP_STDOUT, "%s: \n", fnam); fflush(FP_STDOUT);

  print_debug_malloc(+1*debug_malloc,fnam);
  for(ivar=0; ivar < MXVAR_GENPDF; ivar++ ) 
    { ptrVarAll[ivar] = (char*)malloc(MXCHAR_VARNAME*sizeof(char) ); }

  splitString(VARNAMES_STRING, COMMA, fnam, MXVAR_GENPDF,    // inputs
	      &NVAR_ALL, ptrVarAll );                  // outputs

  // - - - -- 
  // if SIM_EBV is on list, add AV and RV. Don't worry about
  //  duplicates since duplicates are checked below.
  int ivar_ebv_tmp    = -9 ;
  SUBPROCESS.IVAR_EBV = -9 ;
  for(ivar=0; ivar < NVAR_ALL; ivar++ ) {
    varName = ptrVarAll[ivar] ; 
    if ( strcmp(varName,VARNAME_SIM_EBV) == 0 ) {
      ivar_ebv_tmp = ivar;
    }
  }

  if ( ivar_ebv_tmp >= 0 ) {
    int NVAR_ADD = 2;
    if ( NVAR_ALL > MXVAR_GENPDF-NVAR_ADD ) {

      print_preAbort_banner(fnam);
      for(ivar=0; ivar < NVAR_ALL; ivar++ ) {
	printf("\t Host var[%2d] = %s\n", ivar, ptrVarAll[ivar]);
	fflush(stdout);
      }
      sprintf(c1err,"Cannot add %s and %s because", 
	      VARNAME_SIM_AV, VARNAME_SIM_RV);
      sprintf(c2err,"NVAR_ALL+%d=%d and MXVAR_GENPDF=%d",
	      NVAR_ADD, NVAR_ALL+NVAR_ADD, MXVAR_GENPDF);
      SUBPROCESS_REMIND_STDOUT();
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);      
    }
    sprintf(ptrVarAll[NVAR_ALL], "%s", VARNAME_SIM_AV); NVAR_ALL++ ;
    sprintf(ptrVarAll[NVAR_ALL], "%s", VARNAME_SIM_RV); NVAR_ALL++ ;
  }
  

  // Store each FITRES column used by GENPDF maps.
  // Don't bother checking if already read for SALT2mu, but avoid
  // reading duplicates passed by SUBPROCESS_VARNAMES_GENPDF arg.
  // NVAR_ALL is number of ALL variables in SUBPROCESS_VARNAMES_GENPDF;
  // NVAR_GENPDF is number of unique variables after removing
  // duplicates.

  NVAR_GENPDF = VARLIST_READ[0] = 0 ;
  for(ivar=0; ivar < NVAR_ALL; ivar++ ) {
    varName = ptrVarAll[ivar] ;

    sprintf(varCast, "%s:F", varName);
    
    // skip  if duplicate
    SKIP = false;
    if ( ivar > 0 ) {
      for(ivar2=0; ivar2 < ivar; ivar2++ ) {
	if (strcmp(varName,ptrVarAll[ivar2])== 0 ) { SKIP = true; }
      }
    }
    if ( SKIP ) { continue; }

    // malloc on IFILE==0
    if ( IFILE == 0 ) {
      SUBPROCESS.TABLEVAR[NVAR_GENPDF] = (float*)malloc(MEMF); 
      sprintf(SUBPROCESS.VARNAMES_GENPDF[NVAR_GENPDF],"%s", varName);
      catVarList_with_comma(VARLIST_READ,varName);
    }
    
    if ( ivar_ebv_tmp == ivar )   
      { SUBPROCESS.IVAR_EBV = NVAR_GENPDF;  NVAR_GENPDF++; continue; }

    IVAR_TABLE = 
      SNTABLE_READPREP_VARDEF(varCast, 
			      &SUBPROCESS.TABLEVAR[NVAR_GENPDF][ISTART],
			      LEN, VBOSE );   
    (void)IVAR_TABLE ;

    NVAR_GENPDF++ ;
  }

  SUBPROCESS.NVAR_GENPDF = NVAR_GENPDF;
  
  // summary for IFILE==0
  if ( IFILE == 0 ) {
    printf("%s loaded %s\n", KEYNAME_SUBPROCESS_STDOUT, VARLIST_READ );
    fflush(stdout);
  }

  return;

} // end SUBPROCESS_READPREP_TABLEVAR

// ========================================
void  SUBPROCESS_INIT_RANFLAT(int iter) {

  // iter < 0 means we need to init malloc before fitting
  // iter > 0 is during fit
  // Init fixed random number [0-1] for each event;
  // used later to select weighted sub-sample of sim-data.

  int NSN = INFO_DATA.TABLEVAR.NSN_ALL ;
  int MEMF = NSN * sizeof(float) ;
  int debug_malloc = INPUTS.debug_malloc ;
  int isn ;
  int OPTMASK = SUBPROCESS.INPUT_OPTMASK ; 
  bool INITSTEP = (iter < 0); 
  double r1, r2;
  char fnam[] = "SUBPROCESS_INIT_RANFLAT" ;

  // ------------ BEGIN -------------

  if (INITSTEP) {
    printf("%s  init randoms with ISEED=%d (ITER = %d)\n",
	   KEYNAME_SUBPROCESS_STDOUT, SUBPROCESS.INPUT_ISEED, iter );

    init_random_seed(SUBPROCESS.INPUT_ISEED,1);

    print_debug_malloc(+1*debug_malloc,fnam);
    SUBPROCESS.RANFLAT_REWGT    = (float*) malloc ( MEMF );
    SUBPROCESS.RANFLAT_PRESCALE = (float*) malloc ( MEMF );

  }

  bool DORAN = (INITSTEP || (OPTMASK & SUBPROCESS_OPTMASK_RANSEED) > 0) ;
  if (!DORAN) { return; } 

  for(isn=0; isn < NSN; isn++ ) {
    r1 = unix_getRan_Flat1(1);
    r2 = unix_getRan_Flat1(1);

    SUBPROCESS.RANFLAT_REWGT[isn]    = (float)r1; 
    SUBPROCESS.RANFLAT_PRESCALE[isn] = (float)r2; 
    if ( isn < 4 )   { 
      printf("%s\t RANFLAT[%d] = %8.5f %8.5f\n", 
	     KEYNAME_SUBPROCESS_STDOUT,isn, r1, r2); 
    }
  }

  return ;

} // end  SUBPROCESS_INIT_RANFLAT

// =======================================
void SUBPROCESS_READ_SIMREF_INPUTS(void) { 

  // read reference sim-inputs to get bounding function
  // for population parameters.
  //
  // Jan 20 2022: increase size of ptr_ITEMLIST to avoid memory corruption

  char *input_simref_file             = SUBPROCESS.INPUT_SIMREF_FILE ;
  GENGAUSS_ASYM_DEF *GENGAUSS_SALT2x1 = &SUBPROCESS.GENGAUSS_SALT2x1;
  GENGAUSS_ASYM_DEF *GENGAUSS_SALT2c  = &SUBPROCESS.GENGAUSS_SALT2c;
  GENGAUSS_ASYM_DEF *GENGAUSS_RV      = &SUBPROCESS.GENGAUSS_RV;
  GEN_EXP_HALFGAUSS_DEF *EXP_EBV      = &SUBPROCESS.EXP_HALFGAUSS_EBV ; 
  GENGAUSS_ASYM_DEF *GENGAUSS_SALT2BETA  = &SUBPROCESS.GENGAUSS_SALT2BETA;
  GENGAUSS_ASYM_DEF *GENGAUSS_SALT2ALPHA  = &SUBPROCESS.GENGAUSS_SALT2ALPHA;

  FILE *finp ; 
  int GZIPFLAG, NITEM, i, NWORD ;  (void)NWORD;
  bool is_salt2, is_rv, is_ebv ; 
  char c_get[MXCHAR_FILENAME], **ptr_ITEMLIST;
  char LINE[MXPATHLEN], TMPLINE[2*MXPATHLEN+10], *fg ; 
  char varlist[80] = "";
  char fnam[] = "SUBPROCESS_READ_SIMREF_INPUTS" ; 

  // ---------- BEGIN -------------

  // init optional profiles for SIMREF bounding function
  init_GENGAUSS_ASYM(GENGAUSS_SALT2c,  0.0 );
  init_GENGAUSS_ASYM(GENGAUSS_SALT2x1, 0.0 );
  init_GENGAUSS_ASYM(GENGAUSS_RV,      0.0 );
  init_GEN_EXP_HALFGAUSS(EXP_EBV, 0.0) ;
  init_GENGAUSS_ASYM(GENGAUSS_SALT2BETA, 0.0);
  init_GENGAUSS_ASYM(GENGAUSS_SALT2ALPHA, 0.0);

  if (IGNOREFILE(input_simref_file)) {
    SUBPROCESS.ISFLAT_SIM = true ;
    return ;
  } 

  print_banner(fnam);

  SUBPROCESS.ISFLAT_SIM = false ; 

  finp  = open_TEXTgz(input_simref_file, "rt", 0, &GZIPFLAG, fnam );
  if (!finp) {
    SUBPROCESS_REMIND_STDOUT();
    sprintf(c1err,"Could not open input simref file:");
    sprintf(c2err,"%s", input_simref_file);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }
  else {
    printf("\t Read bounding functions from SIMREF input file:\n"
	    "\t %s\n", input_simref_file );
    fflush(stdout);
  }

  ptr_ITEMLIST = (char**)malloc( 30*sizeof(char*));
  for(i=0; i<30; i++) 
    { ptr_ITEMLIST[i] = (char*)malloc(MXPATHLEN*sizeof(char)); }


  while (fscanf(finp, "%s", c_get) != EOF ) {
    is_salt2   = ( strstr(c_get,"SALT2")  != NULL ) ; 
    is_rv      = ( strstr(c_get,"RV")      != NULL ) ;
    is_ebv     = ( strstr(c_get,"EBV")     != NULL ) ;

    // will need to add EBV later
    if ( is_salt2 || is_rv || is_ebv ) {  // SALT2 or RV is in c_get

      fg = fgets(LINE,MXPATHLEN,finp);  (void)fg;
      sprintf(TMPLINE,"%s %s", c_get, LINE);
      splitString(TMPLINE, " ", fnam, MXPATHLEN,          // inputs
                  &NITEM, ptr_ITEMLIST );      // outputs

      if ( is_salt2 ) {
	NWORD = parse_input_GENGAUSS("SALT2c", ptr_ITEMLIST, KEYSOURCE_FILE,
				     GENGAUSS_SALT2c);
	NWORD = parse_input_GENGAUSS("SALT2x1", ptr_ITEMLIST, KEYSOURCE_FILE,
				     GENGAUSS_SALT2x1);
        NWORD = parse_input_GENGAUSS("SALT2BETA", ptr_ITEMLIST, KEYSOURCE_FILE,
                                     GENGAUSS_SALT2BETA);
        NWORD = parse_input_GENGAUSS("SALT2ALPHA", ptr_ITEMLIST, KEYSOURCE_FILE,
                                     GENGAUSS_SALT2ALPHA);
      }

      if ( is_rv ) {
	NWORD = parse_input_GENGAUSS("RV", ptr_ITEMLIST, KEYSOURCE_FILE,
				     GENGAUSS_RV);
      }

      if ( is_ebv ) {
	NWORD = parse_input_EXP_HALFGAUSS("EBV", ptr_ITEMLIST, KEYSOURCE_FILE,
					  EXP_EBV);
        NWORD = parse_input_EXP_HALFGAUSS("EBV_HOST", ptr_ITEMLIST, KEYSOURCE_FILE,
                                          EXP_EBV);

      }

    } // end if is_xxx 
  } // end while

  fclose(finp) ; 

  if ( GENGAUSS_SALT2x1->USE    ) { catVarList_with_comma(varlist,"SALT2x1"); }
  if ( GENGAUSS_SALT2c->USE     ) { catVarList_with_comma(varlist,"SALT2c");  }
  if ( GENGAUSS_RV->USE         ) { catVarList_with_comma(varlist,"RV");      }
  if ( EXP_EBV->USE             ) { catVarList_with_comma(varlist,"EBV") ;    }
  if ( GENGAUSS_SALT2BETA->USE  ) { catVarList_with_comma(varlist,"SALT2BETA"); }
  if ( GENGAUSS_SALT2ALPHA->USE ) { catVarList_with_comma(varlist,"SALT2ALPHA"); }

  printf("\t Stored bounding functions for '%s' \n", varlist);
  fflush(stdout);

  int LDMP = 0;
  if ( LDMP ) {
    dump_GENGAUSS_ASYM(GENGAUSS_SALT2c);
    dump_GENGAUSS_ASYM(GENGAUSS_SALT2x1);
    dump_GENGAUSS_ASYM(GENGAUSS_RV);
    // xxx maybe will need EBV dump
    dump_GENGAUSS_ASYM(GENGAUSS_SALT2BETA);
    dump_GENGAUSS_ASYM(GENGAUSS_SALT2ALPHA);
  }

  //debugexit(fnam) ; 
  return ; 

} //END SUBPROCESS_READ_SIMREF_INPUTS


// ========================================
void SUBPROCESS_STORE_EBV(void) {

  // Jun 2021
  // if SIM_EBV is requested in SUBPROCESS_VARNAMES_GENPDF,
  // compute EBV array as if it were in the FITRES file.

  int NVAR_GENPDF = SUBPROCESS.NVAR_GENPDF ;
  int IVAR_EBV    = SUBPROCESS.IVAR_EBV ;
  int NSN         = INFO_DATA.TABLEVAR.NSN_ALL ;
  int isn ;
  char  *varName ;
  float AV, RV;
  char fnam[] = "SUBPROCESS_STORE_EBV" ;

  // ---------- BEGIN -----------

  if ( IVAR_EBV < 0 ) { return; }

  printf("%s: compute EBV columm\n", KEYNAME_SUBPROCESS_STDOUT);

  // find AV & RV
  int ivar, ivar_av=-9, ivar_rv=-9;
  for(ivar=0; ivar < NVAR_GENPDF; ivar++ ) {
    varName = SUBPROCESS.VARNAMES_GENPDF[ivar] ;
    if ( strcmp(varName,VARNAME_SIM_AV) == 0 ) { ivar_av = ivar; }
    if ( strcmp(varName,VARNAME_SIM_RV) == 0 ) { ivar_rv = ivar; }
  }

  if ( ivar_av < 0 || ivar_rv < 0 ) {
    SUBPROCESS_REMIND_STDOUT();
    sprintf(c1err,"Invalid ivar_[av,rv] = %d, %d", ivar_av, ivar_rv);
    sprintf(c2err,"Cannot compute EBV column");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }

  for(isn=0; isn < NSN; isn++ ) {
    AV = SUBPROCESS.TABLEVAR[ivar_av][isn] ;
    RV = SUBPROCESS.TABLEVAR[ivar_rv][isn] ;
    SUBPROCESS.TABLEVAR[IVAR_EBV][isn] = AV/RV;
  }

  return ;

} // end SUBPROCESS_STORE_EBV

// ========================================
void SUBPROCESS_PREP_NEXTITER(void) {

  // Created July 2020
  // For real data, do nothing.
  // For sim, prepare for next iteration.

  int  fret;  (void)fret;
  int  ITER_EXPECT = -9 ;
  char fnam[] = "SUBPROCESS_PREP_NEXTITER";

  // --------- BEGIN -------------

  if ( ISDATA_REAL ) { return ; }

  // request expected iteration number to be entered as std input
  // or q to quit

  sprintf(KEYNAME_SUBPROCESS_STDOUT, "SALT2mu_SUBPROCESS:");

  fprintf(FP_STDOUT,"%s: Ask D2D for next ITERATION number (current ITER=%d). \n", 
	  KEYNAME_SUBPROCESS_STDOUT, SUBPROCESS.ITER );
  fflush(FP_STDOUT);

  printf("\n%s Enter expected ITERATION number (-1 to quit) => \n",
	 KEYNAME_SUBPROCESS_STDOUT );   fflush(stdout);
  fret = scanf( "%d", &ITER_EXPECT); // read response
  if ( ITER_EXPECT < 0 ) { SUBPROCESS_EXIT(); }
  SUBPROCESS.ITER = ITER_EXPECT ; 

  sprintf(KEYNAME_SUBPROCESS_STDOUT, "SALT2mu_SUBPROCESS-%3.3d:", ITER_EXPECT);

  prep_input_repeat(fnam);

  // rewind all SUBPROCESS files
  fprintf(FP_STDOUT,"%s: rewind INP, OUT, STDOUT (STDOUT_CLOBBER=%d)\n",
	  KEYNAME_SUBPROCESS_STDOUT, SUBPROCESS.STDOUT_CLOBBER);

  rewind_and_purge(SUBPROCESS.FP_INP);
  rewind_and_purge(SUBPROCESS.FP_OUT);
  if ( SUBPROCESS.STDOUT_CLOBBER ) { rewind_and_purge(FP_STDOUT); }

  // - - - - - -
  
  SUBPROCESS_SIM_REWGT(ITER_EXPECT);


  return ;

} // end void SUBPROCESS_PREP_NEXTITER


// ========================================
void SUBPROCESS_SIM_REWGT(int ITER_EXPECT) {

  // Created July 2020
  // For real data, do nothing.
  // For sim, read PDF population map(s), same map as for sim-input
  // GENPDF_FILE, and reweight sim data assuming that sim was 
  // generated with a flat distribution in each variable.
  // 
  // July 13 2021
  // Updated to include bounding function option
  // 
  // Feb 24 2026: replace printf ... with fprintf(FP_STDOUT)

  int  OPTMASK  = OPTMASK_GENPDF_EXTERNAL_FP ;
  int  ITER     = SUBPROCESS.ITER ;
  FILE *FP_INP  = SUBPROCESS.FP_INP ;
  char *INPFILE = SUBPROCESS.INPFILE ;

  bool FOUND_ITER_BEGIN = false;
  char c_get[60];
  int  ISTAT_READ=-9, ITER_FOUND = -9, fret  ;  (void)fret;
  char fnam[] = "SUBPROCESS_SIM_REWGT" ;

  // -------- BEGIN -----------

  // read input file until we reach iteration key
  while ( !FOUND_ITER_BEGIN && ISTAT_READ != EOF ) {
    ISTAT_READ = fscanf(FP_INP, "%s", c_get) ;
    if ( strcmp(c_get,KEYNAME_SUBPROCESS_ITERATION_BEGIN) == 0 ) {
      FOUND_ITER_BEGIN = true ;
      fret = fscanf(FP_INP, "%d", &ITER_FOUND);
    }
  }

  // make sure that ITERATION key was found, and that it
  // matches ITER_EXPECT entered on command line.

  if ( ITER_FOUND < 0 ) {
    SUBPROCESS_REMIND_STDOUT();
    sprintf(c1err,"Could not find required '%s' key in", 
	    KEYNAME_SUBPROCESS_ITERATION_BEGIN);
    sprintf(c2err,"file %s", INPFILE );
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }

  if ( ITER_EXPECT != ITER_FOUND ) {
    SUBPROCESS_REMIND_STDOUT();
    sprintf(c1err,"Found ITERATION=%d in PDF file %s",
	    ITER_FOUND, INPFILE);
    sprintf(c2err,"But expected ITERATION=%d passed via std input", 
	    ITER_EXPECT);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }

  fprintf(FP_STDOUT, "%s Read PDF map(s) for ITERATION=%d\n", 
	  KEYNAME_SUBPROCESS_STDOUT, ITER );
  fflush(FP_STDOUT);

  // re-init uniqueOverlap in case a key is parsed again
  uniqueOverlap(STRINGMATCH_INIT,"SUBPROCESS"); 

  init_genPDF(OPTMASK, FP_INP, INPFILE, BLANK_STRING);

  // over-write CUTBIT_SPLITRAN 
  sprintf(CUTSTRING_LIST[CUTBIT_SPLITRAN],  "GENPDF_rewgt");

  // - - - - -
  // prepare index map between IVAR(MAP) and IVAR(TABLE)
  int imap, NVAR_GENPDF, ivar, IVAR_TABLE ;
  char *varName_GENPDF ;
  for(imap=0; imap < NMAP_GENPDF; imap++ ) {
    NVAR_GENPDF = GENPDF[imap].GRIDMAP.NDIM; 

    for(ivar=0; ivar < NVAR_GENPDF; ivar++ ) {
      varName_GENPDF = GENPDF[imap].VARNAMES[ivar];
      IVAR_TABLE = SUBPROCESS_IVAR_TABLE(varName_GENPDF);
      if ( IVAR_TABLE < 0 ) {
	sprintf(c1err,"Could not find IVAR_TABLE for GENPDF var = '%s'", 
		varName_GENPDF);
	sprintf(c2err,"Check command-line arg SUBPROCESS_VARNAMES_GENPDF");
	errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
      }

      /*
      int IDMAP = IDGRIDMAP_GENPDF + imap;
      printf(" xxx %s: imap=%d ivar=%d IDMAP=%d --> IVAR_TABLE=%d \n",
	     fnam, imap, ivar, IDMAP, IVAR_TABLE);
      */
      SUBPROCESS.IVAR_TABLE_GENPDF[imap][ivar] = IVAR_TABLE ;

    } // end ivar-GENPDF loop
  }  // end imap loop

  // -------------------------------------

  // loop over sim data and set make to keep/reject based on GENPDF map
  int isn, istat, SIM_TEMPLATE_INDEX, NKEEP_ORIG=0, NKEEP_REWGT=0 ;
  bool LDMP, KEEP ;
  int NSN = INFO_DATA.TABLEVAR.NSN_ALL;
  char *name;
  double XVAL, XVAL_for_GENPDF[MXVAR_GENPDF], PROB, PROB_TOT, RANFLAT, PROB_SIMREF, PROB_RATIO ;
  SUBPROCESS.MAXPROB_RATIO = 0.;

  SUBPROCESS_INIT_RANFLAT(ITER_EXPECT); 

  for ( isn=0 ; isn < NSN; isn++ ) {
    PROB_SIMREF     = 1.0;
    PROB_TOT        = 1.0;
    name            = INFO_DATA.TABLEVAR.name[isn];
    SIM_TEMPLATE_INDEX = INFO_DATA.TABLEVAR.SIM_TEMPLATE_INDEX[isn];
    //    CUTMASK         = INFO_BIASCOR.TABLEVAR.CUTMASK[isn] ;
    SUBPROCESS.KEEP_AFTER_REWGT[isn] = KEEP = false;
    LDMP            = SUBPROCESS.DUMPFLAG_REWGT[isn];

    if ( SIM_TEMPLATE_INDEX !=0 ) { continue; } // reject if not true SNIa

    NKEEP_ORIG++ ;

    if ( LDMP ) {
      printf(" xxx \n");
      printf(" xxx %s -------------------------------------- \n", fnam ); 
      printf(" xxx %s DUMP for isn=%d, SNID=%s \n", fnam, isn, name ); 
      fflush(stdout);
    }

    for(imap=0; imap < NMAP_GENPDF; imap++ ) {
      NVAR_GENPDF = GENPDF[imap].GRIDMAP.NDIM ;

      for(ivar=0; ivar < NVAR_GENPDF; ivar++ ) {
	IVAR_TABLE = SUBPROCESS.IVAR_TABLE_GENPDF[imap][ivar] ;
	XVAL       = SUBPROCESS.TABLEVAR[IVAR_TABLE][isn] ;
	XVAL_for_GENPDF[ivar] = XVAL ;
      } // end ivar loop

      istat = interp_GRIDMAP(&GENPDF[imap].GRIDMAP, XVAL_for_GENPDF, fnam, &PROB);
      (void)istat;

      // check for bounding function here
      if (! SUBPROCESS.ISFLAT_SIM) {
	PROB_SIMREF =  SUBPROCESS_PROB_SIMREF(ITER_FOUND, imap, XVAL_for_GENPDF[0]) ;
      }

      PROB_RATIO = (PROB/ PROB_SIMREF) ;
      PROB_TOT *= PROB_RATIO ;

      if (PROB_RATIO > SUBPROCESS.MAXPROB_RATIO) {
	SUBPROCESS.MAXPROB_RATIO = PROB_RATIO ; 
      }
      // printf("xxx PROB = %le, PROB_SIMREF=%le, PROB_RATIO=%le \n", PROB, PROB_SIMREF, PROB_RATIO) ;  

      if ( LDMP ) {
	XVAL = XVAL_for_GENPDF[0]; 
	printf(" xxx %s: PROB(%s=%.3f) = %f \n", 
		 fnam, GENPDF[imap].VARNAMES[0], XVAL, PROB); 
	fflush(stdout);
      }
      
    } // end GENPDF map loop

    // apply random number against PROB_TOT to keep or reject this event.
    RANFLAT = (double)SUBPROCESS.RANFLAT_REWGT[isn];

    if ( PROB_TOT >= RANFLAT ) { KEEP = true; NKEEP_REWGT++ ; } 
    if ( LDMP ) {
      printf(" xxx %s: PROB_TOT=%7.4f  FLATRAN=%7.4f  KEEP=%d\n", 
	     fnam, PROB_TOT, RANFLAT, KEEP );
      fflush(stdout);
    }

    SUBPROCESS.KEEP_AFTER_REWGT[isn] = KEEP;

    if ( !KEEP ) 
      { setbit_CUTMASK(isn, CUTBIT_SPLITRAN, &INFO_DATA.TABLEVAR ); }

  } // end isn loop

  // - - - - -
  fprintf(FP_STDOUT, "%s  Keep %d of %d events after GENPDF reweight\n", 
	 KEYNAME_SUBPROCESS_STDOUT, NKEEP_REWGT, NKEEP_ORIG );
  fflush(FP_STDOUT);

  return ;

} // end SUBPROCESS_SIM_REWGT

double SUBPROCESS_PROB_SIMREF(int ITER, int imap, double XVAL) {

  // Created July 2021
  // Return bound function prob from reference sim.

  char fnam[] = "SUBPROCESS_PROB_SIMREF" ; 
  double PROB_SIMREF = 1.0 ; 
  char *VARNAME = GENPDF[imap].VARNAMES[0] ; 
  bool  SET_INDEX = true;

  // begin
  if ( SET_INDEX ) { 

    if (strcmp(VARNAME, "SIM_RV") == 0 ) 
      { SUBPROCESS.GENGAUSS_RV.INDEX = imap ; }
    if (strcmp(VARNAME, "SIM_c") == 0 ) 
      { SUBPROCESS.GENGAUSS_SALT2c.INDEX = imap ; }
    if (strcmp(VARNAME, "SIM_x1") == 0 ) 
      { SUBPROCESS.GENGAUSS_SALT2x1.INDEX = imap ; }
    if (strcmp(VARNAME, "SIM_beta") == 0 ) 
      { SUBPROCESS.GENGAUSS_SALT2BETA.INDEX = imap ; }
    if (strcmp(VARNAME, "SIM_alpha") == 0 ) 
      { SUBPROCESS.GENGAUSS_SALT2ALPHA.INDEX = imap ; }
    if (strcmp(VARNAME, "SIM_EBV") == 0 ) 
      { SUBPROCESS.EXP_HALFGAUSS_EBV.INDEX = imap ; }
    if (strcmp(VARNAME, "SIM_EBV_HOST") == 0 ) 
      { SUBPROCESS.EXP_HALFGAUSS_EBV.INDEX = imap ; }

  } // end SET_INDEX

  // - - - - - - - - 
  if (SUBPROCESS.GENGAUSS_RV.INDEX == imap) {
    PROB_SIMREF = funVal_GENGAUSS_ASYM(XVAL ,&SUBPROCESS.GENGAUSS_RV) ; 
  }
 
  else if (SUBPROCESS.GENGAUSS_SALT2c.INDEX == imap) {
    PROB_SIMREF = funVal_GENGAUSS_ASYM(XVAL,&SUBPROCESS.GENGAUSS_SALT2c) ; 
  }
  
  else if (SUBPROCESS.GENGAUSS_SALT2x1.INDEX == imap) {
    PROB_SIMREF = funVal_GENGAUSS_ASYM(XVAL,&SUBPROCESS.GENGAUSS_SALT2x1) ;
  }

  else if (SUBPROCESS.GENGAUSS_SALT2BETA.INDEX == imap) {
    PROB_SIMREF = funVal_GENGAUSS_ASYM(XVAL,&SUBPROCESS.GENGAUSS_SALT2BETA);
  }
  else if (SUBPROCESS.GENGAUSS_SALT2ALPHA.INDEX == imap) {
    PROB_SIMREF = funVal_GENGAUSS_ASYM(XVAL,&SUBPROCESS.GENGAUSS_SALT2ALPHA);
  }

  else if (SUBPROCESS.EXP_HALFGAUSS_EBV.INDEX == imap) {
    PROB_SIMREF = funVal_GEN_EXP_HALFGAUSS(XVAL,&SUBPROCESS.EXP_HALFGAUSS_EBV);
  }
  
  else {
    SUBPROCESS_REMIND_STDOUT();
    sprintf(c1err,"Did not find bounding functions for '%s'", VARNAME) ;
    sprintf(c2err,"Bounding func must be specified for all variables or none!") ;
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }

  if ( PROB_SIMREF < 0.) {
    SUBPROCESS_REMIND_STDOUT();
    sprintf(c1err,"Invalid PROB_SIMREF=%f for VARNAME=%s", PROB_SIMREF, VARNAME) ;
    sprintf(c2err,"ITER = %d, imap=%d, XVAL=%f", ITER, imap, XVAL) ;
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);  
  }

  if (ITER < -1) {
    printf("xxx ITER = %d, imap = %d, PROB_SIMREF = %f, XVAL = %f, VARNAME = %s \n", ITER, imap, PROB_SIMREF, XVAL, VARNAME); 
  }

  return PROB_SIMREF; 
} // end SUBPROCESS_PROB_SIMREF


// ================================
void SUBPROCESS_SIM_PRESCALE(void) {

  // Created Jun 7 2021
  // if SUBPROCESS.NEVT_SIM_PRESCALE > 0, figure out pre-scale
  // to get this NEVT, and apply it. This allows control code
  // to determine the sim subset size for BBC fit.
  
  bool IS_SIM     = INFO_DATA.TABLEVAR.IS_SIM ;
  int  NEVT_SIM   = SUBPROCESS.NEVT_SIM_PRESCALE ;
  int  NSN_TOT    = INFO_DATA.TABLEVAR.NSN_ALL ;

  int  isn;
  //  int  LDMP = 0;
  double RANFLAT ;
  char fnam[] = "SUBPROCESS_SIM_PRESCALE" ;  (void)fnam;

  // ---------- BEGIN -----------

  if ( !IS_SIM || NEVT_SIM < 10 ) { return; }

  print_eventStats(EVENT_TYPE_DATA, fnam );

  // beware that "DATA" here is really a sub-sampled selection of a giant sim for D2D;
  // Thus NEVT_SIM_PRESCALE  operates on the sim-data used by D2D.
  int  NSN_PASS   = *NPASS_CUTMASK_POINTER[EVENT_TYPE_DATA]; 
  if ( NEVT_SIM > NSN_PASS ) { return; }

  // compute prescale (nearest integer) to get close to NEVT_SIM
  float PS = (float)NSN_PASS / (float)NEVT_SIM ;
  float PSinv = 1.0/PS;

  fprintf(FP_STDOUT,"%s: force prescale=%.1f to get NEVT_SIM ~ %d \n",
	  fnam, PS, NEVT_SIM) ;
  fflush(FP_STDOUT);

  int NSN_PS = 0; // Feb 17 2026
  for(isn=0; isn < NSN_TOT; isn++) {
    RANFLAT = SUBPROCESS.RANFLAT_PRESCALE[isn];
    if ( RANFLAT > PSinv )  { 
      setbit_CUTMASK(isn, CUTBIT_SIMPS, &INFO_DATA.TABLEVAR ); 
      NSN_PS++ ;
    }
  }

  return;

} // end SUBPROCESS_SIM_PRESCALE

// =======================================
int SUBPROCESS_IVAR_TABLE(char *varName) {
  int ivar;
  int IVAR_TABLE = -9;
  char *varTmp;
  for(ivar=0; ivar < SUBPROCESS.NVAR_GENPDF; ivar++ ) {
    varTmp = SUBPROCESS.VARNAMES_GENPDF[ivar];
    if ( strcmp(varName,varTmp)==0 ) { IVAR_TABLE = ivar; }
  }


  return(IVAR_TABLE);
} // end SUBPROCESS_IVAR_TABLE

// =======================================
void SUBPROCESS_INIT_DUMP(void) {

  // parse command-line input SUBPROCESS_CID_REWGT_DUMP
  // and load DUMPFLAG_REWGT make for each isn index.
  
  int NSN_DATA      = INFO_DATA.TABLEVAR.NSN_ALL ;
  int MXSPLIT=20, NSPLIT=0, isn, i, SNID ;
  int debug_malloc = INPUTS.debug_malloc ;
  bool MATCH, PICK_isn, MALLOC_PTRSNID ;
  char *ptrSNID[20], *name ;
  char *string = SUBPROCESS.INPUT_CID_REWGT_DUMP ;
  char fnam[] = "SUBPROCESS_INIT_DUMP" ;

  // ------------- BEGIN ---------------

  print_debug_malloc(+1*debug_malloc,fnam);
  SUBPROCESS.DUMPFLAG_REWGT = (bool*) malloc( NSN_DATA* sizeof(bool) );

  MALLOC_PTRSNID = ( strlen(string) > 0 ) ;
  if ( MALLOC_PTRSNID ) { 
    for(i=0; i < MXSPLIT; i++ ) 
      { ptrSNID[i] = (char*) malloc( MXCHAR_CCID*sizeof(char) ); }
    
    splitString(string, COMMA, fnam, MXSPLIT,    // inputs
		&NSPLIT, ptrSNID );        // outputs
  }

  for(isn=0; isn < NSN_DATA; isn++ ) {
    SUBPROCESS.DUMPFLAG_REWGT[isn] = false;
    name = INFO_DATA.TABLEVAR.name[isn];

    // check user-input list for SNIDs to dump
    for(i=0; i < NSPLIT; i++ ) {
      sscanf(ptrSNID[i], "%d", &SNID);
      MATCH = strcmp(name,ptrSNID[i]) == 0 ;
      PICK_isn = (SNID == isn && isn < 10);
      if ( MATCH || PICK_isn ) { SUBPROCESS.DUMPFLAG_REWGT[isn] = true; }
    }
  }  

  if ( MALLOC_PTRSNID ) {
    for(i=0; i < MXSPLIT; i++ ) { free(ptrSNID[i]) ; } // Feb 26 2026
  }

  return;
} // end SUBPROCESS_INIT_DUMP

// =======================================
void SUBPROCESS_OUT_TABLE_PREP(int itable) {

  // Sep 17 2020
  // prep output tables.
  // Jun 1 2021: split variables by % or * because % wreaks havoc with python.

  // strup string from user input; e.g, 'x1(10,-4:4)%c(6,-0.3:0.3)'
  char *TABLE_STRING = SUBPROCESS.INPUT_OUTPUT_TABLE[itable]; 
  int  MXVAR         = MXVAR_TABLE_SUBPROCESS ;
  int  NVAR, ivar ;
  int debug_malloc = INPUTS.debug_malloc ;
  char *ptrVarDef[MXVAR], DELIM[2]; 
  char fnam[] = "SUBPROCESS_OUT_TABLE_PREP" ;

  // ----------- BEGIN -----------

  print_debug_malloc(+1*debug_malloc,fnam);

  SUBPROCESS.OUTPUT_TABLE[itable].NVAR     = 0 ;

  // first split by "%" or "*" to get each variable/dimension
  for(ivar=0; ivar < MXVAR; ivar++ ) 
    { ptrVarDef[ivar] = (char*) malloc( 60*sizeof(char) ); }
  
  if ( strstr(TABLE_STRING,PERCENT) != NULL ) 
    { sprintf(DELIM,"%s", PERCENT); }
  else
    { sprintf(DELIM,"%s", STAR); }
  
  splitString(TABLE_STRING, DELIM, fnam, MXVAR,       // inputs
	      &NVAR, ptrVarDef );               // outputs

  // - - - - 
  // Now we have [VARNAME]([nbin],[min]:[max])
  // so extract varname and bin-info from ()
  for(ivar=0; ivar < NVAR; ivar++ ) {
    SUBPROCESS_STORE_BININFO(itable, ivar, ptrVarDef[ivar] ) ;
  }
  
  // convert N-D tables into 1D arrays for each access later.
  SUBPROCESS_MAP1D_BININFO(itable);

  // construct VARNAMES list for table header
  SUBPROCESS_OUT_TABLE_HEADER(itable);

  // - - - - - 

  print_debug_malloc(-1*debug_malloc,fnam);
  for(ivar=0; ivar < MXVAR; ivar++ )   { free(ptrVarDef[ivar]);  }


} // end SUBPROCESS_OUT_TABLE_PREP


// ==============================================
void SUBPROCESS_STORE_BININFO(int ITABLE, int IVAR, char *VARDEF_STRING ) {

  // Input VARDEF_STRING is of the form
  //    'x1(10,-4:4)'
  //
  // Parse VARDEF_STRING and load info into global 
  //     SUBPROCESS.OUTPUT_TABLE[ITABLE][IVAR]
  // with all info related to this VARDEF.
  //
  // Mar 7 2022: 
  //  fix to check non-standard BBC host variables (e.g. HOST_COLOR)

  int debug_malloc = INPUTS.debug_malloc ;
  //  bool LDMP = false ;
  int    NSPLIT, nbin, i ;
  double xmin, xmax, lo, hi, binSize ;
  char VARNAME[40], stringOpt[40], *ptrSplit[2], *ptrRange[2] ;
  char fnam[] = "SUBPROCESS_STORE_BININFO" ;

  // ------------ BEGIN ------------

  // extract varname out (), and bin info inside ()
  sprintf(VARNAME,"%s", VARDEF_STRING);
  extractStringOpt(VARNAME, stringOpt); // return stringOpt

  print_debug_malloc(+1*debug_malloc,fnam);
  for(i=0;  i < 2; i++ ) {
    ptrSplit[i]  = (char*)malloc(40*sizeof(char) ) ;
    ptrRange[i]  = (char*)malloc(40*sizeof(char) ) ;
  }

  // split by comma to get nbin and xmin:xmax
  splitString(stringOpt, COMMA, fnam, 2,       // inputs
	      &NSPLIT, ptrSplit );        // outputs

  sscanf(ptrSplit[0], "%d", &nbin);

  if ( nbin >= MXz ) {
    SUBPROCESS_REMIND_STDOUT();
    sprintf(c1err,"NBIN(%s) = %d exceeds bound of %d", VARNAME, nbin, MXz) ;
    sprintf(c2err,"Check SUBPROCESS_OUTPUT_TABLE args") ;
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }

  // split xmin:xmax by colon
  splitString(ptrSplit[1], COLON, fnam, 2,       // inputs
	      &NSPLIT, ptrRange );        // outputs

  sscanf(ptrRange[0], "%le", &xmin) ;
  sscanf(ptrRange[1], "%le", &xmax) ;
  binSize = (xmax - xmin)/(double)nbin;
  
  // - - - - 
  printf("%s  TABLE-%d  VARNAME = %s  NBIN=%d  RANGE=%.3f to %.3f \n",
	 KEYNAME_SUBPROCESS_STDOUT, ITABLE, VARNAME, nbin, xmin, xmax );
  fflush(stdout);

 
  // - - - - - - - - - - - 
  // load global info  
  SUBPROCESS.OUTPUT_TABLE[ITABLE].NVAR++ ;
  SUBPROCESS.OUTPUT_TABLE[ITABLE].IVAR_FITRES[IVAR] = -9; //IVAR_FITRES ;

  BININFO_DEF *BININFO = &SUBPROCESS.OUTPUT_TABLE[ITABLE].BININFO[IVAR];
  sprintf(BININFO->varName, "%s", VARNAME);
  BININFO->nbin    = nbin ;
  BININFO->binSize = binSize ;

  for(i=0; i < nbin; i++ ) {
    lo = xmin + binSize * (double)i ;
    hi = lo + binSize;
    BININFO->lo[i]  = lo ;
    BININFO->hi[i]  = hi ;
    BININFO->avg[i] = 0.5*(lo+hi) ;
    BININFO->n_perbin[i] = 0;
  }


  // - - - - - - - - - - - - - - -
  // Assign float pointer to INFO_DATA.TABLEVAR array
  // For now it's hard-wired, but later should match based
  // on column name and column index.

  float *PTRVAL ; (void)PTRVAL;
  int IVAR_TABLE = SUBPROCESS_IVAR_TABLE(VARNAME);
  int ivar, NVAR_VALID=0 ;
  bool MATCH     = false;
  int  ivar_match = -9;  (void)ivar_match;

  // define space separated list of valid varnames for output table
  // Note that host property name is allowed to be HOST_[PROPERTY] or [PROPERTY]
  char VARNAME_VALID_LIST[] = "x1 c zHD "				\
    "HOST_"HOSTGAL_PROPERTY_BASENAME_LOGMASS " " HOSTGAL_PROPERTY_BASENAME_LOGMASS " "\
    "HOST_"HOSTGAL_PROPERTY_BASENAME_LOGSFR  " " HOSTGAL_PROPERTY_BASENAME_LOGSFR  " "\
    "HOST_"HOSTGAL_PROPERTY_BASENAME_LOGsSFR " " HOSTGAL_PROPERTY_BASENAME_LOGsSFR " "\
    "HOST_"HOSTGAL_PROPERTY_BASENAME_COLOR   " " HOSTGAL_PROPERTY_BASENAME_COLOR   " "\
    ; 

  // define list of pointers corresponding to VARNAME_VALID_LIST
  float *PTRVAL_VALID_LIST[] = {
    INFO_DATA.TABLEVAR.fitpar[INDEX_s],
    INFO_DATA.TABLEVAR.fitpar[INDEX_c],
    INFO_DATA.TABLEVAR.zhd,
    INFO_DATA.TABLEVAR.host_logmass, INFO_DATA.TABLEVAR.host_logmass,
    INFO_DATA.TABLEVAR.host_logsfr,  INFO_DATA.TABLEVAR.host_logsfr,
    INFO_DATA.TABLEVAR.host_logssfr, INFO_DATA.TABLEVAR.host_logssfr,
    INFO_DATA.TABLEVAR.host_color,   INFO_DATA.TABLEVAR.host_color
  } ;

  PTRVAL = NULL;
  if ( IVAR_TABLE >= 0 ) {
    // Mar 7 2022: load value from supplemental table 
    PTRVAL = SUBPROCESS.TABLEVAR[IVAR_TABLE];
    MATCH  = true;
  }
  else {
    //    debugexit(VARNAME_VALID_LIST);
    char VARNAME_VALID_TMP[60];
    NVAR_VALID = store_PARSE_WORDS(MSKOPT_PARSE_WORDS_STRING, VARNAME_VALID_LIST, fnam);
    for(ivar=0; ivar < NVAR_VALID; ivar++ ) {
      get_PARSE_WORD(0, ivar, VARNAME_VALID_TMP, fnam );
      if ( strcmp(VARNAME,VARNAME_VALID_TMP) == 0  ) 
	{ PTRVAL = PTRVAL_VALID_LIST[ivar];  MATCH=true; ivar_match=ivar; }
    } 
  }


  // - - - - - -
  if ( MATCH ) {
    SUBPROCESS.OUTPUT_TABLE[ITABLE].PTRVAL[IVAR] = PTRVAL ;
  }
  else {
    print_preAbort_banner(fnam);    
    SUBPROCESS_REMIND_STDOUT();
    fprintf(FP_STDOUT,"   Valid varnames for output table:\n  %s\n", 
	    VARNAME_VALID_LIST);
    sprintf(c1err,"Unknown output table var = '%s'", VARNAME);
    sprintf(c2err,"Check valid varnames above.");
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err);
  }


  // free local memory
  print_debug_malloc(-1*debug_malloc,fnam);
  for(i=0; i < 2; i++ ) { free(ptrSplit[i]);  free(ptrRange[i]); }

  return ;

} // end SUBPROCESS_STORE_BININFO

// ===============================
void SUBPROCESS_MAP1D_BININFO(int ITABLE) {

  // Convert multi-D tables into 1D arrays for easy access.
  // 
  int NVAR = SUBPROCESS.OUTPUT_TABLE[ITABLE].NVAR ;
  int ivar, NBINTOT=1, nbin, nbin_per_var[MXVAR_TABLE_SUBPROCESS];
  int IB1D, ib0, ib1, ib2;
  int ib_per_var[MXVAR_TABLE_SUBPROCESS];
  int IDMAP = 10 + ITABLE;

  char fnam[] = "SUBPROCESS_MAP1D_BININFO";  (void)fnam;

  // ------------ BEGIN ------------

  // store array with nbin per ivar
  for(ivar=0; ivar < MXVAR_TABLE_SUBPROCESS; ivar++ )  { 
    nbin = 1;
    if(ivar<NVAR) 
      { nbin = SUBPROCESS.OUTPUT_TABLE[ITABLE].BININFO[ivar].nbin ; }
    nbin_per_var[ivar] = nbin; 
    NBINTOT *= nbin;
  }
  SUBPROCESS.OUTPUT_TABLE[ITABLE].NBINTOT = NBINTOT;

  // utility for N-dim -> 1-Dim map
  init_1DINDEX(IDMAP, NVAR, nbin_per_var);
  
  SUBPROCESS_MALLOC_OUTPUT_TABLE(+1, ITABLE, NBINTOT);



  // Clumsy: hard-wire 3D -> 1D index map, even if NVAR<3.
  // Note that there are more elegant methods for arbitrary dimensions.
  for (ib0=0; ib0 < nbin_per_var[0]; ib0++ ) {
    for (ib1=0; ib1 < nbin_per_var[1]; ib1++ ) {
      for (ib2=0; ib2 < nbin_per_var[2]; ib2++ ) {
	ib_per_var[0] = ib0;
	ib_per_var[1] = ib1;
	ib_per_var[2] = ib2;
	IB1D = get_1DINDEX(IDMAP, NVAR, ib_per_var);
	
	//	  printf(" 5. xxx %s ib[0,1,2] = %d, %d, %d IB1D = %d \n", 
	//	 fnam, ib0, ib1, ib2, IB1D ); fflush(stdout);
	
	for(ivar=0; ivar < NVAR; ivar++ )
	  { SUBPROCESS.OUTPUT_TABLE[ITABLE].INDEX_BININFO[ivar][IB1D] = ib_per_var[ivar]; }
	
      } // end ib2
    } // end ib1
  }  // end ib0
  

  return;

} // end SUBPROCESS_MAP1D_BININFO


// ====================================
void SUBPROCESS_OUT_TABLE_HEADER(int ITABLE) { 
  //Brodie Jun 14 2021 Added WGT columns 
  int NVAR = SUBPROCESS.OUTPUT_TABLE[ITABLE].NVAR ;
  int ivar;
  char VARNAMES[200], varName[40] ;
  char VARNAMES_FIX[100]; // = "NEVT MURES_SUM MURES_SQSUM  SUM_WGT MURES_SUM_WGT" ;
  BININFO_DEF *BININFO;

  // ----------- BEGIN ---------

  sprintf(VARNAMES_FIX,"NEVT MURES_SUM STD STD_ROBUST");

  sprintf(VARNAMES,"ROW ");

  for(ivar=0; ivar < NVAR; ivar++ )  {
    BININFO = &SUBPROCESS.OUTPUT_TABLE[ITABLE].BININFO[ivar];
    sprintf(varName,"ibin_%s ", BININFO->varName);
    strcat(VARNAMES,varName);
  }
  strcat(VARNAMES,VARNAMES_FIX);

  sprintf(SUBPROCESS.OUTPUT_TABLE[ITABLE].VARNAMES_HEADER,"%s", VARNAMES);

  return ;
} // SUBPROCESS_OUT_TABLE_HEADER


// ===========================================
void SUBPROCESS_OUT_LOAD(void) {

  // driver function to load output tables after subprocess iteration
  int  NSN_DATA      = INFO_DATA.TABLEVAR.NSN_ALL ;
  int  N_TABLE       = SUBPROCESS.N_OUTPUT_TABLE;
  int  isn, ITABLE, cutmask; 
  char fnam[] = "SUBPROCESS_OUT_LOAD" ; (void)fnam;

  // ---------- BEGIN ----------

  for(ITABLE=0; ITABLE < N_TABLE; ITABLE++ ) {

    SUBPROCESS_OUT_TABLE_RESET(ITABLE);

    for(isn=0; isn < NSN_DATA; isn++ ) {
      cutmask = INFO_DATA.TABLEVAR.CUTMASK[isn]; 
      if ( !keep_cutmask(cutmask)  ) { continue; }

      SUBPROCESS_OUT_TABLE_LOAD(isn,ITABLE);
    }  // end isn

    // RK 9.29.2021 compute and store STD and STD_ROBUST
    SUBPROCESS_COMPUTE_STD(ITABLE); 

  } // end ITABLE
  
  return ;

} // end SUBPROCESS_OUT_LOAD


// ========================================
void SUBPROCESS_COMPUTE_STD(int ITABLE) {

  // Created Sep 29 2021
  // for ITABLE, compute STD and STD_ROBUST for each 1d bin,
  // and store it in SUBPROCESS.OUTPUT_TABLE[ITABLE].

  SUBPROCESS_TABLE_DEF *OUTPUT_TABLE = &SUBPROCESS.OUTPUT_TABLE[ITABLE] ;

  int    NBINTOT, ibin, NEVT, i;
  double SUM, SQSUM, STD, STD_ROBUST, *MURES_LIST;
  double MURES_AVG, *ABSMURES_LIST, DUM_WGT=-9.0, MEDIAN ;
  char fnam[] = "SUBPROCESS_COMPUTE_STD" ;  (void)fnam;

  // -------------- BEGIN ------------

  NBINTOT  = OUTPUT_TABLE->NBINTOT ;
  for(ibin=0; ibin < NBINTOT; ibin++ ) {
    NEVT  = OUTPUT_TABLE->NEVT[ibin];
    SUM   = OUTPUT_TABLE->MURES_SUM[ibin];
    SQSUM = OUTPUT_TABLE->MURES_SQSUM[ibin];
    MURES_LIST = OUTPUT_TABLE->MURES_LIST[ibin];

    if (NEVT <= 1 ) {
      OUTPUT_TABLE->MURES_STD[ibin]        = 0.0 ;
      OUTPUT_TABLE->MURES_STD_ROBUST[ibin] = 0.0 ;
      continue ;
    }
    MURES_AVG     = SUM/(double)NEVT;
    ABSMURES_LIST = (double*) malloc( NEVT*sizeof(double) );
    for(i=0; i < NEVT; i++ )
      { ABSMURES_LIST[i] = fabs(MURES_LIST[i]-MURES_AVG); }
	
    // xxx mark arrayStat_legacy(NEVT, ABSMURES_LIST, &DUM_AVG, &DUM_STD, &MEDIAN);
    arrayStat_MEDIAN(NEVT, ABSMURES_LIST, &DUM_WGT, fnam, &MEDIAN); // return MEDIAN

    STD        = STD_from_SUMS(NEVT, SUM, SQSUM) ;
    STD_ROBUST = 1.48 * MEDIAN ;
	
    OUTPUT_TABLE->MURES_STD[ibin]        = STD;
    OUTPUT_TABLE->MURES_STD_ROBUST[ibin] = STD_ROBUST ;
	
    free(ABSMURES_LIST);
  } // end ibin loop

  return ;

}  // end SUBPROCESS_COMPUTE_STD

// =====================================================
void  SUBPROCESS_OUT_TABLE_RESET(int ITABLE) {

  // For each 1D bin in ITABLE, zero NEVT and MURES sums.
  int NBINTOT = SUBPROCESS.OUTPUT_TABLE[ITABLE].NBINTOT ;
  SUBPROCESS_TABLE_DEF *OUTPUT_TABLE = &SUBPROCESS.OUTPUT_TABLE[ITABLE] ;

  int  ibin1d;
  // ----------- BEGIN ---------
  for ( ibin1d=0; ibin1d < NBINTOT; ibin1d++ ) {
    OUTPUT_TABLE->NEVT[ibin1d]           = 0;
    OUTPUT_TABLE->MURES_SQSUM[ibin1d]    = 0.0 ;
    OUTPUT_TABLE->MURES_SUM[ibin1d]      = 0.0 ;
    OUTPUT_TABLE->SUM_WGT[ibin1d]        = 0.0 ;
    OUTPUT_TABLE->MURES_SUM_WGT[ibin1d]  = 0.0 ;

    OUTPUT_TABLE->MURES_STD[ibin1d]         = 0.0 ;
    OUTPUT_TABLE->MURES_STD_ROBUST[ibin1d]  = 0.0 ;
    if ( ITABLE > 0 ) {
      free(OUTPUT_TABLE->MURES_LIST[ibin1d]); // fragile?
    }
    
  }
  return;
} // end  SUBPROCESS_OUT_TABLE_RESET

// ==============================================================
void SUBPROCESS_OUT_TABLE_LOAD(int ISN, int ITABLE) {

  // increment table info for event index ISN and table index ITABLE.
  // 
  // Sep 30 2021: OPT_BININFO -> 0 so that events outside bin range
  //              are excluded.
  //

  SUBPROCESS_TABLE_DEF *OUTPUT_TABLE = &SUBPROCESS.OUTPUT_TABLE[ITABLE] ;

  int  NVAR         = OUTPUT_TABLE->NVAR ;
  char   *name      = INFO_DATA.TABLEVAR.name[ISN] ;
  double mures      = INFO_DATA.mures[ISN] ;
  double muerr      = INFO_DATA.muerr[ISN] ;
  double WGT        = 1.0/(muerr*muerr);
  int    IDSURVEY   = INFO_DATA.TABLEVAR.IDSURVEY[ISN]; 
  int   ibin_per_var[MXVAR_TABLE_SUBPROCESS];
  int   NEVT, IBIN1D, IVAR, OPT_BININFO=0 ;
  float FVAL;        double DVAL, DVAL_PER_VAR[MXVAR_TABLE_SUBPROCESS] ;
  BININFO_DEF *BININFO ;
  bool  VALID = true;
  int   LPRINT_MALLOC = 0 ;
  char *varName;
  char fnam[] = "SUBPROCESS_OUT_TABLE_LOAD" ;

  // ---------- BEGIN -----------

  for(IVAR=0; IVAR < NVAR; IVAR++ ) {
    BININFO = &OUTPUT_TABLE->BININFO[IVAR];

    // get data value for this variable and ISN event number  
    FVAL = OUTPUT_TABLE->PTRVAL[IVAR][ISN] ;
    DVAL = (double)FVAL ;   
    DVAL_PER_VAR[IVAR] = DVAL ;

    // convert data value to table index
    ibin_per_var[IVAR] = IBINFUN(DVAL, BININFO, OPT_BININFO, fnam );	
    
    if ( ibin_per_var[IVAR] < 0 ) { VALID = false; }
  } // end ivar      

  // bail if any event is outside bin range 

  
  if ( !VALID ) { 
    if ( ISDATA_REAL ) { 
      fprintf(FP_STDOUT,"%s: REJECT SNID=%s [IDSURVEY=%d] -> "
	      "outside table bin range\n",
	      fnam, name, IDSURVEY );

      // Jan 2023: print value of each variable
      for(IVAR=0; IVAR < NVAR; IVAR++ ) {
	varName  = OUTPUT_TABLE->BININFO[IVAR].varName ;
	fprintf(FP_STDOUT, "\t %s = %f  [tableBin=%d]\n", 
		varName, DVAL_PER_VAR[IVAR],  ibin_per_var[IVAR]);
	fflush(stdout);
      }
    }
    return; 
  }

  // - - - - 
  // convert multiple table indices to global 1D index for table
  IBIN1D = get_1DINDEX(10+ITABLE, NVAR, ibin_per_var);


  int MEMD, LEN_REALLOC = 100; // increase to 1000 after valgrind debug 
  NEVT       = OUTPUT_TABLE->NEVT[IBIN1D];
  if ( NEVT == 0 ) {
    // malloc before any events are stored 
    MEMD = LEN_REALLOC * sizeof(double);
    OUTPUT_TABLE->MURES_LIST[IBIN1D] = (double*) malloc(MEMD); 
    if ( LPRINT_MALLOC ) {
      printf(" xxx %s: malloc MURES_LIST with MEMD=%d ITABLE=%d ibin1d=%d\n",
	     fnam, MEMD, ITABLE, IBIN1D); fflush(stdout);
    }
  }
  else if ( (NEVT % LEN_REALLOC) == 0 )  {
    // realloc
    MEMD       = (NEVT+LEN_REALLOC) * sizeof(double);
    OUTPUT_TABLE->MURES_LIST[IBIN1D] = 
      (double *)realloc(OUTPUT_TABLE->MURES_LIST[IBIN1D],MEMD);
    if ( LPRINT_MALLOC ) {
      printf(" xxx %s: realloc MURES_LIST with MEMD=%d \n",
	     fnam, MEMD); fflush(stdout);
    }
  }


  // increment table contents
  OUTPUT_TABLE->NEVT[IBIN1D]++ ;
  OUTPUT_TABLE->MURES_SUM[IBIN1D]    += mures ;
  OUTPUT_TABLE->MURES_SQSUM[IBIN1D]  += (mures*mures) ;

  //Now the weighted sums 
  SUBPROCESS.OUTPUT_TABLE[ITABLE].SUM_WGT[IBIN1D]        += WGT ;
  SUBPROCESS.OUTPUT_TABLE[ITABLE].MURES_SUM_WGT[IBIN1D]  += (mures*WGT) ;

  OUTPUT_TABLE->MURES_LIST[IBIN1D][NEVT] = mures; 


  return;

} // end SUBPROCESS_OUT_TABLE_LOAD


// ===========================================
void SUBPROCESS_OUT_WRITE(void) {

  // write SALT2mu output:
  //   + fit params in comment lines
  //   + tables

  FILE *FP_OUT = SUBPROCESS.FP_OUT ;
  int  ITER    = SUBPROCESS.ITER ;
  int  N_TABLE = SUBPROCESS.N_OUTPUT_TABLE ;

  char tmpName[40];
  int  ISFLOAT, ISM0, itable, n ;
  double VAL, ERR;
  char fnam[] = "SUBPROCESS_OUT_WRITE" ; (void)fnam;

  // ----------- BEGIN -------------

  printf("%s write SALT2mu output\n",  KEYNAME_SUBPROCESS_STDOUT );
  fflush(stdout);

  fprintf(FP_OUT,"# Created by SALT2mu SUBPROCESS\n"); // Aug 30 2021

  fprintf(FP_OUT,"# ITERATION: %d\n#\n", ITER);
  fflush(FP_OUT);

  // CPU summary  (July 29 2020)
  double t_min = (t_end_fit-t_start_fit)/60.0;
  double t_per_event = (t_end_fit-t_start_fit)/(double)FITRESULT.NSNFIT;
  fprintf(FP_OUT, "# CPU:           %.2f minutes  \n", t_min );
  fprintf(FP_OUT, "# CPU_PER_EVENT: %.1f msec/event  \n", t_per_event*1000.);
  //  fprintf(FP_OUT, "#\n");
  fflush(FP_OUT);


  fprintf(FP_OUT,"# NSNFIT: %d \n", FITRESULT.NSNFIT);
  fflush(FP_OUT);

  // always write fitted nuisance params 
  for ( n=0; n < FITINP.NFITPAR_ALL ; n++ ) {

    ISFLOAT = FITINP.ISFLOAT[n] ;
    ISM0    = (n >= MXCOSPAR) ; // it's z-binned M0

    if ( ISFLOAT && !ISM0 ) {
      VAL = FITRESULT.PARVAL[1][n] ;
      ERR = FITRESULT.PARERR[1][n] ;
      sprintf(tmpName,"%s", FITRESULT.PARNAME[n]);
      fprintf(FP_OUT, "# FITPAR:  %-14s = %10.5f +- %8.5f \n",
	      tmpName, VAL, ERR );
    }
  } // end loop over SALT2mu fit params

  // July 6 2021
  double sigint = FITINP.COVINT_PARAM_FIX ;
  sprintf(tmpName, "%s", FITRESULT.PARNAME[IPAR_COVINT_PARAM]) ;
  ERR = 0.0 ;
  fprintf(FP_OUT, "# FITPAR:  %-14s = %10.5f +- %8.5f \n",
	  tmpName, sigint, ERR );

  sprintf(tmpName, "MAXPROB_RATIO") ;
  fprintf(FP_OUT, "# FITPAR:  %-14s = %10.5f  "
	  "#Beware, value > 1 violates bounding function \n",
          tmpName, SUBPROCESS.MAXPROB_RATIO); 

  fflush(FP_OUT);

  // - - - - - - 

  for(itable=0; itable < N_TABLE; itable++ )
    { SUBPROCESS_OUT_TABLE_WRITE(itable); }

  // May 2025: write unbineed table (testing)
  SUBPROCESS_OUT_TABLE_WRITE_UNBIN();

  return ;

} // end SUBPROCESS_OUT_WRITE

// ===================
void SUBPROCESS_OUT_TABLE_WRITE(int ITABLE) {

  // Write table contents for ITABLE.
  // Write to global output file pointer SUBPROCESS.FP_OUT.

  FILE *FP_OUT       = SUBPROCESS.FP_OUT ;
  char *TABLE_NAME   = SUBPROCESS.INPUT_OUTPUT_TABLE[ITABLE];
  int   NVAR         = SUBPROCESS.OUTPUT_TABLE[ITABLE].NVAR ;
  int   NBINTOT      = SUBPROCESS.OUTPUT_TABLE[ITABLE].NBINTOT ;
  char *VARNAMES     = SUBPROCESS.OUTPUT_TABLE[ITABLE].VARNAMES_HEADER ;

  int  ivar, ibin1d, IBIN1D, NEVT, NEVT_SUM=0 ;
  double MURES_SUM, STD, STD_ROBUST ;

  char cLINE[200], cVAL0[100] ;
  char fnam[]  = "SUBPROCESS_OUT_TABLE_WRITE" ; (void)fnam;

  // ----------- BEGIN ------------

  fprintf(FP_OUT,"\n");
  fprintf(FP_OUT,"TABLE_NAME: %s\n", TABLE_NAME);
  fprintf(FP_OUT,"VARNAMES: %s\n", VARNAMES);
  fflush(FP_OUT);

  for(IBIN1D=0; IBIN1D < NBINTOT; IBIN1D++ ) {
    cLINE[0] = 0 ;

    MURES_SUM   = SUBPROCESS.OUTPUT_TABLE[ITABLE].MURES_SUM[IBIN1D];
    NEVT        = SUBPROCESS.OUTPUT_TABLE[ITABLE].NEVT[IBIN1D];
    NEVT_SUM   += NEVT; // diagnostic

    //  MURES_SQSUM     = SUBPROCESS.OUTPUT_TABLE[ITABLE].MURES_SQSUM[IBIN1D];
    //  MURES_SUM_WGT   = SUBPROCESS.OUTPUT_TABLE[ITABLE].MURES_SUM_WGT[IBIN1D];
    //  SUM_WGT         = SUBPROCESS.OUTPUT_TABLE[ITABLE].SUM_WGT[IBIN1D];   

    STD        = SUBPROCESS.OUTPUT_TABLE[ITABLE].MURES_STD[IBIN1D]; 
    STD_ROBUST = SUBPROCESS.OUTPUT_TABLE[ITABLE].MURES_STD_ROBUST[IBIN1D];

    for(ivar=0; ivar < NVAR; ivar++ ) {
      // get 1D bin for this variable
      ibin1d = SUBPROCESS.OUTPUT_TABLE[ITABLE].INDEX_BININFO[ivar][IBIN1D];
      sprintf(cVAL0,"%3d ", ibin1d);
      strcat(cLINE,cVAL0);
    } // end ivar


    sprintf(cVAL0," %5d  %12.4le  %12.4le %12.4le", 
	    NEVT, MURES_SUM, STD, STD_ROBUST);
    strcat(cLINE,cVAL0);


    fprintf(FP_OUT,"ROW: %4.4d %s\n", IBIN1D, cLINE);

  } // end IBIN1D
  
  fprintf(FP_OUT,"# NEVT_SUM: %d    # diagnostic\n", NEVT_SUM);
  fflush(FP_OUT);
 
  return ;

} //  end SUBPROCESS_OUT_TABLE_WRITE


void SUBPROCESS_OUT_TABLE_WRITE_UNBIN(void) {

  // Created May 2025
  // Write unbinned table to enable KS test

  FILE *FP_OUT       = SUBPROCESS.FP_OUT ;
  int  NSN_DATA      = INFO_DATA.TABLEVAR.NSN_ALL ;

  bool WRITE_UNBIN = (INPUTS.debug_flag == 513);
  int isn, CUTMASK, NEVT_SUM = 0 ;
  char TABLE_NAME[]  = "UNBINNED" ;
  char VARNAMES[] = "CID zHD x1 c HOST_LOGMASS MURES";
  char fnam[] = "SUBPROCESS_OUT_TABLE_WRITE_UNBIN" ; (void)fnam;
  
  // ---------- BEGIN ---------

  if ( !WRITE_UNBIN ) { return; }

  fprintf(FP_OUT,"\n\n");
  fprintf(FP_OUT,"TABLE_NAME: %s\n", TABLE_NAME);
  fprintf(FP_OUT,"VARNAMES: %s\n", VARNAMES);
  fflush(FP_OUT);

  for(isn=0; isn < NSN_DATA; isn++ ) {

    CUTMASK = INFO_DATA.TABLEVAR.CUTMASK[isn]; 
    if ( !keep_cutmask(CUTMASK)  ) { continue; }

    NEVT_SUM++ ;
    fprintf(FP_OUT,"ROW: %12s  %.4f %6.3f %7.4f  %6.2f %6.3f\n",	   
	    INFO_DATA.TABLEVAR.name[isn],
	    INFO_DATA.TABLEVAR.zhd[isn],
	    INFO_DATA.TABLEVAR.fitpar[INDEX_s][isn],
	    INFO_DATA.TABLEVAR.fitpar[INDEX_c][isn],
	    INFO_DATA.TABLEVAR.host_logmass[isn],
	    INFO_DATA.mures[isn] );
    fflush(FP_OUT);    
  }

  fprintf(FP_OUT,"# NEVT_SUM: %d    # diagnostic\n", NEVT_SUM);
  fflush(FP_OUT);


  return ;

} // end SUBPROCESS_OUT_TABLE_WRITE_UNBIN

// =======================================
void SUBPROCESS_REMIND_STDOUT(void) {
  printf("\n");
  printf("%s STDOUT/FATAL reminder: %s\n", 
	 KEYNAME_SUBPROCESS_STDOUT, SUBPROCESS.STDOUT_FILE);
  fflush(stdout);
}

// ===============================
void SUBPROCESS_EXIT(void) {

  SUBPROCESS_REMIND_STDOUT();

  release_all_malloc();  // release memory to avoid confusion with valgrind                                            
  printf("%s Graceful Program Exit. Bye.\n", KEYNAME_SUBPROCESS_STDOUT);
  fflush(stdout);
  exit(0);
}

#endif


#ifdef USE_LEGACY_WRITE_FITRES
// =====================================================
//    LEGACY WRITE_FITRES FUNCTIONS (Nov 27 2026)
// =====================================================


void write_fitres_driver_legacy(char *fileName) {

  // Nov 26 2026: copy of original write_fitres_driver (before APPENDCOL refactor).
  // Activated with debug_flag = -1127.
  //
  // Write outout in fitres format.
  // Combine original fitres variables with those
  // calculated here in SALT2mu.
  //
  // Mar 01 2018: add M0 to output
  // Jun 10 2019: call printCOVINT 
  // Jan 09 2019: fix to loop over each datafile instead of only the first.
  // May 09 2020: 
  //   + refactor to write columns defined in OUTPUT_VARNAMES struct.
  //   + call define_varnames_append()
  //   + check cat_only option that skips fit and just catenates

  //  bool  DO_BIASCOR_MU     = (INPUTS.opt_biasCor & MASK_BIASCOR_MU );
  //  bool  IS_SIM            = INFO_DATA.TABLEVAR.IS_SIM ;
  
  // Jun 15 2022: set IGNORECOMMA for store_PARSE_WORDS

  bool  cat_only         = INPUTS.cat_only ;
  bool  cutwin_only      = INPUTS.cutwin_only ;
  int   IWD_KEY  = 0;
  int   IWD_CCID = 1;

  double VAL, ERR, PULL ;
  FILE  *fout, *finp;

  int n, ivar, indx, NCUTWIN, icut, cutmask, NWR, NLINE, ISFLOAT, iz, GZIPFLAG ;
  int idsample, NSN_DATA, nfile, ifile, MSKOPT_PARSE_WORDS;
  bool VALID_ROWKEY;
  char  line[MXCHAR_LINE], tmpName[60], *ptrFile, *ptrName ;
  char  ztxt[60], KEY[MXCHAR_VARNAME], CCID[40];

  char fnam[] = "write_fitres_driver_legacy" ;

  // ------------------ BEGIN ----------------

  if ( INFO_DATA.IFORMAT == IFORMAT_NPZ ) { return ; } // xxx REMOVE

  NSN_DATA    =  INFO_DATA.TABLEVAR.NSN_ALL;

  // define the new fitres variables to add to the original list  
  define_varnames_append();  // sets NVAR_APPEND and VARNAMES_APPEND

  // - - - - - - - - - -

  fprintf(FP_STDOUT, "\n Open output file with  cutmask_write=%d : \n", 
	 INPUTS.cutmask_write );
  fprintf(FP_STDOUT, "\t %s \n", fileName );  
  fflush(FP_STDOUT);

  
  // - - - - - - - -  -
  fout = fopen(fileName,"wt");
  if (!fout ) {
    if ( cat_only ) {
      sprintf(c1err,"Could not open catfile_out='%.*s'", 
	      MXCHAR_MSGERR-20, INPUTS.cat_file_out);
      sprintf(c2err,"Check cat_file_out key." );
    }
    else {
      sprintf(c1err,"Could not open output fitres file");
      sprintf(c2err,"'%s' ", fileName );
    }
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }


  if ( cat_only ) {
    write_cat_info(fout); // write cat info to output file header
  }
  else if ( cutwin_only ) {
    write_cutwin_info(fout); // write cutwin info to output file header
  }
  else {
    write_version_info(fout);
    fprintf(fout,"# %s\n", STRING_MINUIT_ERROR[INPUTS.minos]);
    fprintf(fout,"# NCALL_FCN: %d \n", FITRESULT.NCALL_FCN );
    fprintf(fout,"# CPU: %.2f minutes\n",
	    (t_end_fit-t_start_fit)/60.0  );
    if ( INPUTS.blindFlag > 0 && ISDATA_REAL ) 
      { write_blindFlag_message(fout); }      

    fprintf(fout,"# MU-RESIDUAL NOTE: MURES = MU-MUMODEL \n"); // redefinition, Nov 10 2025

    write_MUERR_INCLUDE(fout);
    
    fprintf(fout,"# For cosmology fit: use zHD, MU, MUERR_RENORM\n");
    fprintf(fout,"#   [MUERR_RENORM is Eq 10 of arxiv:2306.05819, "
	    "MUERR is sig_{mu,i}]\n\n");
    write_NWARN(fout,1);
  }

  // - - - - -


  if ( INPUTS.cutmask_write != -9 ) { 
    // write standard header keys
    fprintf(fout,"VARNAMES: ");
    bool IS_RECYCLE = false;
    for ( ivar=0; ivar < OUTPUT_VARNAMES.NVAR_TOT; ivar++ ) {
      ptrName = OUTPUT_VARNAMES.LIST[ivar];
      if ( IS_APPEND_VARNAME(ptrName) ) { IS_RECYCLE = true; }
      if ( !IS_RECYCLE ) 
	{ fprintf(fout,"%s ", OUTPUT_VARNAMES.LIST[ivar] ); }
    }
    
    // tack on SALT2mu/BBC variables (e.g., MU, MURES, etc ...)
    for ( ivar=0; ivar < NVAR_APPEND; ivar++ )   {  
      fprintf(fout,"%s ", VARNAMES_APPEND[ivar] );  
    }

    if ( cutwin_only ) {  fprintf(fout," IDSAMPLE ");    }
    fprintf(fout, "\n\n");
  }
  else {
    // no SN lines, hence no header keys
  }

  if ( cat_only || cutwin_only ) { goto WRITE_TABLE_ROWS; }

  NCUTWIN = INPUTS.SELECT_CUTWIN.NVAR ; 
  
  if ( NCUTWIN > 0 ) {
    fprintf(fout,"# CUTWIN Selection: \n");
    char *NAME ;
    double *RANGE;
    for ( icut=0; icut < NCUTWIN; icut++ ) {
      NAME  = INPUTS.SELECT_CUTWIN.NAME_LIST[icut];
      RANGE = INPUTS.SELECT_CUTWIN.RANGE_LIST[icut];     
      fprintf(fout, "#\t %10.4f <= %12s <= %10.4f \n" ,
	      RANGE[0], NAME, RANGE[1] );
    }
  }

  if ( INPUTS.NSPLITRAN > 1 ) {
    fprintf(fout,"#\t SPLIT-RAN job %d of %d \n",
	    NJOB_SPLITRAN, INPUTS.NSPLITRAN  );
  }


  fprintf(fout,"\n\n# SALT2mu fit results: \n");
  write_fitres_misc(fout);
  

  // ---------------- now write fitted params ----------------

  if ( strlen(INPUTS.sigint_fix) == 0 ) {
    // fitted sigint
    fprintf(fout,"#  %s   = %0.4f  (%i iterations)\n",
	    FITRESULT.PARNAME[IPAR_COVINT_PARAM],
	    FITINP.COVINT_PARAM_FIX, FITRESULT.NFIT_ITER );    
  }
  else {
    // print user specified sigint for each IDSAMPLE
    char *NAME;
    double sigint;
    for(idsample=0; idsample < NSAMPLE_BIASCOR; idsample++ ) {
      NAME   = SAMPLE_BIASCOR[idsample].NAME ;
      sigint = SNDATA_INFO.sigint_fix[idsample]* FITINP.COVINT_PARAM_FIX; 
      fprintf(fout,"#  sigint(%s) = %6.4f   [sigint(user) * %.3f]\n",
	      NAME, sigint, FITINP.COVINT_PARAM_FIX );
    }
    
  }

  double chi2sum_m0 = 0.0 ;
  int    NBIN_m0 = 0 ;
  int    ISM0, NEVT_zFIT_SUM = 0 ;

  for ( n=0; n < FITINP.NFITPAR_ALL ; n++ ) {

    ISFLOAT = FITINP.ISFLOAT[n] ;
    ISM0    = (n >= MXCOSPAR) ; // it's z-binned M0

    // skip fixed cosmo params; keep floated & fixed M0 params 
    // to print clear message about unused z-bins
    if ( ISM0 == 0  && ISFLOAT==0 ) { continue ; } 
      
    VAL = FITRESULT.PARVAL[NJOB_SPLITRAN][n] ;
    ERR = FITRESULT.PARERR[NJOB_SPLITRAN][n] ;
    sprintf(tmpName,"%s", FITRESULT.PARNAME[n]);
    ztxt[0] = 0 ;
    if ( ERR < 0.0 ) { continue ; }

    if ( ISM0 ) { 
      iz    = INPUTS.izpar[n] ;
      VAL = FITRESULT.M0DIF[iz]; 
      NEVT_zFIT_SUM += FITINP.NEVT_zFIT[iz];
      sprintf(tmpName,"%s-<M0avg>", FITRESULT.PARNAME[n] );
      sprintf(ztxt,"(%5.3f < z < %5.3f, N=%d)", 
	      INPUTS.BININFO_z.lo[iz], INPUTS.BININFO_z.hi[iz],
	      FITINP.NEVT_zFIT[iz] ) ;
    }
    else {
      VAL += BLIND_OFFSET(n); // offset cosmo params besides M0
    }

    if ( ISFLOAT ) {
      fprintf(fout,"#  %-14s = %10.5f +- %8.5f  %s \n",
	      tmpName, VAL, ERR, ztxt );
    }
    else {
      fprintf(fout,"#  %-14s  too few events->IGNORED  %s \n",
	      tmpName, ztxt );
    }

    if ( ISM0 && ERR > 0.0 && ISFLOAT ) 
      { NBIN_m0++ ; PULL = VAL/ERR ;  chi2sum_m0 += (PULL*PULL); }

  } // end loop over fit params

  // --------------
  fprintf(fout,"#  %-14s = %12.5f \n", "M0avg", 
	  FITRESULT.AVEMAG0 ); // Jul 8 2013

  fprintf(fout,"#  m0-M0avg chi2/dof = %.1f / %d \n",
	  chi2sum_m0, NBIN_m0-1);

  fprintf(fout,"#  sum_N over m0_[nn] bins: %d  (compare to NSNFIT=%d)\n", 
	  NEVT_zFIT_SUM, FITRESULT.NSNFIT ); // Oct 21 2025

  // ----------


  fprintf(fout," \n");
  int NZwrite = 4; // include this many zM0 bins in COV dump
  printCOVMAT(fout, FITINP.NFITPAR_FLOAT, NZwrite, fnam);

  fflush(fout);

  // print contamination tables if CC prior is used
  if ( INFO_CCPRIOR.USE ) { print_contam_CCprior(fout);  }

  // check option to NOT write each SN to have smaller file
  // with only the fit results
  if ( INPUTS.cutmask_write == -9 ) { 
    fclose(fout);
    fprintf(FP_STDOUT, " Nothing written out  (%d/%d used in fit) \n", 
	   FITRESULT.NSNFIT , NSN_DATA );  fflush(FP_STDOUT);    
    return ;
  }

  // - - - - - - - -
  // re-read each data file

 WRITE_TABLE_ROWS:
  
  // ignore comma in case sntable_cat.py utility is used for HOSTLIB
  // that can have commas in the NBR_LIST column.
  MSKOPT_PARSE_WORDS = 
    MSKOPT_PARSE_WORDS_STRING + MSKOPT_PARSE_WORDS_IGNORECOMMA ;

  indx = NWR  = NLINE = 0;

  nfile = INPUTS.nfile_data;
  for(ifile=0; ifile < nfile; ifile++ ) {

    ptrFile = INPUTS.dataFile[ifile];
    finp  = open_TEXTgz(ptrFile, "rt", 0, &GZIPFLAG, fnam); 

    while ( fgets (line, MXCHAR_LINE, finp) !=NULL  ) {

      if ( line[0] == ' '    ) { continue ; }
      if ( strlen(line) < 3  ) { continue ; }
      if ( commentchar(line) ) { continue ; }

      store_PARSE_WORDS(MSKOPT_PARSE_WORDS,line, fnam);

      // skip if first wd of line is not a valid row key
      get_PARSE_WORD(0, IWD_KEY, KEY, fnam);
      VALID_ROWKEY = 
	( strcmp(KEY,"SN:" )    == 0 ) ||
	( strcmp(KEY,"ROW:")    == 0 ) ||
	( strcmp(KEY,"GAL:")    == 0 ) ;
      if ( !VALID_ROWKEY ) { continue ; }

      if ( cat_only ) {
	// check prescale
	NLINE++ ;
	if ( NLINE % INPUTS.cat_prescale != 0 ) { continue ; }
      }
      else {
	// check cutmask for writing events
	get_PARSE_WORD(0, IWD_CCID, CCID, fnam);
	get_CCIDindx(CCID, &indx) ;      
	cutmask = INFO_DATA.TABLEVAR.CUTMASK[indx]; 
	if ( !keep_cutmask(cutmask)  ) { continue; }
      }

      NWR += write_fitres_line_legacy(indx,ifile, KEY,line,fout);

    }  // end reading line with fgets

    fclose(finp);   
  } // end ifile

  fclose(fout);

  if ( cat_only ) {
    fprintf(FP_STDOUT, " Wrote %d events to cat table.\n", NWR); 
  }
  else if ( cutwin_only ) {
    double fcut = 100.*(double)NWR / (double)NSN_DATA ;
    fprintf(FP_STDOUT, " Wrote %d events passing cutwin_only (%.1f%% of %d input events). \n",
	    NWR, fcut, NSN_DATA );
  }
  else {
    // nominal with BBC fit
    fprintf(FP_STDOUT, " Wrote %d SN  (%d/%d used in fit) \n", 
	   NWR, FITRESULT.NSNFIT , NSN_DATA );
  }
  fflush(FP_STDOUT);


  return ;

} // end of write_fitres_driver_legacy

// ******************************************
// Nov 26 2026: legacy copy of original write_fitres_line (before APPENDCOL refactor)
int write_fitres_line_legacy(int indx, int ifile, char *rowkey, 
		      char *line, FILE *fout) {

  // for input 'ifile' and 'line', write to fout.
  // Note that store_PARSE_WORDS has already been called,
  // so here use get_PARSE_WORDS to retrieve.
  //
  // Each *line is split into words in case different files have
  // different columns.
  //  
  // Nov 14 2020: check for datafile_overrides.
  // Dec 28 2021: pass rowkey to allow for prescaling HOSTLIB
  //
  // Oct 02 2026: increase word size from MXCHAR_VARNAME to 2*MXCHAR_VARNAME
  //              to protect against long NBR_LIST strings

  int NVAR_TOT = OUTPUT_VARNAMES.NVAR_TOT ;  
  int ISTAT = 0 ;
  int  ivar_tot, ivar_file, ivar_word, idsample ;
  bool IS_RECYCLED = false; 
  char word[2*MXCHAR_VARNAME], line_out[MXCHAR_LINE] ;  
  char blank[] = " ";
  char fnam[] = "write_fitres_line_legacy" ;
  int  LDMP = 0 ; // (strstr(line,"3200020316") != NULL ) || (GLOBAL_DEBUG_FLAG > 0);
  // ----------- BEGIN -----------

  if ( LDMP ) {
    GLOBAL_DEBUG_FLAG = 1;
    printf(" xxx %s DUMP ---------------------------------------- \n", fnam);
    printf(" xxx %s: line = '%s' \n", fnam, line);
    fflush(stdout);
  }

  sprintf(line_out,"%s ", rowkey);

  for(ivar_tot=0; ivar_tot < NVAR_TOT; ivar_tot++ ) {
    ivar_file = OUTPUT_VARNAMES.IVARMAP[ifile][ivar_tot];
    ivar_word = ivar_file + 1; // add 1 to skip SN: key
    if ( ivar_word >=0 ) 
      { get_PARSE_WORD(0, ivar_word, word, fnam ); }
    else 
      { sprintf(word,"-9.0"); }

    // Jun 26 2024: check if input file is recycled SALT2mu output
    //  Earlier SALT2mu output started with MU ... then CUTMASK was added ...
    //  so check both.
    if ( IS_APPEND_VARNAME(word) ) { IS_RECYCLED = true; }
    if ( IS_RECYCLED ) { continue; }
    
    if ( LDMP ) {
      printf(" xxx %s: ivar[tot,file,word]=%2d,%2d,%2d  word='%s' \n",
	     fnam, ivar_tot,ivar_file,ivar_word, word); fflush(stdout);
    }

    // Nov 15 2020: check for data override and parshift override
    write_word_override(ivar_tot,  indx, word);
    write_word_parshift(ivar_tot,  indx, word);     

    int n0 = strlen(line_out), n1=strlen(word);
    if ( (n0 + n1) >= MXCHAR_LINE ) {
      print_preAbort_banner(fnam);
      printf("\t line_out = '%s' \n", line_out);
      printf("\t next word to add = '%s' \n", word);
      sprintf(c1err,"len(line_out) + len(word = %d + %d = %d", n0, n1, n0+n1);
      sprintf(c2err,"but MXCHAR_LINE = %d", MXCHAR_LINE);
      errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
    }

    strcat(line_out, word  );  // <== crash here using table-dump mode
    strcat(line_out, blank );
  }

  fprintf(fout,"%s", line_out);
  bool skip_line_append = INPUTS.cat_only || INPUTS.cutwin_only ;
  if ( !skip_line_append ) { write_fitres_line_append_legacy(fout, indx); }

  // for cutwin_only option, append line only with IDSAMPLE
  if ( INPUTS.cutwin_only ) {
    idsample   = INFO_DATA.TABLEVAR.IDSAMPLE[indx]  ;
    fprintf(fout,"   %2d", idsample);
  }

  fprintf(fout,"\n");

  ISTAT = 1;

  //  if ( LDMP ) { debugexit(fnam); }

  return(ISTAT);

} // end write_fitres_line_legacy

// ******************************************
// Nov 26 2026: legacy copy of original write_fitres_line_append
void write_fitres_line_append_legacy(FILE *fp, int indx ) {

  // Oct 17, 2011 R.Kessler
  // append line in fitres file with SALT2mu info corresponding to 
  // this CID.
  // indx is the data index for INFO_DATA.TABLEVAR arrays.
  //
  // Apr 22 2022: mu/mumodel/muerr -> %8.5f format instead of %7.4f
  //              Might be needed later for high-precision tests.
  //
  // Mar 31 2023: add nevt_biascor
  // Apr 02 2025; write muerr_renorm only if INFO_CCPRIOR.USE = True

  bool DO_BIASCOR_MU = (INPUTS.opt_biasCor & MASK_BIASCOR_MU );
  //  bool DO_COVSCALE   = (INPUTS.opt_biasCor & MASK_BIASCOR_MUCOVSCALE) > 0;
  bool DO_COVADD     = (INPUTS.opt_biasCor & MASK_BIASCOR_MUCOVADD) > 0;

  double mu, muerr, muerr_renorm, muerr_raw, muerr_vpec, mumodel, mures, pull;
  double M0DIF, M0ERR ;
  double muBias=0.0, muBiasErr=0.0,  muCOVscale=0.0, chi2=0.0, muCOVadd=0.0 ;
  double fitParBias[NLCPAR] = { 0.0, 0.0, 0.0 } ;
  int    n, cutmask, NWR, NSN_BIASCOR, idsample, izbin, nevt_biascor=0;
  char line[400], word[40] ;	 
  char fnam[] = "write_fitres_line_append_legacy" ;

  // ------------ BEGIN --------------

  n =  indx;

  NSN_BIASCOR =  INFO_BIASCOR.TABLEVAR.NSN_ALL;

  cutmask    = INFO_DATA.TABLEVAR.CUTMASK[n]  ;
  idsample   = INFO_DATA.TABLEVAR.IDSAMPLE[n]  ;
  izbin      = INFO_DATA.TABLEVAR.IZBIN[n]  ;

  //  z        = INFO_DATA.TABLEVAR.zhd[n] ;  
  //  zerr     = INFO_DATA.TABLEVAR.zhderr[n] ;
  mumodel    = INFO_DATA.mumodel[n];
  mu            = INFO_DATA.mu[n] - FITRESULT.SNMAG0; 
  muerr         = INFO_DATA.muerr[n];
  muerr_raw     = INFO_DATA.muerr_raw[n] ; // from LC fit only
  muerr_vpec    = INFO_DATA.muerr_vpec[n] ;
  mures         = INFO_DATA.mures[n] ;
  pull          = INFO_DATA.mupull[n] ;
  M0DIF         = INFO_DATA.M0[n] - FITRESULT.AVEMAG0 ;
  M0ERR         = FITRESULT.M0ERR[izbin];
  chi2          = INFO_DATA.chi2[n] ;

  //  sim_mb   = INFO_DATA.TABLEVAR.SIM_FITPAR[INDEX_d][n] ;
  //  sim_mu   = INFO_DATA.TABLEVAR.SIM_MU[n] ;

  if ( NSN_BIASCOR > 0 ) { 
    nevt_biascor         = INFO_DATA.nevt_biascor[n] ;
    muBias               = INFO_DATA.muBias[n] ;
    muBiasErr            = INFO_DATA.muBiasErr[n] ;

    if ( DO_BIASCOR_MU == false ) {
      fitParBias[INDEX_d]  = INFO_DATA.fitParBias[n][INDEX_d] ;
      fitParBias[INDEX_s]  = INFO_DATA.fitParBias[n][INDEX_s] ;
      fitParBias[INDEX_c]  = INFO_DATA.fitParBias[n][INDEX_c] ;    
    } 
    muCOVscale  = INFO_DATA.muCOVscale[n] ; // applied value
    if ( DO_COVADD ) {  muCOVadd  = INFO_DATA.muCOVadd[n] ; }

  }
  
  if (pull > 99.999) { pull=99.999; }
  
  NWR=0;  line[0] = 0 ;
  sprintf(word, "%d ",    cutmask);       NWR++ ; strcat(line,word);
  sprintf(word, "%8.5f ", mu     );       NWR++ ; strcat(line,word);
  sprintf(word, "%8.5f ", mumodel);       NWR++ ; strcat(line,word);
  sprintf(word, "%8.5f ", muerr  );       NWR++ ; strcat(line,word);

  if ( INFO_CCPRIOR.USE && !SUBPROCESS.USE ) {
    // Jun 21 2021: beware that muerr_renorm is not malloced or filled
    //     for SUBPROCESS   
    muerr_renorm  = INFO_DATA.muerr_renorm[n];
    sprintf(word, "%7.4f ", muerr_renorm ); NWR++ ; strcat(line,word);

  }
  sprintf(word, "%7.4f ", muerr_raw );    NWR++ ; strcat(line,word);
  sprintf(word, "%7.4f ", muerr_vpec );   NWR++ ; strcat(line,word);
  sprintf(word, "%7.4f ", mures  );       NWR++ ; strcat(line,word);
  sprintf(word, "%6.3f ", pull   );       NWR++ ; strcat(line,word);
  sprintf(word, "%7.4f ", M0DIF  );       NWR++ ; strcat(line,word);
  sprintf(word, "%7.4f ", M0ERR  );       NWR++ ; strcat(line,word);
  sprintf(word, "%.2f ",  chi2   );       NWR++ ; strcat(line,word);

  if ( INFO_CCPRIOR.USE ) { 
    sprintf(word,"%.3e ", INFO_DATA.probcc_beams[n]);  NWR++; 
    strcat(line,word);
  }

  if ( NSN_BIASCOR > 0 ) {

    sprintf(word, "%4d ",   nevt_biascor ); NWR++ ; strcat(line,word);
    sprintf(word, "%6.4f ", muBias );       NWR++ ; strcat(line,word);
    sprintf(word, "%6.3f ", muBiasErr );    NWR++ ; strcat(line,word);
    if ( DO_BIASCOR_MU == false ) {
      sprintf(word,"%6.4f ", fitParBias[INDEX_d]); NWR++; strcat(line,word);
      sprintf(word,"%6.3f ", fitParBias[INDEX_s]); NWR++; strcat(line,word);
      sprintf(word,"%6.4f ", fitParBias[INDEX_c]);  NWR++; strcat(line,word);
    }
    sprintf(word, "%6.3f ", muCOVscale ) ;    NWR++ ; strcat(line,word);
    if ( DO_COVADD ) {
      sprintf(word, "%6.4f ", muCOVadd ) ;    NWR++ ; strcat(line,word);
    }
    sprintf(word, "%d "   , idsample ) ;      NWR++ ; strcat(line,word);
    sprintf(word, "%2d "  , izbin ) ;         NWR++ ; strcat(line,word);

  }

  
  fprintf(fp,"%s", line);
  fflush(fp);

  if ( NWR != NVAR_APPEND ) {
    sprintf(c1err,"Expected to write NVAR_APPEND=%d SALT2mu variables",
	    NVAR_APPEND);
    sprintf(c2err,"but wrote only %d variables.", NWR);
    errlog(FP_STDOUT, SEV_FATAL, fnam, c1err, c2err); 
  }

  return ;

} // end of write_fitres_line_append_legacy
 

#endif


