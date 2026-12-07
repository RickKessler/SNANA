/*******************************************************
     Created by R.Kessler    

     Defines:
      - Generic tools to read input from file
      - error handling routines
      - physical constants.


********************************************************/


#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <stdbool.h>
#include <unistd.h>
#include <time.h>
#include <math.h>
#include <ctype.h>
#include <glob.h>
#include <fcntl.h>
#include <zlib.h>

#include "sndata.h"

#include "sntools_gridmap.h"
#include "sntools_genGauss_asym.h"
#include "sntools_genExpHalfGauss.h"


#define DEBUG_RDSPEC 0 // temp debug flag

// --------------------------------------------------
//#define  SNANA_VERSION_CURRENT  "v11_04p"   
#define  SNANA_VERSION_CURRENT  GIT_SNANA_VERSION  // Dec 2 2022

//#define  ONE_RANDOM_STREAM  // enable this for Mac (D.Jones, July 2020)
//#define  MACOS              // another MAC OS option, D.Jones, Sep 2020

// Nov 28 2022 include: flag to include calls to legacy fortran code.
//    This flag is to isolate code for future removal.
//#define USE_KCOR_FORTRAN

#define KEYNAME_DOCANA_REQUIRED   "DOCUMENTATION:"
#define KEYNAME2_DOCANA_REQUIRED  "DOCUMENTATION_END:"
#define OPENMASK_VERBOSE        1  // see snana_openTextFile
#define OPENMASK_REQUIRE_DOCANA 2  // see snana_openTextFile
#define OPENMASK_IGNORE_DOCANA  4  // see snana_openTextFile
#define MXLINE_DOCANA         500  // max number of DOCANA lines

// default cosmo params from Planck 2018 (https://arxiv.org/abs/1807.06209)
#define OMEGA_MATTER_DEFAULT   0.315
#define OMEGA_LAMBDA_DEFAULT   0.685
#define w0_DEFAULT            -1.0
#define wa_DEFAULT             0.0
#define H0_SALT2            70.0    // km/s/Mpc : tied to SALT2 training
#define H0_MLCS             65.0    // km/s/Mpc : tied to MLCS training
#define H0_SH0ES           74.03  // 1903.07603 (Riess 2019)

#define H0_Planck          67.4   // 1807.06209 (Planck 2018)
#define H0err_Planck        0.5   // 1807.06209 (Planck 2018)
#define rd_Planck         147.05  // Integral of c_s/H(z)
#define rderr_Planck       0.30

#define LIGHT_km  2.99792458e5      // speed of light (km/s)
#define LIGHT_A   2.99792458e18     // speed of light (A/s)
#define PLANCK    6.6260755e-27     // Planck constant (erg s)
static const double hc = (LIGHT_A * PLANCK);
#define PC_km     3.085678e13       // parsec (km)
#define FNU_AB    3.631E-20         // flat Fnu for AB, erg/cm^2*s*Hz

#define TWOPI     2.0*3.141592653589793238462643383279
static const double RADIAN  = (TWOPI / 360.0) ; 
#define ZAT10PC    2.335e-9         // redshift at 10pc (H0=70)
#define ZMAX_SNANA     10.0        // max snana redshift, Sept 9, 2022
#define PSFMAX_SNANA   10.0      // max allowed PSF, FWHM, arcsec (Oct 2026, for ATLAS)
#define MXLAMBIN_SNANA 8000      // max number of wave bins (SED, filters ...) # RP edited Jul 21, 2026

#define COMMA      ","              // to split comma-sep strings
#define COLON      ":"              // to split colon-sep strings
#define PERCENT    "%"              // idem for %-sep strings
#define PLUS       "+"
#define MINUS      "-"
#define STAR       "*"
#define DOT        "."
#define VERT_BAR   "|"
#define ALL        "ALL"
#define ALLFIELDS  "ALLFIELDS"

// from Planck 2018 (installed June 8 2020)
#define  CMBapex_l  (double)264.031    // deg (galactic coords !!!)
#define  CMBapex_b  (double)48.253     // deg
#define  CMBapex_v  (double)369.82    // km/sec
#define  COORDSYS_EQ    "eq"          // arg for zhelio_zcmb_translator
#define  COORDSYS_GAL   "gal"
#define  COORDSYS_J2000 "J2000"

#define FWHM_SIGMA_RATIO  2.3548    // FWHM/sigma for Gaussian
#define TEN        (double)10.0
#define LNTEN      (double)2.30259  // ln(10)

#define REJECT_FLAG    -1
#define ACCEPT_FLAG    +1
#define ERROR          -1  // use these as return args for int functions
#define SUCCESS        +1
#define NULLINT        -9
#define NULLFLOAT      -9.0
#define NULLDOUBLE     (double)-9.0
#define NULLSTRING     "NULL"
#define NODOUBLE       (double)1.7777E14
#define NOFLOAT        (float)1.7777E14
#define NOINT          555444333
#define BLANK_STRING   ""
#define NOTSET_STRING  "NOTSET" // init str pointers to avoid compile error
#define NULLTYPE    0   // SN type with no TYPE in data base.
#define FIELD_NONAME     "VOID"  // avoid using 'NULL' to avoid python problem.
#define UNKNOWN_STRING   "UNKNOWN" 

#define INDEX_NOTSATURATE 0
#define INDEX_SATURATE    1
#define FLUXCALERR_SATURATE 1.0E8
#define MAG_SATURATE   -7.0   // saturated mag
#define MAG_ZEROFLUX   99.0   // expect flux=0 (e.g., pre-explosion)
#define MAG_NEGFLUX   128.0   // fluctuation results in flux < 0
#define MAG_UNDEFINED 666.0   // model mag wave-range doesn't cover filter
#define MAGERR_UNDEFINED 9.0
#define FLUX_UNDEFINED  -9.0  // undefined model flux
#define HOSTLIB_SNPAR_UNDEFINED    -9999.0 
#define HOSTLIB_IGAL_UNDEFINED     -9999
#define HOSTLIB_PROPERTY_UNDEFINED -9999.0    // Feb 10 2022

#define MODEL_STRETCH  1 // single-stretch (use rise/fall fudges for 2-stretch)
#define MODEL_MLCS2k2  3  // MLCS2k2 (Riess, Suarab, Hubert)
#define MODEL_SNOOPY   4  // dm15 model from C.Burns et al, 2011
#define MODEL_S11DM15  5  // hybrid-DM15 model for psnid, Sako et al, 2011
#define MODEL_SALT2    6  // SALT-II model
#define MODEL_SALT3    9  // reserve index for SALT3 if needed
#define MODEL_SIMSED   7  // set of SED sequences (e.g., sim-explosion models)

// for these python "PySEDMODEL" models, also need to update MODEL_NAME_XXX
// in sndata.h (needed for I/O)
#define MODEL_BYOSED     8  // python build-your-own SED model
#define MODEL_SNEMO      9  // python SNEMO from SNFactory (Sep 2020)
#define MODEL_BAYESN    13  // C-code BayeSN (Oct 2022) ... NOT python
#define MODEL_PYBAYESN  14  // Python BayeSN (Nov 2021)
#define MODEL_AGN       15  // Python AGN (Sep 2022)

#define MODEL_NON1ASED   10  // obs-frame NONIA from SED
#define MODEL_NON1AGRID  11  // obs-frame NONIA from mag-grid (Mar 2016)
#define MODEL_LCLIB      12  // light curve library (July 2017)
#define MODEL_FIXMAG     20  // constant/fixed mag (default is mag=20)
#define MODEL_RANMAG     21  // constant/fixed mag per LC, random each event
#define MODEL_SIMLIB     22  // use MAGOBS column of SIMLIB
#define MXMODEL_INDEX    40
#define PATH_SNDATA_SIM_LIST  "PATH_SNDATA_SIM.LIST"

#define KEYSOURCE_FILE 1 // moved from snlc_sim.h on June 24th 2021
#define KEYSOURCE_ARG  2

// keep this in sync with the fortran FILTDEF_STRING
#define FILTERSTRING_DEFAULT  " ugrizYJHK UBVRIXy0123456789 abcdef ACDEFGLMNOPQSTWZ hjklmnopqstvwx" 

// [moved from sntools_kcor.h on Nov 17 2022]
#define MASK_FRAME_REST 1
#define MASK_FRAME_OBS  2
#define OPT_FRAME_REST  0   // bit or index
#define OPT_FRAME_OBS   1   // idem
#define STRING_FRAME_OBS   "OBS"
#define STRING_FRAME_REST  "REST"

#define PRIVATE_MODELPATH_NAME "SNANA_MODELPATH"  // name of optional env

#define PARNAME_EBV "EBV"
#define PARNAME_AV  "AV"
#define PARNAME_RV  "RV"

// define time-unit strings for print_elapsed_time()
#define UNIT_TIME_SECOND  "second"
#define UNIT_TIME_MINUTE  "minute"
#define UNIT_TIME_HOUR    "hour"

#define STRING_CPUTIME_INIT        "CPUTIME_INITIALIZE"
#define STRING_CPUTIME_PROC_ALL    "CPUTIME_PROCESS_ALL"
#define STRING_CPUTIME_PROC_RATE   "CPUTIME_PROCESS_RATE"
#define STRING_CPUTIME_READ_RATE   "CPUTIME_READ_RATE"

// Feb 2025: define a few required YAML keys for communication with submit_batch_jobs
#define YAMLKEY_ABORT_IF_ZERO  "ABORT_IF_ZERO"
#define YAMLKEY_BAD_OUTPUT     "BAD_OUTPUT" 

// generic process flags for INIT, UPDATE, END
#define  FLAG_PROCESS_INIT     1  
#define  FLAG_PROCESS_UPDATE   2  
#define  FLAG_PROCESS_END      3  

char FILTERSTRING[MXFILTINDX] ;

// define variables for random number list
#define MXLIST_RAN      4  // max number of lists for stream0
#define MXSTORE_RAN  1001  // size of RANLIST per event; avoid harmonics with submit_batch
#define MXSTREAM_RAN    2  // max number of independent streams
#define BUFSIZE_RAN   256

struct {
  int     NSTREAM ; // number of srandom streams (legacy is 1)
  double  RANSTORE[MXLIST_RAN+1][MXSTORE_RAN] ;
  int     NLIST_RAN;         // Number of lists
  int     NSTORE_RAN[MXLIST_RAN+1] ;
  double  RANFIRST[MXLIST_RAN+1], RANLAST[MXLIST_RAN+1]; // for syncing.

  // for multi-stream randoms
  // xxx random_data_def ranStream[MXSTREAM_RAN];

#ifdef MACOS
  struct random_data { int someInteger; };  // from D.Jones, Sep 2020
#endif

  struct random_data  ranStream[MXSTREAM_RAN];
  char stateBuf[MXSTREAM_RAN][BUFSIZE_RAN];

  // wrap-around stats for how often each random is re-used.
  int    NCALL_fill_RANSTATs;
  double NWRAP_MIN[MXLIST_RAN+1] ;
  double NWRAP_MAX[MXLIST_RAN+1] ;
  double NWRAP_AVG[MXLIST_RAN+1] ;
  double NWRAP_RMS[MXLIST_RAN+1] ;
  double NWRAP[MXLIST_RAN+1] ;
  double NWRAP_SUM[MXLIST_RAN+1] ;
  double NWRAP_SUMSQ[MXLIST_RAN+1] ;

} GENRAN_INFO ;


// errsmsg parameters
#define MXCHAR_MSGERR 200
char c1err[MXCHAR_MSGERR+20];   // for kcorerr utility
char c2err[MXCHAR_MSGERR+20];   // for kcorerr utility
char BANNER[200];
int  EXIT_ERRCODE;  // program error code set by program (Jan 2019)

#define MXARGV 200  // 100->200 Apr 18 2022
int  NARGV_LIST;
char *ARGV_LIST[MXARGV];
int  USE_ARGV_LIST[MXARGV];  // 1 => line arg was used, 0=> not used.

// ---------
// generic DUMP_STRING for any function
#define MXCID_DUMP 10
#define DUMPFLAG_noABORT    1
#define DUMPFLAG_withABORT  2
struct {
  char  FUNNAME[80] ; // name of funtion to dump
  int   NCID ;        // number of CIDs to dump
  char  CCIDLIST[MXCID_DUMP][40];
  int   NFILT;
  char  FILTLIST[MXFILTINDX];
  int   ABORTFLAG ;  // 1 --> abort after dumping all CIDLIST

  double MJDRANGE[2] ;

  // number of DONE filters per CID
  int NFILT_DONE[MXCID_DUMP] ;

} DUMP_STRING_INFO ;

// Store GaussIntegrals from 0 to x
struct {
  int    INIT_FLAG;
  int    NBIN_XMAX ;
  double XMAX;
  double XMAX_LIST[MXSTORE_RAN];
  double GINT_LIST[MXSTORE_RAN];
} GAUSS_INTEGRAL_STORAGE ;

// variables for Landolt transformations (UBVRI,BX)
#define NFILT_LANDOLT 6
double LANDOLT_MAGPRIMARY[6];     // UBVRI,X synthetic mag for primary ref
double LANDOLT_COLOR_VALUE[6];   // Marriner's k0 - k4
double LANDOLT_COLOR_ERROR[6];   // errors on above


// offsets for quickly reducing n-dim indices to 1d-index
#define MXMAP_1DINDEX 200 // max number of 1d index maps to store
#define MXDIM_1DINDEX 10  // max number of dimenstions


int OFFSET_1DINDEX[MXMAP_1DINDEX][MXDIM_1DINDEX] ;
int NPT_PERDIM_1DINDEX[MXMAP_1DINDEX][MXDIM_1DINDEX] ;


// Feb 2021; define structure to enable python-like dictionary
typedef struct STRING_DICT_DEF {
  char STRING[100];     // original string to parse
  char NAME[60] ;       // name of dictionary
  int  N_ITEM;          // number of items to store
  int  MAX_ITEM;        // max number of items
  char **STRING_LIST ;  // list of string-item names
  double *VALUE_LIST ;  // double value for each string

  // if string is same as LAST_STRING, return LAST_VALUE;
  // this avoids looping thru lists of string-matching.
  char   LAST_STRING[60] ;
  double LAST_VALUE ;

} STRING_DICT_DEF ;


// define table info corresponding to hash storage
struct {
  int  NVAR, *IVAR_TABLE;
  char   **VARNAME_LIST; // table var name vs. ivar
  double **VAL_LIST;     // table value vs. ivar and isn
  char   ***STR_LIST;    // string vs. ivar and isn (Jan 2025)
  int    *ICAST;         // cast per ivar (Jan 2025)
} HASH_STORAGE;



// Mar 2019: define user-input polynomial typedef with arbitrary order.
#define MXORDER_GENPOLY 20
typedef struct  {
  int ORDER;       // 2 -> 2nd order -> a + b*x + c*x^2
  double COEFF_RANGE[MXORDER_GENPOLY][2]; // range for each coeff.
  char   STRING[160]; // string that was parsed to get COEFF_RANGEs
  char   VARNAME[40]; // optional variable name
} GENPOLY_DEF ;



// Feb 2020: structure to handle correlated randoms using Cholesky decomp
typedef struct {
  int    MATSIZE;      // matrix size along each dimension
  double *COVMAT1D ;   // user-input COV matrix
  double **CHOLESKY2D; // Cholesky decomp matrix used to get correlated ran
  //  gsl_matrix_view chk; // internal matrix
} CHOLESKY_DECOMP_DEF ;


#define MXFILT_REMAP 20
struct  {
  int  NMAP ;
  char MAPSTRING[MXFILT_REMAP][20] ;
  int  IFILTOBS_MAP[MXFILTINDX] ;  // ifiltobs_orig -> ifiltobs_remap
  int  IFILT_MAP[MXFILTINDX] ;     // ifiltobs_orig -> ifilt_remap
} FILTER_REMAP  ;


// structure to hold warnings for old/obsolete inputs that should
// be replaced.
struct {
  int  NWARN ;
  char VARNAME_OLD[20][80];  // [iwarn][lenvarname]
  char VARNAME_NEW[20][80];  // [iwarn][lenvarname]
} OLD_INPUTS;


#define ADDBUF_PARSE_WORDS     15000
#define MXCHARWORD_PARSE_WORDS MXPATHLEN+200 // MXCHAR per word
#define MXCHARLINE_PARSE_WORDS 2000      // max chars per line
#define MXWORDLINE_PARSE_WORDS  700      // max words per line
#define MXWORDFILE_PARSE_WORDS 2000000   // max words to parse in a file

#define MXWORDLINE_FLUX       10  // max words per line in SED file
#define MXCHARLINE_FLUX      120  // max char per line to read from SED

#define MSKOPT_PARSE_WORDS_FILE    1   // parse words in a file
#define MSKOPT_PARSE_WORDS_STRING  2   // parse string
#define MSKOPT_PARSE_WORDS_IGNORECOMMA    4  // parse blank space; ignore comma
#define MSKOPT_PARSE_WORDS_IGNORECOMMENT  8  // ignore after comment char
#define MSKOPT_PARSE_WORDS_FIRSTLINE     16  // read only 1st line only
#define LANGFLAG_PARSE_WORDS_C  0  // PARSE_WORDS language flag for C

struct {
  char  FILENAME[MXPATHLEN];
  int   BUFSIZE ;
  int   NWD;
  char **WDLIST;
  bool  DEBUG_FLAG;
} PARSE_WORDS ;


struct {
  int NFILE;
  char **FILE_NAMES;
} GLOB_LIST;

#define MXLIST_STRING_UNIQUE  200
#define MXLIST_KEY_UNIQUE    1000  // for key-dump only
#define STRINGMATCH_INIT      "INIT"
#define STRINGMATCH_KEY_DUMP  "KEY_DUMP"
struct {
  int  NLIST;
  char SOURCE_of_STRING[200]; // for messages
  char STRING[MXLIST_STRING_UNIQUE][60];  // list of uniqe strings
  int  NFOUND_STRING[MXLIST_STRING_UNIQUE];  // number of times each str found


  bool DUMPKEY_FLAG ;
  int  NKEY; // number of unique keys stored for dump
  char *KEY[MXLIST_KEY_UNIQUE] ;

} STRING_UNIQUE ;

struct {
  int     LAST_NOBS ;  // to know when a new malloc is needed.
  double *TLIST_SORTED, *MAGLIST_SORTED, *FLUXLIST_SORTED ;
  int    *INDEX_SORT;
} LCWIDTH ;


#define OPTMASK_SETPKMJD_FLUXMAX   8 // naive max flux
#define OPTMASK_SETPKMJD_FLUXMAX2 16 // Fmax-clump method, wgt=1 per obs
#define OPTMASK_SETPKMJD_FLUXMAX3 32 // idem, with wgt=log(SNR) per obs
#define OPTMASK_SETPKMJD_TRIGGER  64 // return MJD_TRIGGER

struct {
  int    OPTMASK;
  double SNRCUT, SNRCUT_BACKUP;
  double MJDWIN ;
} INPUTS_OBS_atFLUXMAX ;

struct {
  int MASK_SNCUT_REQUIRE;
  int    N_TREST_RANGE;      // number of Trest ranges to check
  int    NOBS_LIST[10];      // NOBS required per TREST range
  float TREST_LIST[2][10];  // list of TREST ranges
} SNCUT_NOBS_TREST;

#define MXFILE_ENVreplace 100
struct {
  int   NFILE;
  char  FILENAME_ORIG[MXFILE_ENVreplace][MXPATHLEN];
  char  FILENAME_ENVreplace[MXFILE_ENVreplace][MXPATHLEN];
}  ENVreplace_store;


#define MXVAR_WRITE_EPOCH_LIST 8
#define CUTMODE_REJECT -1
#define CUTMODE_ACCEPT +1
#define CUTTYPE_BITMASK 1
#define CUTTYPE_WINDOW  2
struct {
  FILE   *FP_OUT;
  int    NVAR;  // number of variables to apply cut
  char   VARNAME[MXVAR_WRITE_EPOCH_LIST][40] ;
  char   VARNAMES_LIST[200]; //
  double CUTWIN[MXVAR_WRITE_EPOCH_LIST][2] ;
  int    CUTMODE[MXVAR_WRITE_EPOCH_LIST] ;   // accept or reject
  int    CUTTYPE[MXVAR_WRITE_EPOCH_LIST] ;   // window or bit-mask

  char ROWKEY[20]; // REJECT: or ACCEPT:
  int  CUTMASK_ALL ; // cutmask if all cuts are satisfied

  int  NEPOCH_ALL ;    // number of epochs tested
  int  NEPOCH_WRITE ;  // number of epochs written
  int  NEPOCH_CUTFAIL[MXVAR_WRITE_EPOCH_LIST]; // NFAIL per cut
  int  NEPOCH_CUTFAIL_ONLY[MXVAR_WRITE_EPOCH_LIST]; // idem, only cut

} WRITE_EPOCH_LIST ;



// ##############################################################
//
//     functions
//
// ##############################################################


void  print_elapsed_time(time_t t0, char *comment, char *unit);
void  print_cputime(time_t t0, char *comment, char *unit, int nevt);
void  print_cputime__(long long int *t0, char *comment, char *unit, int *nevt);

double smooth_stepfun(double sep, double sepmax);

void write_epoch_list_init(char *outFile);
void write_epoch_list_addvar(char *varName, double *CUTWIN, char *CUTMODE);
void write_epoch_list_exec(char *CID,double MJD,char *BAND, double *VALUES);
void write_epoch_list_summary(void);

void write_epoch_list_init__(char *outFile);
void write_epoch_list_addvar__(char *varName, double *CUTWIN, char *CUTMODE);
void write_epoch_list_exec__(char *CID,double *MJD,char *BAND,double *VARLIST);
void write_epoch_list_summary__(void);

void catVarList_with_comma(char *varList, char *addVarName);
void catVarList_with_sep(char *varList, char *addVarName, char *sep);

void init_Cholesky(int OPT, CHOLESKY_DECOMP_DEF *DECOMP ) ;
void getRan_GaussCorr(CHOLESKY_DECOMP_DEF *DECOMP,
		      double *RanList_noCorr, double *RanList_corr);

void INIT_SNANA_DUMP(char *STRING);
int  CHECK_SNANA_DUMP(char *FUNNAME, char *CCID, char *BAND, double MJD );
void ABORT_SNANA_DUMP(void) ;

void init_snana_dump__(char *STRING);
int  check_snana_dump__(char *FUNNAME, char *CCID, char *BAND, double *MJD);
void abort_snana_dump__(void);

// ---- utility to REMAP filters for tables -----
void FILTER_REMAP_INIT(char *remapString, char *VALID_FILTERLIST,
		       int *NFILT_REMAP,
		       int *IFILTLIST_REMAP, char *FILTLIST_REMAP);
void FILTER_REMAP_FETCH(int IFILTOBS_ORIG,
			int *IFILTOBS_REMAP, int *IFILT_REMAP);

void filter_remap_init__(char *remapString, char *VALID_FILTERLIST,
			 int *NFILT_REMAP,
			 int *IFILTLIST_REMAP, char *FILTLIST_REMAP);

void filter_remap_fetch(int *IFILTOBS_ORIG,
			int *IFILTOBS_REMAP, int *IFILT_REMAP);

int intrac_() ;  // needed by fortran minuit

void get_SNANA_VERSION(char *snana_version); // Dec 2017
void get_snana_version__(char *snana_version);

float get_SNANA_VERSION_FLOAT(char *snana_version); // Oct 2020
float get_snana_version_float__(char *snana_version);

bool correct_sign_vpec_data(char *snana_version_data);
bool correct_sign_vpec_data__(char *snana_version_data);

void print_full_command(FILE *fp, int argc, char** argv);
void print_KEYwarning(int ISEV, char *key_old, char *key_new);
void print_mask_comment(FILE *FP, int OPTIONS_MASK, int MASK, char *COMMENT);

void set_FILTERSTRING(char *FILTERSTRING) ;
void set_EXIT_ERRCODE(int ERRCODE);
void set_exit_errcode__(int *ERRCODE);

int  IGNOREFILE(char *fileName);
int  ignorefile_(char *fileName);

int strcmp_ignoreCase(char *str1, char *str2) ;
int strcmp_ignoregz(char *str1, char *str2) ;


// data functions
void clr_VERSION ( char *version, int prompt );  // remove old *version files
int init_VERSION ( char *version);  // init VERSION_INFO struct
int init_SNPATH(void);
int init_SNDATA_EVENT(void) ;  // init SNDATA struct (for each event)
int init_SNDATA_GLOBAL(void); // init SNDATA globals (one-time init)
void set_SNDATA_FILTER(char *filter_list);
void init_SNDATA_HOSTGALz(HOSTGALz_DEF *HOSTGALz, int igal, int MXBIN, 
			  char *SUFFIX_z, char *SUFFIX_val, char *SUFFIX_val2) ;
void dump_SNDATA_HOSTGALz(HOSTGALz_DEF *HOSTGALz, int igal, char *callFun) ;
void get_SNDATA_HOSTGAL_PREFIX(int igal, char *PREFIX, char *PREFIXz);
int  NZ_HOSTGALz(int MXBIN, float *Z_LIST, char *CCID);
bool ISVAR_HOSTGALz(char *VARNAME);
void compute_implicit_percentiles(int NBIN_TOT, int NBIN_VALID, double *PCT_LIST);

void init_GENSPEC_GLOBAL(void) ;
void init_GENSPEC_EVENT(int ISPEC, int NBLAM);
void malloc_GENSPEC(int opt, int ispec, int NBLAM); 
void print_IS_MALLOC(char *callFun, int ispec, int NBLAM) ; // xxx delete after debug

void ld_null(float *ptr, float value);

int ISMODEL_SNIa(int MODEL_INDEX);
int ismodel_snia(int *MODEL_INDEX);


int rd_sedFlux( char *sedFile, char *sedcomment,
		double DAYrange[2], double LAMrange[2],
		int MXDAY, int MXLAM, int OPTMASK,
		int *NDAY, double *DAY_LIST, double *DAY_STEP,
		int *NLAM, double *LAM_LIST, double *LAM_STEP,
		double *FLUX_LIST, double *FLUXERR_LIST, int *nflux_nan );

int  PARSE_FILTLIST(char *filtlist_string, int *filtlist_array );

void update_covMatrix(char *name, int OPTMASK, int MATSIZE,
		      double (*covMat)[MATSIZE], double EIGMIN, int *istat_cov);
void update_covmatrix__(char *name, int *OPTMASK, int *MATSIZE,
			double (*covMat)[*MATSIZE], double *EIGMIN,
			int *istat_cov ) ;

int  store_PARSE_WORDS(int OPT, char *FILENAME, char *callFun);
void malloc_PARSE_WORDS(int NWD);
void get_PARSE_WORD(int langFlag, int iwd, char *word, char *callFun );
void get_PARSE_WORD_INT(int langFlag, int iwd, int   *i_val, char *callFun );
void get_PARSE_WORD_FLT(int langFlag, int iwd, float *f_val, char *callFun );
void get_PARSE_WORD_NFLT(int langFlag, int NFLT, int iwd, float *f_val, char *callFun );
void get_PARSE_WORD_NFILTDEF(int langFlag, int iwd, float *f_val, char *callFun);

void get_PARSE_WORD_DBL(int langFlag, int iwd, double *d_val, char *callFun );
void get_parse_word__(int *langFlag, int *iwd, char  *word, char *callFun );
void get_parse_word_int__(int *langFlag, int *iwd, int   *i_val, char *callFun );
void get_parse_word_flt__(int *langFlag, int *iwd, float *f_val, char *callFun );
void get_parse_word_dbl__(int *langFlag, int *iwd, double *d_val, char *callFun );

unsigned long long int hash(const char *word) ;

void malloc_HASH_STORAGE(int NVAR);
void malloc_HASH_STORAGE2(int IVAR, char *VARNAME, int ICAST, int NCID, int ISNOFF) ;
int  match_cidlist_init(char *fileName, int *OPTMASK, char *varList_store);
int  match_cidlist_init__(char *fileName, int *OPTMASK, char *varList_store);

int  match_cidlist_exec(char *cid);
int  match_cidlist_exec__(char *cid);

void match_cidlist_parval(int isn_match, char *varName, int abort_flag,
			  double *dval, char *cval);
void match_cidlist_parval__(int *isn_match, char *varName, int *abort_flag,
			    double *dval, char *cval);

void   init_GENPOLY(GENPOLY_DEF *GENPOLY);
void   parse_GENPOLY(char *stringPoly, char *varName,
		     GENPOLY_DEF *GENPOLY, char *callFun );
double eval_GENPOLY(double VAL, GENPOLY_DEF *GENPOLY, char *callFun);
void   copy_GENPOLY(GENPOLY_DEF *GENPOLY_IN, GENPOLY_DEF *GENPOLY_OUT);
void   print_GENPOLY(GENPOLY_DEF *GENPOLY);

void parse_multiplier(char *inString, char *key, double *multiplier);
void check_uniform_bins(int NBIN, double *VAL, char *comment_forAbort);
void check_argv(void);
void check_arg_len(char *keyName, char *arg, int MXLEN) ;
void check_EOF(FILE *fp, char *file_name, char *fun_name, int nline_read) ;
void check_file_pointer(FILE *fp, char *file_name, char *mode, char *callFun);
void check_malloc_pointer(void *ptr, char *varname, char *callFun);

double NoiseEquivAperture(double PSFSIG1, double PSFSIG2, double PSFratio);
double noiseequivaperture_(double *PSFSIG1, double *PSFSIG2, double *PSFratio);



int fluxcal_SNDATA ( int iepoch, double zp_fluxcal, char *magfun, int opt ) ;
double asinhinv(double mag, double zp_fluxcal, int ifilt);

double pressure_atmos(double h);

int   Landolt_ini(int opt, float *mag, float *kshift);
int   landolt_ini__(int *opt, float *mag, float *kshift);
int   Landolt_convert(int opt, double *mag_in, double *mag_out);
int   landolt_convert__(int *opt, double *mag_in, double *mag_out);

// errmsg" utilities
void  tabs_ABORT(int NTAB, char *fileName, char *callFun);
void  missingKey_ABORT(char *key, char *file, char *callFun) ;
void  legacyInput_abort(char *callFun,  char *typeInput, char *legacyName, char *newName) ;

void  errlog ( FILE *fp, int  isev, char *fnam, char *msg1, char *msg2 );
void  errmsg ( int  isev, int iprompt, char *fnam, char *msg1, char *msg2 );
void  errmsg_( int *isev,int *iprompt, char *fnam, char *msg1, char *msg2 );
void  concat_callfun_plus_fnam(char *callFun, char *fnam, char *fnam_concat);

void  prompt(char *msg) ;
void  madend(FILE *fp, int flag);   // indicates bad end of program
void  happyend(void) ;    // happy end of program
void  parse_err ( char *infile, int NEWMJD, char *keyword );
void  print_preAbort_banner(char *fnam);
void  print_preabort_banner__(char *fnam);

void  warn_oldInputs(char *varName_old, char *varName_new);
void  warn_oldinputs__(char *varName_old, char* varName_new) ;

void  checkval_I(char *varname, int nval,
		 int *iptr, int imin, int imax, char *callFun );
void  checkval_F(char *varname, int nval,
		 float *fptr, float fmin, float fmax, char *callFun  );
void  checkval_D(char *varname, int nval,
		 double *dptr, double dmin, double dmax, char *callFun  );

void  checkval_i__(char *varname, int *nval,
		   int *iptr, int *imin, int *imax, char *callFun  );


void  checkArrayBound(int i, int MIN, int MAX,
		      char *varName, char *comment, char *funName);
void  checkArrayBound_(int *i, int *MIN, int *MAX,
		       char *varName, char *comment, char *funName);

void  check_magUndefined(double mag, char *varName, char *callFun );
void  checkStringUnique(int MAX, char *string, char *msgSource, char *callFun);
bool  NstringMatch(int MAX, char *string, char *key);
bool  uniqueMatch(char *string, char *key);
int   uniqueOverlap(char *string, char *key);
int   keyMatch(char *string, char *key, char *keySuffix_optional);
bool  keyMatchSim(int MXKEY, char *KEY, char *WORD, int keySource);
void  dumpUniqueKey(char *key) ;

int   ivar_matchList(char *varName, int NVAR, char **varList);
int   match_cid_hash(char *cid, int ilist, int isn);
int   match_cid_hash__(char *cid, int *ilist, int *isn);

void read_VARNAMES_KEYS(FILE *fp, int MXVAR, int NVAR_SKIP, char *callFun,
			int *NVAR, int *NKEY, int *UNIQUE, char **VARNAMES );

void read_YAML_VALS(char *fileName, char *key_list, char *key_stop, char *callFun, 
		    double *val_list);
void read_yaml_vals__(char *fileName, char *key_list, char *key_stop, char *callFun, 
		      double *val_list);

unsigned int *CIDMASK_LIST;  int  MXCIDMASK, NCIDMASK_LIST ;
int  exec_cidmask(int mode, int CID);
int  exec_cidmask__(int *mode, int *CID);
void test_cidmask(void) ;

void load_PySEDMODEL_CHOICE_LIST(void) ;

// parameters for errmsg utility
#define SEV_INFO   1  // severity flag => give info
#define SEV_WARN   2  // severity flag => give warning
#define SEV_ERROR  3  // severity flag => error
#define SEV_FATAL  4  // severity flag => abort program
#define EXIT_ERRCODE_KCOR           10
#define EXIT_ERRCODE_SIM            11
#define EXIT_ERRCODE_SALT2mu        12
#define EXIT_ERRCODE_combine_fitres 13
#define EXIT_ERRCODE_sntable_dump   14
#define EXIT_ERRCODE_wfit           15
#define EXIT_ERRCODE_merge_root     16
#define EXIT_ERRCODE_UNKNOWN        99

// define old useful functions for reading/parsing input file
void  readint(FILE *fp, int nint, int *list) ;
void  readlong(FILE *fp, int nint, long long *list) ;
void  readfloat(FILE *fp, int nint, float *list);
void  readdouble(FILE *fp, int nint, double *list);
void  readchar(FILE *fp, char *clist) ;

int read_genpoly(char *KEYNAME, char **WORDS, int order_legacy,
                 GENPOLY_DEF *POLY) ;

void  read_SURVEYDEF(void);
void  parse_geoSURVEYDEF(char *string_geo, int ID);

int   get_IDSURVEY(char *SURVEY);
void  get_geoSURVEY(int ID, double *geoLAT, double *geoLON);
void  print_SURVEY(int ID); // print info about survey

void  read_redshift(FILE *fp, float *redshift, float *redshift_err );
int   gtchars(char *string, char **argv);
void  debugexit(char *string);

int    INTFILTER ( char *cfilt );  // convert filter name into index


// miscellaneous

double MAGLIMIT_calculator(double ZPT, double PSF, double SKYMAG, double SNR);
double SNR_calculator(double ZPT, double PSF, double SKYMAG, double MAG,
		      double *FLUX_and_ERR ) ;

int getInfo_PHOTOMETRY_VERSION(char *VERSION,  char *DATADIR,
			       char *LISTFILE, char *READMEFILE);
int getinfo_photometry_version__(char *VERSION,  char *DATADIR,
				 char *LISTFILE, char *READMEFILE);

int file_timeDif(char *file1, char *file2);

void warn_NVAR_KEY(char *fileName);

void fillbins(int OPT, char *name, int NBIN, float *RANGE,
	      float *BINSIZE, float *GRIDVAL);

int commentchar(char *str);
int rd2columnFile(char *file, int MXROW, int *Nrow,
		  double *column1, double *column2, int opt );
int rd2columnfile_(char *file, int *MXROW, int *Nrow,
		   double *column1, double *column2, int *opt );


int nrow_read(char *file, char *callFun) ;

// -----
double interp_SINFUN(double VAL, double *VALREF, double *FUNREF,
		     char *ABORT_COMMENT ) ;

#define OPT_INTERP_LINEAR    1
#define OPT_INTERP_QUADRATIC 2
double interp_1DFUN(int opt, double val, int NBIN,
		    double *VAL_LIST, double *FUN_LIST,
		    char *abort_comment );

double interp_1dfun__(int *opt, double *val, int *NBIN,
		      double *VAL_LIST, double *FUN_LIST,
		      char *abort_comment );

int quickBinSearch(double VAL, int NBIN, double *VAL_LIST,
		   char *abort_comment, char *callFun);
double quadInterp ( double VAL, double VAL_LIST[3], double FUN_LIST[3],
		    char *abort_comment );

double polyEval(int N, double *coef, double x);

//void arrayStat_legacy(int N, double *array, double *AVG, double *STD, double *MEDIAN);
//void arraystat_legacy__(int *N, double *array, double *AVG, double *STD, double *MEDIAN);

void  arrayStat_STD(int N, double *array_val, double *array_wgt, char *callFun, 
		    double *AVG, double *STD);
void  arrayStat_MEDIAN(int N, double *array_val, double *array_wgt, char *callFun, double *MEDIAN);
void  arraystat_median__(int *N, double *array_val, double *array_wgt, char *callFun, double *MEDIAN);

void test_arrayStat(void);
double STD_from_SUMS(int N, double SUM, double SQSUM);


double sigint_muresid_list(int N_LIST, double *MURES_LIST, double *MUCOV_LIST,
			   double *WGT_LIST, int OPTMASK, char *callFun );

void trim_blank_spaces(char *string) ;
void remove_string_termination(char *STRING, int LEN) ;

void splitString(char *string, char *sep, char *callFun, int MXsplit,
		 int *Nsplit, char **ptrSplit );

void splitString2(char *string, char *sep, int MXsplit,
		  int *Nsplit, char **ptrSplit) ;
void splitString3(char *string, char sep, int MXsplit,
		  int *Nsplit, char **ptrWord, int *lenWord);
double strtod_fast(const char *str, char **endptr);

// Apr 2026: tiny helpers to parse a text line of blank-separated words in place.
// Defined here as static inline (not just declared) so that they are inlined 
// in the caller and cost nothing per call.
static inline bool is_EOL_LINE(char c)                 // end of line
{ return ( c == '\0' || c == '\n' ); }

static inline char *skip_blanks_LINE(char *p)          // skip blanks
{ while ( *p == ' ' ) { p++; }  return p; }

static inline char *skip_word_LINE(char *p)            // go to end of word
{ while ( *p != ' ' && !is_EOL_LINE(*p) ) { p++; }  return p; }

static inline bool is_number_start_LINE(char c)        // may start a number
{ return ( (c >= '0' && c <= '9') || c == '-' || c == '+' || c == '.' ); }

void splitString_protect(char *string, char *sep, char *protect, char *callFun, int MXsplit,
                         int *Nsplit, char **ptrSplit ) ;

void nsplitString(char *string, char *sepList, char *callFun, int MXsplit,
		  int *Nsplit, char **ptrSplit, char *sep );

void split2doubles(char *string, char *sep, double *dval) ;
void split2floats(char *string, char *sep, float *fval) ;

void remove_comment(char *string) ;
void remove_quote(char *string);
void remove_char(char *string, char *c);

void extractStringOpt ( char *string, char *stringOpt) ;
void extractstringopt_( char *string, char *stringOpt) ;
void extract_MODELNAME(char *STRING, char *MODELPATH, char *MODELNAME);
void extract_modelname__(char *STRING, char *MODELPATH, char *MODELNAME);

void parse_commaSepList(char *item_name, char *item, int MAX_ITEM, int MXCHAR,
			int *n_item, char ***arrayList );
int  index_charString(char *c, char *s);

double PROB_Chi2Ndof(double chi2, int Ndof); // replace CERNLIB's PROB function
double prob_chi2ndof__(double *chi2, int *Ndof);

// pixel-distance to nearest edge
float edgedist(float XPIX, float YPIX,  int NXPIX, int NYPIX);

void print_banner ( const char *banner ) ;
void fprint_banner (FILE *FP, const char *banner ) ;

// shells to open text file
void find_pathfile(char *fileName, char *PATH_LIST, char *FILENAME, char *callFun);

void rewind_and_purge(FILE *fp);

FILE *open_TEXTgz(char *FILENAME, const char *mode, int OPTMASK, int *GZIPFLAG, char *fnam) ;
FILE *snana_openTextFile (int OPTMASK, char *PATH_LIST, char *fileName,
			  char *fullName, int *gzipFlag, char *callFun );
FILE *snana_rewind(FILE *fp, char *FILENAME, int GZIPFLAG);
void snana_close(FILE *fp, char *FILENAME, int GZIPFLAG);
void abort_openTextFile(char *keyName, char *PATH_LIST,
			char *fileName, char *funCall);
bool check_openFile_docana(bool REQUIRE_DOCANA, FILE *fp, char *fileName); // check file is open
void check_file_docana(int optmask, char *fileName);   // open file and check
void check_file_docana__(int *optmask, char *fileName);

bool key_in_file(char *file, char *key, int nwd_check);
int  colnum_in_table(char *fileName, char *varName);

void react_missing_docana(bool FOUND_DOCANA, char *fileName);
void react_missing_docana__(bool *FOUND_DOCANA, char *fileName);
void abort_docana_tooLong(char *file, char *callFun);

void abort_bad_input(char *key,  char *word, int iArg, char *callFun);
void abort_on_string_tooLong(char *string, int MXLEN, char *PARNAME_MXLEN, char *callFun);
	   
int  ENVreplace(char *fileName, char *callFun, int ABORTFLAG);
void ENVrestore(char *fileName_noENV, char *fileName_orig);

void  init_string_dict(STRING_DICT_DEF *DICT, char *NAME, int MAXITEM);
void  load_string_dict(STRING_DICT_DEF *DICT, char *string, double val);
double get_string_dict(int OPT, char *string, STRING_DICT_DEF *DICT);
void  dump_string_dict(STRING_DICT_DEF *DICT);
void  parse_string_prescales(char *STRING, STRING_DICT_DEF *DICT);

// SLALIB functions translated by D. Cinabro
void slaEqgal ( double dr, double dd, double *dl, double *db );
void slaDcs2c ( double a, double b, double v[3] );
void slaDmxv ( double dm[3][3], double va[3], double vb[3] );
void slaDcc2s ( double v[3], double *a, double *b );
double slaDrange ( double angle );
double slaDranrm ( double angle );

// - - - - -

double angSep( double RA1,double DEC1,
	       double RA2,double DEC2, double  scale);

double angSep_dotprod( double RA1,double DEC1, double RA2,double DEC2 );

double host_confusion(char *CID, int N_DDLR, double *DDLR_LIST_SORTED);
double host_confusion__(char *CID, int *N_DDLR, double *DDLR_LIST_SORTED);

// random-number generators.
// May 2014: snran1 -> Flatran1,  float rangen -> double FlatRan
void   init_random_seed(int ISEED, int NSTREAM);
void   fill_RANLISTs(void);
void   sumstat_RANLISTs(int FLAG);

double unix_getRan_Flat1(int istream) ;
double unix_getRan_Gauss(int istream);

double getRan_Flat(int ilist, double *range);  //return rnmd on range[0-1]
double getRan_Flat1(int ilist);          // return 0 < random  < 1
double getRan_Gauss(int ilist);   // return Gauss randon (sigma=1)
double getRan_GaussClip(int ilist, double ranGmin, double ranGmax);
double getRan_GaussAsym(double siglo, double sighi, double peakinterval);
int    getRan_Poisson(double mean);

// mangled functions for fortran
double unix_random__(int *istream) ;
double getran_flat1__(int *ilist) ;          // for fortran
double getran_gauss__(int *ilist);         // for fortran

double getRan_skewGauss(double rmin, double rmax, double siglo, double sighi,
			double skewlo, double skewhi);

double funVal_skewGauss(double x, double siglo,double sighi,
			double skewlo, double skewhi) ;

void   init_GaussIntegral(void);
double GaussIntegral(double nsig1, double nsig2);


// ------ sorting --------

void sortDouble(int NSORT, double *ARRAY, int ORDER,
		int *INDEX_SORT) ;
void sortFloat(int NSORT, float *ARRAY, int ORDER,
	       int *INDEX_SORT) ;
void sortInt(int NSORT, int *ARRAY, int ORDER,
	     int *INDEX_SORT) ;
void sortLong(int NSORT, long long *ARRAY, int ORDER,
	     int *INDEX_SORT) ;
void reverse_INDEX_SORT(int NSORT, int *INDEX_SORT) ;

void float2double(int N, float *flist, double *dlist);

// mangled fortran functions
void sortdouble_(int *NSORT, double *ARRAY, int *ORDER,
		 int *INDEX_SORT);
void sortfloat_(int *NSORT, float *ARRAY, int *ORDER,
		int *INDEX_SORT);
void sortint_(int *NSORT, int *ARRAY, int *ORDER,
	      int *INDEX_SORT);
void float2double_(int *N, float *flist, double *dlist);

// invert matrix to replace CERNLIB functions
void invertMatrix (int  N, int  n, double *Matrix ) ;
void invertmatrix_(int *N, int *n, double *Matrix ) ;
double getLogDeterminant(int N, double *Matrix ) ;
double getlogdeterminant_(int *N, double *Matrix ) ;

// functions for user-define PATH_SNDATA_SIM
#define MXPATH_SNDATA_SIM 20
void add_PATH_SNDATA_SIM(char *PATH);
int  getList_PATH_SNDATA_SIM(char **pathList);
FILE *openFile_PATH_SNDATA_SIM(char *mode);

// generic LC width util (for simulation)
void   init_lightCurveWidth(void);
double get_lightCurveWidth(int OPTMASK, int NOBS, double *TLIST,
			   double *MAGLIST, int *ERRFLAG, char *FUNCALL ) ;

void   init_lightcurvewidth__(void);
double get_lightcurvewidth__(int *OPTMASK, int *NOBS, double *TLIST,
			   double *MAGLIST, int *ERRFLAG, char *FUNCALL ) ;

// --- util for finding observation at fluxmax -----
void init_obs_atFLUXMAX(int OPTMASK, double *PARLIST, int VBOSE);
void get_obs_atFLUXMAX(char *CCID, int NOBS, float *FLUX, float *FLUXERR,
		       double *MJD, int *IFILTOBS, int *EP_atFLUXMAX);

void init_obs_atfluxmax__(int *OPTMASK, double *PARLIST, int *VBOSE);

void get_obs_atfluxmax__(char *CCID, int *NOBS, float *FLUX, float *FLUXERR,
			 double *MJD, int *IFILTOBS, int *EP_atFLUXMAX);

// - - - util for evaluating SNCUT_NOBS_TREST cut in fortran's snana.car - - - -
int init_SNCUT_NOBS_TREST(char *string_sncut);
int eval_SNCUT_NOBS_TREST(int n_list, float *Trest_list, int verbose);

int init_sncut_nobs_trest__(char *string_sncut);
int eval_sncut_nobs_trest__(int *n_list, float *trest_list, int *verbose);

void system_pmap(char *code_name, char *call_fun);

// glob functions
int  glob_file_list(char *wildcard, char ***file_list); // underlying util
int  store_glob_file_list(char *wildcard) ; 
int  store_glob_file_list__(char *wildcard) ;

void reset_glob_file_list(void);
void reset_glob_file_list__(void);

// multi-D malloc functions (copied from SALT2mu.c, July 2021)

void  print_debug_malloc(int opt, char *comment);
float malloc_double2D(int opt, int LEN1, int LEN2, double ***array2D );
float malloc_double2D_contiguous(int opt, int LEN1, int LEN2, double ***array2D );
float malloc_double3D(int opt, int LEN1, int LEN2, int LEN3,
                      double ****array3D );
float malloc_double4D(int opt, int LEN1, int LEN2, int LEN3, int LEN4,
                      double *****array4D );
float malloc_float3D(int opt, int LEN1, int LEN2, int LEN3,
                     float ****array3D );

float malloc_shortint2D(int opt, int LEN1, int LEN2,
			short int ***array2D );
float malloc_shortint4D(int opt, int LEN1, int LEN2, int LEN3, int LEN4,
			short int *****array4D );

float malloc_strlist(int opt, int LEN1, int LEN2, char ***strlist );

// ============== END OF FILE =============
