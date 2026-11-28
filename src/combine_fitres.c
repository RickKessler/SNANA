/*********************************
  Jun 23, 2009 by R.Kessler 
 
  ------------
  
  Nov 28 2026: To-do on conversion to python: --outfile_text is replaced with --outfile,
  and user-supplied suffix determines output format
  

  Combine multiple fitres contents into a single table in 
  TEXT/ROOT/HBOOK format. Designed to study correlations
  between different fitres outputs for the same set of SN.

 Usage:
  >  combine_fitres.exe <fitres1> <fitres2> ...

   where each command-line argument is the name of a
   fitres file to combine into the ntuple.
   Output files are
      combine_fitres.text    (combined fitres text-file)
      combine_fitres.root    (optional root tree)

 Options below accept python like args, but with no dashs, 1 dash
 or 2 dashes. I.e., outprefix, -outprefix, --outprefix are all 
 accepted.

  >  combine_fitres.exe <fitres1> <fitres2> --outprefix <outprefix>
    produces  <outprefix>.text

  >  combine_fitres.exe <fitres1> <fitres2> --outfile_text <outfile>
       (text outpout name is <outfile>)

  >  combine_fitres.exe <fitres1> <fitres2> --outfile_text <outfile.gz>
       (produce gzipped outfile.gz)

  >  combine_fitres.exe <fitres1> <fitres2> --rowmatch
       (force match each row regardless of ROW or CID name)

  >  combine_fitres.exe <fitres1>   R      ! .ROOT extension 
  >  combine_fitres.exe <fitres1>  -R      ! same with python syntax
  >  combine_fitres.exe <fitres1>   r      ! .root extension
       (create root file)

  >  combine_fitres.exe <fitres1>  --mxrow 50000

  >  combine_fitres.exe <fitres1>  --varnames zHD,c,x1,SIM_DLMAG
          [select only these varnames (along with CID)]

  >  combine_fitres.exe  <fitres1> --zcut <zmin> <zmax>
         [cut on zHD]

  >  combine_fitres.exe <fitres1> <fitres2> ..  T   ! [outPrefix].TEXT
  >  combine_fitres.exe <fitres1> <fitres2> .. -T   ! same in python syntax
  >  combine_fitres.exe <fitres1> <fitres2> ..  t   ! [outPrefix].text

  >  combine_fitres.exe  <fitres1> <fitres2> ... --nullval_float -12345
         (override default nullval_float = -888)

 WARNINGS/NOTES:
 * If fitres files contain different SN, then first
   fitres file determines the list of SN; extra SN
   in the 2nd, 3rd ... fitres file are ignored.


                HISTORY
 
   
 Apr 27 2022: 
   + print full command to stdout.
   + new parsing util keyarg_match to allow args with no dashes, 
     1 dash, or 2 dashes ... to allow python-like inputs.
     All previous args should still work; this update allows
     more variations of inputs.

 Sep 1 2022: if no args, call print_combine_fitres_help()

 Jul 15 2023: call print_elapsed_time() in a few places to help trace
              slow performance in batch mode.
 Aug 03 2023: switch print_elapsed_time -> print_cputime(..)

 Nov 18 2023: 
   + remove obsolete HASH_LOCAL variables and function
   + fix to write CCID when GALID is identifier. Needed when GALID is
     bigger than I*4 can hold.

 Dec 12 2023: new --rowmatch option
 
 Jun 13 2025: allow .csv (.CSV) file as 2nd, 3rd ... appended file. 
              Inernally translate to temp-keyed file. Original motivation is for
              integration into submit_batch_jobs to replace 4_AGG and 5_MERGE in pippin.

 Dec 12 2025: remove anything related to hbook; default now produces only text outpout 
               no longer produces root file unless specific -R or -r argument is given.

 Jun 2026: fix few memory overwrite bugs triggered by D_FORTIFY_SOURCE compilation flag

 Nov 2026: allow input files in npz format (python-compatible, written by
           SNTABLE_xxx_NPZ) in addition to text. All input files must have the
           same format (text/csv or npz); mix of text and npz -> ABORT.
           If inputs are npz, output is also npz: <outprefix>.NPZ or the
           name given by --outfile_text / --outfile_npz.

 Jul 15 2026: for HOSTLIB with GALID column, 
            + do NOT add CIDint col to output
            + preserve GALID column instead of CCID

******************************/

#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <string.h>
#include <time.h>
#include <math.h>

#include <sys/types.h>
#include <sys/stat.h>

#include "sntools.h"
#include "sntools_output.h" 
#include "uthash.h" 

// ================================
// Function Declarations
// ================================

void  print_combine_fitres_help(void);
void  PARSE_ARGV(int argc, char **argv);
bool  keyarg_match(char *arg, char *keyname_base);
void  parse_FFILE(char *arg);

void  init_misc(void);
void  INIT_TABLEVAR(void);
void  ADD_FITRES(int ifile);
int   match_CID_orig(int ifile, int isn2);
void  ADD_FITRES_VARLIST(int ifile, int isn, int isn2);

int   NMATCH_VARNAME(char *ctag , int ntlist ) ;
int   maxlen_varString(char *varName);
int   SKIP_VARNAME(int file, int ivar) ;

void  print_stats(void);

void  WRITE_SNTABLE(void); // output table in selected format
void  outFile_text_override(char *outFile, int *GZIPFLAG);
void  ADD_SNTABLE_COMMENTS(void) ;

void  fitres_malloc_flt(int ifile, int NVAR, int MAXLEN); 
void  fitres_malloc_str(int ifile, int NVAR, int MAXLEN); 
void  freeVar_TMP(int ifile, int NVARTOT, int NVARSTR, int MAXLEN); 

void malloc_NMATCH_PER_EVT(int N);

void  relabel_rownum(int ifile);

void WRITE_YAML(void) ; // for submit_batch only
bool is_csv_file(char *file_name);
bool is_npz_file(char *file_name);

// ================================
// Global variables
// ================================


#define MXFFILE  20       // max number of fitres files to combine
#define MXSN     12000000   // max SN to read per fitres file
#define MXVAR_PERFILE  50  // max number of NTUP variables per file
#define MXVAR_TOT  MXVAR_TABLE     // max number of combined NTUP variables

#define DEFAULT_NULLVAL_FLOAT  -888.0 // default float value
#define DEFAULT_NULLVAL_STRING  "NULL" // default string value

#define MXSTRLEN       MXCHAR_VARNAME  // changed from 28 (Sep 20 2019)
#define MXSTRLEN_BAND      8
#define MXSTRLEN_CID      MXCHAR_CCID
#define MXSTRLEN_FIELD    MXCHAR_FIELDNAME
#define MXSTRLEN_VERSION  MXCHAR_FILENAME   // photometry version, added Dec 2016

#define IVARSTR_CCID  0   // CCID index for CVAR_XXX arrays
int IVARSTR_SURVEY ;      // optinal match to CCID_SURVEY
int IVARSTR_FIELD  ;      // optional match to CCID_SURVEY_FIELD

// logicals to control which output files to create
int CREATEFILE_ROOT, CREATEFILE_TEXT ;

int NVARALL_FILE[MXFFILE]; // Number of variables per file
int NVARSTR_FILE[MXFFILE]; // number of variables that are string

// cast for each variable; negative -> do not write
// See ICAST_FITRES[D,F,I,C] parameters in sntools.h
int ICAST_FITRES_COMBINE[MXVAR_TOT]; 

int NWRITE_SNTABLE ;

// for SNtable
#define  TABLEID_COMBINE   TABLEID_FITRES
#define  TABLENAME_COMBINE TABLENAME_FITRES

#define MATCHFLAG_ORIG       1 // original slow CID-matching
#define MATCHFLAG_HASH_UTIL  5 // generical utility in sntools (Jun 2021)

// inputs
struct INPUTS {
  int  NFFILE ;   // number of input fitres files to combine
  char FFILE[MXFFILE][2*MXPATHLEN] ;
  char OUTPREFIX_COMBINE[MXPATHLEN] ;
  char OUTFILE_TEXT[MXPATHLEN] ;   // text file name for output table
  char OUTFILE_YAML[MXPATHLEN] ;   // yaml file name to communicate with submit_batch (not a table)
  int  MXROW_READ ;
  int  MATCHFLAG ;
  double CUTWIN_zHD[2];
  int    DOzCUT;
  float  NULLVAL_FLOAT ; // Sep 2020

  int  NVARNAMES_KEEP ;
  char **VARNAMES_KEEP; // select and save only these varnames
  char VARLIST_KEEP[MXPATHLEN];

  int DO_ROWMATCH;

} INPUTS ;

int NFILE_CSV;
int IFILETYPE_INPUT ;   // IFILETYPE_TEXT or IFILETYPE_NPZ; same for all input files (Nov 2026)
char PREFIX_CSV[MXPATHLEN];

#define  NVARNAME_1ONLY 4  // NVAR to include only once
char VARNAME_1ONLY[NVARNAME_1ONLY][20] = 
  { "FIELD", "CIDint", "VERSION", "IDSURVEY" } ;
int IFILE_FIRST_SNANA; // first SNANA input file

char  SUFFIX_ROOT[8]  =   "ROOT"  ;
char  suffix_root[8]  =   "root"  ;
char  SUFFIX_TEXT[8]  =   "TEXT"  ;
char  suffix_text[8]  =   "text" ;

char *ptrSuffix_root  = suffix_root ;
char *ptrSuffix_text  = suffix_text ;
char  SUFFIX_NPZ_COMBINE[8] = "NPZ" ;
bool USEDCID[MXSN];

int IVARSTR_STORE[MXVAR_TOT] ; // keep track of string vars
int IVAR_zHD;

int NLIST_FIRST_FITRES ;   // number of SN in 1st fitres file
int NLIST2_FITRES ;        // idem for 2nd, 3rd, etc ...

//  table variables
int   NVAR_WRITE_COMBINED ;  // total number of variables in combined file
int   NVARALL_FITRES ;       // idem, but including multiple CIDs
int   NVARSTR_FITRES ;

int   NVARALL_FITRES_LAST ;    
int   NVARSTR_FITRES_LAST ;

struct FITRES_VALUES {

  char  ***STR_ALL ;  // string values for all files [ivar][isn]
  char  ***STR_TMP ;  // string values for current file

  float  **FLT_ALL ;  // float values for all files  [ivar][isn]
  float  **FLT_TMP ;  // idem for 1 file

} FITRES_VALUES ;

char  VARNAME_COMBINE[MXVAR_TOT][MXSTRLEN]; // name of each combined variable


struct ROW_VALUES {
  float FLT[MXVAR_TOT] ;  
  int   INT[MXVAR_TOT] ;        // Nov 28 2026: integer copy of FLT for ICAST_I vars
  char  STR[MXVAR_TOT][MXSTRLEN] ;
  char  CCID[MXSTRLEN_CID];     // added Dec 8 2014
  int   CIDint ;
} TABLEROW_VALUES ;       // values for 1 row; used for SNTABLE


struct hash_table {
  int id;                    /* key */
  char name[10];
  UT_hash_handle hh;         /* makes this structure hashable */
} ;

struct hash_table *users = NULL; 

char *NMATCH_PER_EVT ; // just 1 byte each to save memory
int  NEVT_COMMON;   // number of events common to all FITRES files
int  NEVT_READ[MXFFILE];    // NEVT read from each file
int  NEVT_MISSING[MXFFILE]; // NEVT missing w.r.t. 1st FITRES file

time_t t_start, t_end ;

// =========================================
int main(int argc, char **argv) {

  int ifile ;
  char str_cputime[60];
  int LTRACE = 0;
  char fnam[] = "main" ;  (void)fnam;

  // ----------------- BEGIN --------

  // Give help if no arguments  
  if (argc < 2) { print_combine_fitres_help();  exit(0); }

  sprintf(BANNER,"Begin execution of combine_fitres.exe \n" );
  print_banner(BANNER);

  t_start = time(NULL);
  set_EXIT_ERRCODE(EXIT_ERRCODE_combine_fitres);

  if ( LTRACE ) { printf(" xxx %s: TRACE-1 \n", fnam); fflush(stdout); }

  init_misc();

  PARSE_ARGV(argc,argv);

  INIT_TABLEVAR();

  if ( LTRACE ) { printf(" xxx %s: TRACE-2 \n", fnam); fflush(stdout); }

  sprintf(str_cputime,"%s(INIT_TABLEVAR)", STRING_CPUTIME_INIT);
  print_cputime(t_start, str_cputime, UNIT_TIME_SECOND, 0 );

  print_banner("Begin Reading Fitres Files.\n");

  TABLEFILE_INIT(); // Oct 27 2014

  if ( LTRACE ) { printf(" xxx %s: TRACE-3 \n", fnam); fflush(stdout); }

  for ( ifile = 0; ifile < INPUTS.NFFILE; ifile++ ) {
    ADD_FITRES(ifile);
  }

  if ( LTRACE ) { printf(" xxx %s: TRACE-4 \n", fnam); fflush(stdout); }

  sprintf(str_cputime,"%s(read_input_tables)", STRING_CPUTIME_INIT);
  print_cputime(t_start, str_cputime, UNIT_TIME_SECOND, 0 );


  if ( INPUTS.MATCHFLAG == MATCHFLAG_HASH_UTIL ) 
    { match_cid_hash("", -1,0); } // remove hash table

  if ( LTRACE ) { printf(" xxx %s: TRACE-5 \n", fnam); fflush(stdout); }

  // ---------------

  WRITE_SNTABLE() ;

  if ( LTRACE ) { printf(" xxx %s: TRACE-6 \n", fnam); fflush(stdout); }

  t_end = time(NULL);
  WRITE_YAML() ; // for submit_batch only

  sprintf(str_cputime,"%s(write_output_tables)", STRING_CPUTIME_PROC_ALL);
  print_cputime(t_start, str_cputime, UNIT_TIME_SECOND, 0 );

  printf("   Done writing %d events. \n", NWRITE_SNTABLE );
  fflush(stdout);

  print_stats();

  return(0);

} // end of main


// ======================================
void  print_combine_fitres_help(void) {

  // Creatd Sep 1 2022

  static char *help[] = {

    "",
    "\t ***** combine_fitres.exe help menu *****",
    "",
    "# All arguments are input via command-line; there is no config file.",
    "",
    "# Usage:",
    "      combine_fitres.exe <fitres1> <fitres2> ... ",
    "",
    "# Example: both fitres1 and fitres2 are FITRES (text) table files",
    "# containing",
    "   VARNAMES: CID zHD mB x1 c extra1  # fitres1",
    "   VARNAMES: CID zHD mB x1 c extra2  # fitres2",
    "# The output fitres file from above combine_fitres.exe command contains",
    "   VARNAMES: CID zHD mB x1 c extra1 zHD_2 mB_2 x1_2 c_2 extra2",
    "# where the  '_2' suffix indicates a duplicate variable in 2nd file.",
    "# Since extra1 and extra2 are unique, there is no added suffix.",
    "# If 3 fitres files are given, e.g, ",
   "      combine_fitres.exe <fitres1> <fitres2> <fitres3> ",
    "# the output file contains",
    "   VARNAMES: CID zHD mB x1 c extra1 \\",
    "             zHD_2 mB_2 x1_2 c_2 extra2 \\",
    "             zHD_3 mB_3 x1_3 c_3 extra3",
    "",
    "The fitres1 file defines the list of CIDs in output file.",
    "If fitres2 has additional CIDs that are not in fitres1,",
    "these extra CIDs do not appear in the output fitres file.",
    "If fitres1 has CIDs that are not in fitres2, they will appear",
    "in output fitres file, and all of the fitres2 values are -888",
    "(or arg of --nullval_float; see below)",
    "",
    "# - - - - - - Output files - - - - - -",  
    "# The output files are",
    "      combine_fitres.text   (default) ",
    "      combine_fitres.root   (optional; see -R and -r args below) ",
    "",
    "# - - - - - - Misc options - - - - - -",
    " --outprefix   <prefix>       # replace default combine_fitres prefix",
    " --outfile_text <outfile>     # replace entire file name for text",
    " --outfile_text <outfile.gz>  # produce gzipped output",
    "",
    "# output table file extensions:",
    " -T or T  # .TEXT extension " ,
    " -t or t  # .text extension " ,
    " -R or R  # .ROOT extension " ,
    " -r or r  # .root extension " ,
    " ",
    " --mxrow <mxrow>        # output this number of rows (default=all)",
    " --zcut <zmin> <zmax>   # zHD cut window",
    "",
    " --varnames zHD,c,x1,SIM_DLMAG  # select CID and these varnames",
    "",
    " --nullval_float -12345  # override default nullval of -888",
    "",
    "--rowmatch       # force match for each row, regardless of CID",
    0
  };

  int i;
  // ----------- BEGIN ------------                                            
  for (i = 0; help[i] != 0; i++)
    { printf ("%s\n", help[i]); }

  
  return;
} // end print_combine_fitres_help

// ======================================
void  init_misc(void) {

  int i;

#ifdef USE_ROOT  
  CREATEFILE_ROOT = 0  ;
#endif


#ifdef USE_TEXT
  CREATEFILE_TEXT = 1;
#endif

  NEVT_COMMON = 0 ;
  for(i=0; i < MXFFILE; i++ )  
    { NEVT_MISSING[i] = NEVT_READ[i] = 0; }

  NFILE_CSV = PREFIX_CSV[0] = 0 ;
  
} // end init_misc

// ===============================
void  PARSE_ARGV(int argc, char **argv) {

  int  i ;
  char fnam[] = "PARSE_ARGV" ;  (void)fnam;

  //----------- BEGIN --------------

  NARGV_LIST = argc ; // set global 

  INPUTS.NFFILE       = 0;
  INPUTS.MXROW_READ   = 1000000000 ;

  INPUTS.MATCHFLAG    = MATCHFLAG_HASH_UTIL ;  // Jun 2021  

  INPUTS.OUTFILE_TEXT[0]  = 0 ;
  INPUTS.OUTFILE_YAML[0]  = 0 ;
  INPUTS.CUTWIN_zHD[0] = -9.0 ;  
  INPUTS.CUTWIN_zHD[1] = +9.0 ; 
  INPUTS.DOzCUT = 0 ;
  sprintf(INPUTS.OUTPREFIX_COMBINE, "combine_fitres" );
  INPUTS.NULLVAL_FLOAT   =  DEFAULT_NULLVAL_FLOAT ;
  INPUTS.NVARNAMES_KEEP  = 0 ;
  INPUTS.VARLIST_KEEP[0] = 0 ;
  INPUTS.DO_ROWMATCH     = 0 ;

  printf("\n Full command: ");
  for ( i = 0; i < NARGV_LIST ; i++ ) {  printf("%s ", argv[i]);   }
  printf("\n\n"); fflush(stdout);

  // - - - - -
  for ( i = 1; i < NARGV_LIST ; i++ ) {
    
    // check for optional args

    if ( keyarg_match(argv[i],"outprefix"))  {
      i++ ; sprintf(INPUTS.OUTPREFIX_COMBINE,"%s", argv[i]);
      continue ;
    }


    if ( keyarg_match(argv[i],"outfile_text"))  {
      i++ ; sprintf(INPUTS.OUTFILE_TEXT,"%s", argv[i]);
      continue ;
    }
    if ( keyarg_match(argv[i],"outfile_npz"))  {   // Nov 2026: same as outfile_text
      i++ ; sprintf(INPUTS.OUTFILE_TEXT,"%s", argv[i]);
      continue ;
    }
    if ( keyarg_match(argv[i],"outfile_yaml"))  {
      i++ ; sprintf(INPUTS.OUTFILE_YAML,"%s", argv[i]);
      continue ;
    }

    if ( keyarg_match(argv[i],"mxrow"))  {
      i++ ; sscanf(argv[i], "%d", &INPUTS.MXROW_READ);
      continue ;
    }

    if ( keyarg_match(argv[i],"varnames"))  {
      i++ ; sscanf(argv[i], "%s", INPUTS.VARLIST_KEEP);
      parse_commaSepList("VARNAMES_KEEP", INPUTS.VARLIST_KEEP, MXVAR_TOT,
			 40, &INPUTS.NVARNAMES_KEEP, &INPUTS.VARNAMES_KEEP);
      continue ;
    }

    if ( keyarg_match(argv[i],"zcut"))  {
      i++ ; sscanf(argv[i], "%le", &INPUTS.CUTWIN_zHD[0] );
      i++ ; sscanf(argv[i], "%le", &INPUTS.CUTWIN_zHD[1] );
      INPUTS.DOzCUT = 1; 
      continue ;
    }

    if ( keyarg_match(argv[i],"nullval_float"))  {
      i++ ; sscanf(argv[i], "%f", &INPUTS.NULLVAL_FLOAT);
      continue ;
    }

    if ( keyarg_match(argv[i],"r") )  {
      CREATEFILE_ROOT = 1;
      if ( strstr(argv[i],"R")!=NULL ) { ptrSuffix_root = SUFFIX_ROOT ; }
      continue ;
    }


    if ( keyarg_match(argv[i],"t") )  {
      CREATEFILE_ROOT  = 0 ; 
      if ( strstr(argv[i],"T") !=NULL ) { ptrSuffix_text = SUFFIX_TEXT ; }
      continue ;
    }

    if ( keyarg_match(argv[i],"matchflag") )  {
      i++ ; sscanf(argv[i], "%d", &INPUTS.MATCHFLAG);
      continue ;
    }

    if ( keyarg_match(argv[i],"rowmatch") )  {
      INPUTS.DO_ROWMATCH = 1;
      continue ;
    }

    // parse FITRES file(s) and add to INPUTS.FFILE list
    parse_FFILE(argv[i]);

  } // end loop over arg list
  
  
  if ( INPUTS.MATCHFLAG == MATCHFLAG_ORIG ) {
    printf("   CID-match method: brute force loop over each file.\n");
  }
  else if ( INPUTS.MATCHFLAG == MATCHFLAG_HASH_UTIL ) {
    printf("   CID-match method: hash table with sntools util.\n");
  }

  if ( INPUTS.NFFILE <= 0 ) {
    sprintf(c1err, "Bad args. Must give fitres file(s)");
    sprintf(c2err, "  combine_fitres.exe <fitresFile List> ");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err); 
  }

  // Nov 2026: determine input format (text or npz) from file names, and
  // abort if there is a mix. csv files are converted to text later.
  {
    int ifile, NNPZ=0, NTXT=0;
    for(ifile=0; ifile < INPUTS.NFFILE; ifile++ ) {
      if ( ISFILE_NPZ(INPUTS.FFILE[ifile]) ) { NNPZ++; } else { NTXT++; }
    }
    if ( NNPZ > 0 && NTXT > 0 ) {
      sprintf(c1err, "Cannot mix npz and text/csv input files: %d npz, %d text/csv.",
	      NNPZ, NTXT);
      sprintf(c2err, "All input files must have the same format (text or npz).");
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
    }
    IFILETYPE_INPUT = ( NNPZ > 0 ) ? IFILETYPE_NPZ : IFILETYPE_TEXT ;
    if ( IFILETYPE_INPUT == IFILETYPE_NPZ ) 
      { printf("   Input files are npz format -> output is npz format.\n"); }
  }

  // idiot checks for file type

#ifndef USE_ROOT
  if ( CREATEFILE_ROOT ) {
    sprintf(c1err, "Cannot create output ROOT file because");
    sprintf(c2err, "'#define ROOT' is not set in sntools_output.h");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err); 
  }
#endif


  return;

} // end of PARSE_ARGV

// ===============================================
bool keyarg_match(char *arg, char *keyname_base) {

  // return true if
  // arg == keyname_base  OR
  // arg == -keyname_base OR
  // arg == --keyname_base
  //
  // This allows python-like args, and also allows
  // SNANA style without dashes.

#define NKEY_CHECK 3
  bool match = false;
  int  k;
  char key_list[NKEY_CHECK][80];
  char fnam[] = "keyarg_match";  (void)fnam;

  // ------------- BEGIN -------------

  sprintf(key_list[0],"%s", keyname_base);
  sprintf(key_list[1],"-%s", keyname_base);
  sprintf(key_list[2],"--%s", keyname_base);

  for(k=0; k < NKEY_CHECK; k++ ) {
    if ( strcmp_ignoreCase(arg,key_list[k]) == 0 ) { match = true; }
  }

  return match;

} // end keyarg_match

// ====================================
void parse_FFILE(char *arg) {

  // Created Nov 18 2020
  // add arg to INPUTS.FFILE list ... if arg is comma-sep list,
  // split each item and add each item to list. This allows
  // both space-separated and comma-separated file list.

  int ifile, nfile_add=0, NFFILE = INPUTS.NFFILE;
  char **file_list;
  char fnam[] = "parse_FFILE" ;  (void)fnam;
  
  // ----------- BEGIN -------------

  parse_commaSepList("FITRES_FILE_LIST", arg, 10, MXPATHLEN,
		     &nfile_add, &file_list );

  for(ifile=0; ifile < nfile_add; ifile++ ) {
    sprintf( INPUTS.FFILE[NFFILE], "%s", file_list[ifile] );
    printf("  Will combine fitres file: %s \n", 
	   INPUTS.FFILE[NFFILE] );
    NFFILE++ ;
    free(file_list[ifile]);
  }

  INPUTS.NFFILE = NFFILE ;
  free(file_list);

} // end parse_FFILE

// ==========================
void INIT_TABLEVAR(void) {

  NVAR_WRITE_COMBINED = 0 ;

  NVARALL_FITRES = 0 ;
  NVARSTR_FITRES = 0 ;

  NLIST_FIRST_FITRES = NLIST2_FITRES = 0 ;

  IFILE_FIRST_SNANA = -9;
  IVAR_zHD = -9;

} // end INIT_TABLEVAR


// ==============================
void ADD_FITRES(int ifile) {

  //
  // May 2 2019: 
  //   + remove redundant call to TABLEFILE_CLOSE
  // Sep 19 2019: abort if column 0 is not a valid column
  // Sep 24: slightly improve matching method so that it is very 
  //         fast when both files have exactly the same CIDs.
  //
  // Ju 13 2025: check for csv file
  
  int  ivar, ivarstr, j, isn, isn2, NMATCH2, isys ;
  int  NVARALL, NVARSTR, NVAR, NTAG_DEJA, NLIST, ICAST, OPTMASK ;
  int  index=-9; (void)index;
  int  REPEATCID, NEVT_APPROX, IFILETYPE, iappend ;
  char FFILE[2*MXPATHLEN];
  char *VARNAME, VARNAME_F[MXCHAR_VARNAME], VARNAME_C[MXCHAR_VARNAME] ;
  char *ptr_CTAG, ccid[MXCHAR_CCID],  cmd[2*MXPATHLEN+40] ;
  char fnam[] = "ADD_FITRES" ;  (void)fnam;

  // ----------- BEGIN -----------

  printf("\n --------------------- %s -------------------------\n", fnam );
  sprintf(FFILE, "%s", INPUTS.FFILE[ifile]);

  if ( is_csv_file(FFILE) ) {  // Jun 2025
    if ( ifile == 0 ) {
      sprintf(c1err,"Primary (1st) file cannot be csv");
      sprintf(c2err,"2nd, 3rd ... file(s) can be csv.");
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err );       
    }

    if ( NFILE_CSV == 0 ) {
      // define prefix with unique hash to avoid conflicts with multiple jobs
      unsigned long long int ihash = hash(INPUTS.FFILE[0]);
      sprintf(PREFIX_CSV, "TMP_%lld", ihash );
    }
    sprintf(FFILE, "%s_ADD_IFILE%3.3d.FITRES", PREFIX_CSV, ifile );
    sprintf(cmd,"convertcsv2snana.py -i %s -o %s", INPUTS.FFILE[ifile], FFILE);
    printf(" Convert csv format to SNANA-key format with command\n\t %s\n", cmd);
    fflush(stdout);
    isys = system(cmd);  (void)isys;
    NFILE_CSV++ ;
  }

  // open file & read header; use generic table name SNTABLE
  // since for ascii files the table name is not used.
  if ( IFILETYPE_INPUT == IFILETYPE_NPZ ) 
    { IFILETYPE = TABLEFILE_OPEN( FFILE, "read npz", fnam ); }   // Nov 2026
  else
    { IFILETYPE = TABLEFILE_OPEN( FFILE, "read text", fnam ); }
  NVARALL   = SNTABLE_READPREP(IFILETYPE,"SNTABLE");
  NVARALL_FILE[ifile] = NVARALL;

  // check if this is an SNANA file; mark first SNANA file
  if ( IFILE_FIRST_SNANA < 0 ) {
    for ( ivar=0; ivar < NVARALL; ivar++ ) {    
      VARNAME = READTABLE_POINTERS.VARNAME[ivar] ;
      for(j=0; j < NVARNAME_1ONLY; j++ ) {
	if ( strcmp(VARNAME,VARNAME_1ONLY[j])==0 ) 
	  {  IFILE_FIRST_SNANA = ifile; }	
      }
    }
    if ( IFILE_FIRST_SNANA >= 0 ) {
      printf("\t First SNANA ifile = %d (%s) \n",
	     IFILE_FIRST_SNANA, FFILE );
    }
  }

  // --------------------------------------------------
  //                 MEMORY ALLOC
  //
  // count how many string-variables: needed to allocate memory
  NVARSTR = 0 ;
  for ( ivar=0; ivar < NVARALL; ivar++ ) {    
    if ( SKIP_VARNAME(ifile, ivar) ) { continue ; }
    if ( READTABLE_POINTERS.ICAST_STORE[ivar] == ICAST_C ) 
      { NVARSTR++ ; }
  }

  // get number of SN for memory allocation
  NEVT_APPROX = SNTABLE_NEVT(FFILE,"TABLE");

  if ( NEVT_APPROX >= MXSN-1 ) { 
    sprintf(c1err,"NEVT_APPROX=%d exceeds MXSN=%d", NEVT_APPROX, MXSN);
    sprintf(c2err,"Probably need to increase MXSN");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
    //     NEVT_APPROX = MXSN-1 ; 
  }

  // if 2nd file is much smaller, avoid too small malloc
  if ( ifile > 0 && NEVT_APPROX < NLIST_FIRST_FITRES ) 
    { NEVT_APPROX = NLIST_FIRST_FITRES + 2 ;  }


  // allocate new memory each time
  fitres_malloc_flt(ifile, NVARALL, NEVT_APPROX);
  fitres_malloc_str(ifile, NVARSTR, NEVT_APPROX);

  // ----------------------------------------------------

  ivarstr = 0 ;
  NVAR    = NVARALL_FITRES ;

  NVARALL_FITRES_LAST = NVARALL_FITRES ;
  NVARSTR_FITRES_LAST = NVARSTR_FITRES ;

  for ( ivar=0; ivar < NVARALL; ivar++ ) {

    // don't duplicate FIELD (Dec 8 2014)
    if ( SKIP_VARNAME(ifile,ivar) ) { continue ; }

    // get VARNAME and ICAST
    VARNAME = READTABLE_POINTERS.VARNAME[ivar] ;
    ICAST   = READTABLE_POINTERS.ICAST_STORE[ivar] ;

    
    if ( ifile==0 && strcmp(VARNAME,"zHD") == 0 ) { IVAR_zHD = ivar; }

    // Sep 19 2019: make sure first column is CID
    if ( ivar == IVARSTR_CCID ) {
      int ICAST_ID = ( IFILETYPE == IFILETYPE_NPZ ) ? ICAST : ICAST_for_textVar(VARNAME);
      if ( ICAST_ID != ICAST_C ) {
	sprintf(c1err,"Unrecognized first column: %.*s", MXCHAR_VARNAME, VARNAME);
	sprintf(c2err,"Check %.*s", MXCHAR_MSGERR, FFILE );
	errmsg(SEV_FATAL, 0, fnam, c1err, c2err );       
      }
    }
 
    if ( ICAST == ICAST_C ) {
      NVARSTR_FITRES++ ;   // summed over fitres files
      sprintf(VARNAME_C, "%s:C*20", VARNAME) ;  //specify char ptr
      index = SNTABLE_READPREP_VARDEF(VARNAME_C, 
			     &FITRES_VALUES.STR_TMP[ivarstr][0], MXSN, 1 ) ;
      ivarstr++ ;          // sum for each separate fitres file
    }
    else {     
      sprintf(VARNAME_F, "%s:F", VARNAME) ;  // specify float pointer
      index = SNTABLE_READPREP_VARDEF(VARNAME_F, 
			     &FITRES_VALUES.FLT_TMP[ivar][0], MXSN, 1 ) ; 
    }


    if ( NVAR >= MXVAR_TOT ) {
      sprintf(c1err,"NVARALL_COMBINE=%d exceeds arround bound of", NVAR);
      sprintf(c2err,"MXVAR_TOT = %d ", MXVAR_TOT ) ;
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
    }      
    ptr_CTAG = VARNAME_COMBINE[NVAR] ;
    sprintf(ptr_CTAG, "%s", VARNAME );

    // use CID (1st var) in 1st file only
    REPEATCID = ( ifile > 0 && ivar == IVARSTR_CCID ) ;
    if ( REPEATCID ) { 
      ICAST_FITRES_COMBINE[NVAR] = -1 ;  // don't write repeated CIDs
      NVARALL_FITRES++ ;     NVAR = NVARALL_FITRES ;
      continue ;
    } 
    else { 
      ICAST_FITRES_COMBINE[NVAR] = ICAST ;
      NVAR_WRITE_COMBINED++ ; 
    } 
    
    // check if this tag name already exists;
    // if so, append '_$ifile' to end of tagname

    NTAG_DEJA = NMATCH_VARNAME(ptr_CTAG, NVAR) ;
    if ( NTAG_DEJA > 0 ) {
      iappend = ifile+1; // first iappend is 2

      char RENAME[MXCHAR_VARNAME];
      sprintf(RENAME,"%s_%d", ptr_CTAG, iappend);
      printf("\t   VARNAME=%s already exists: rename to %s\n", ptr_CTAG, RENAME);
      sprintf( VARNAME_COMBINE[NVAR], "%s", RENAME );
    }

    NVARALL_FITRES++ ;     NVAR = NVARALL_FITRES ;

    fflush(stdout);

  } // end of ivar loop

  // read everything and close file.
  
  if(ifile == 0 ) { OPTMASK=1; } else { OPTMASK=0; }
  NLIST = SNTABLE_READ_EXEC(OPTMASK);
  NEVT_READ[ifile] = NLIST;

  if ( INPUTS.DO_ROWMATCH  ) { relabel_rownum(ifile); }


  if ( ifile == 0 ) {
    NLIST_FIRST_FITRES  = NLIST ; 
    malloc_NMATCH_PER_EVT(NLIST);
  }

  // always fill 2nd NLIST2
  NLIST2_FITRES = NLIST ;

  printf("\n"); fflush(stdout);

  // ===============================================

  if ( ifile > 0 ) 
    { printf("\t begin CID matching ... \n"); fflush(stdout); }

  NMATCH2 = 0 ;

  int LTRACE = 0;
  if ( LTRACE ) 
    { printf(" xxx %s TRACE-0   MATCHFLAG=%d\n", fnam, INPUTS.MATCHFLAG ); fflush(stdout);  }

  for(isn2=0; isn2 < NLIST2_FITRES; isn2++ ) {
    

    if ( LTRACE && isn2 < 100 ) 
      { printf(" xxx %s TRACE-1a  isn2=%d\n", fnam, isn2 ); fflush(stdout);  }

    if ( INPUTS.MATCHFLAG == MATCHFLAG_HASH_UTIL ) {
      sprintf(ccid, "%s", FITRES_VALUES.STR_TMP[IVARSTR_CCID][isn2]);
      isn = match_cid_hash(ccid,ifile,isn2);   // isn is for ifile=0
    }
    else 
      { isn = match_CID_orig(ifile,isn2);  }

    if ( LTRACE && isn2 < 100 ) 
      { printf(" xxx %s TRACE-1b  isn=%d\n", fnam, isn ); fflush(stdout);  }

    if ( isn >= 0 ) { 
      ADD_FITRES_VARLIST(ifile,isn,isn2);   
      NMATCH2++ ;
      NMATCH_PER_EVT[isn]++ ; 
    }

  }

  if ( LTRACE ) { printf(" xxx %s TRACE-2 \n", fnam ); fflush(stdout);  }

  NEVT_MISSING[ifile] = NLIST_FIRST_FITRES - NMATCH2 ;

  fflush(stdout);

  /*
  if ( ifile==0 && IVAR_zHD < 0 ) {
    sprintf(c1err,"Cannot apply cut on zHD (%.2f to %.2f).",
	    INPUTS.CUTWIN_zHD[0], INPUTS.CUTWIN_zHD[1] );
    sprintf(c2err,"Could not find zHD column.");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err); 
  }
  */

  // free temp arrays
  freeVar_TMP(ifile, NVARALL, NVARSTR, NEVT_APPROX);
  
  if ( LTRACE ) { printf(" xxx %s TRACE-2 \n", fnam ); fflush(stdout);  }

  // remove lingering tmp-fitres file converted from input csv.
  if ( NFILE_CSV > 0 && ifile == INPUTS.NFFILE - 1 ) {
    sprintf(cmd,"rm %s*.FITRES", PREFIX_CSV );
    // printf("\n xxx %s \n\n", cmd);
    isys = system(cmd);
  }

  if ( LTRACE ) { printf(" xxx %s TRACE-3 \n", fnam ); fflush(stdout);  }

  return ;
} // end of ADD_FITRES

// =====================================
int match_CID_orig(int ifile, int isn2) {

  // Brute force CID matching by searching both files.
  // isn2 is current SN index; functions returns isn of 
  // first fitres file such that cid(isn2) == cid(isn).
  //
  // The logic here optimizes the speed of finding a cid match
  // between two lists ... CPU becomes noticable when N_SN 
  // is order 10^5.

  char ccid[MXSTRLEN], ccid2[MXSTRLEN] ;
  int isn;
  char fnam[] = "match_CID_orig" ;  (void)fnam;

  // ----------- BEGIN ------------

  if ( ifile == 0 ) { return(isn2); }

  sprintf(ccid2, "%s", FITRES_VALUES.STR_TMP[IVARSTR_CCID][isn2] );   

  for ( isn = 0; isn < NLIST_FIRST_FITRES ; isn++ ) {

    // checking logical is faster than checking string
    if ( USEDCID[isn] ) { continue ; }

    sprintf(ccid,"%s", FITRES_VALUES.STR_ALL[IVARSTR_CCID][isn] );
    if ( strcmp(ccid,ccid2) == 0 ) {
      USEDCID[isn] = true ;
      return(isn);
    }
  }
  
  return(-9); 

  //  if ( ifile>0 )  { printf("\t (NLOOP_TOT = %lld)\n", NLOOP_TOT); }

} // end if match_CID_orig


// =============================
void ADD_FITRES_VARLIST(int ifile, int isn, int isn2) {

  int  NVARALL      = NVARALL_FILE[ifile];
  int  LTMP = 0 ;
  int  MXUPDATE = 10;
  int  ivarstr, IVARSTR, IVARTOT, ivar, ICAST, TMPMOD ;
  char ccid2[MXSTRLEN_CID];
  char fnam[] = "ADD_FITRES_VARLIST" ;  (void)fnam;

  // --------- BEGIN ------------

  // check for screen-update

  TMPMOD = (isn2 % 10000);
  if ( TMPMOD == 0.0               )    { LTMP = 1; }
  if ( isn2 <= MXUPDATE            )    { LTMP = 1; }
  if ( isn2 == NLIST_FIRST_FITRES-1)    { LTMP = 1; } 
  if ( isn2 == NLIST_FIRST_FITRES  )    { LTMP = 1; }

  if ( ifile <= 1 && LTMP  ) {
    sprintf(ccid2, "%s", FITRES_VALUES.STR_TMP[IVARSTR_CCID][isn2] ); 
    printf("\t %s = %12s  ->  isn = %6d   \n", 
	   VARNAME_COMBINE[0], ccid2, isn2 );  fflush(stdout);
  }
    
  if ( isn2 == MXUPDATE+1 ) { printf("\t ... \n"); }

  ivarstr = 0;
  IVARTOT = NVARALL_FITRES_LAST ;

  for ( ivar=0; ivar < NVARALL; ivar++ ) {

    if ( SKIP_VARNAME(ifile, ivar) ) { continue ; }

    // VARNAME = READTABLE_POINTERS.VARNAME[ivar] ;
    ICAST   = READTABLE_POINTERS.ICAST_STORE[ivar] ;

    if ( ICAST != ICAST_C )  {   // not a string
      
      if (  isnan(FITRES_VALUES.FLT_TMP[ivar][isn2]) !=0 ) {
	print_preAbort_banner(fnam);
	printf(" ifile=%d -> FF = %s \n", ifile, INPUTS.FFILE[ifile]);
	sprintf(c1err,"isnan for FLT_TMP[ivar=%d][isn2=%d] = %f", 
		ivar, isn2, FITRES_VALUES.FLT_TMP[ivar][isn2]  );
	sprintf(c2err,"varname = %.*s ", 
		MXCHAR_VARNAME, VARNAME_COMBINE[ivar] );
	errmsg(SEV_FATAL, 0, fnam, c1err, c2err); 
      }
      
      FITRES_VALUES.FLT_ALL[IVARTOT][isn] = 
	FITRES_VALUES.FLT_TMP[ivar][isn2] ; 
    }
    else {
      IVARSTR = NVARSTR_FITRES_LAST + ivarstr ;
      IVARSTR_STORE[IVARTOT] = IVARSTR ;
      
      sprintf(FITRES_VALUES.STR_ALL[IVARSTR][isn],"%s", 
	      FITRES_VALUES.STR_TMP[ivarstr][isn2] ); 
      
      ivarstr++ ;
    }
    
    IVARTOT++ ;
    
  } // ivar
  
} // end ADD_FITRES_VARLIST

 
// =====================================
int SKIP_VARNAME(int ifile, int ivar) {

  // Dec 8 2014
  // Return 1 if this variable should be ignored.
  // Dec 2020: check KEEP_VARNAMES 

  char *VARNAME = READTABLE_POINTERS.VARNAME[ivar] ;
  bool KEEP = false;
  int  j, k ;

  // -------- BEGIN ------------

  // check option to keep only use-selected list of varnames
  for ( k=0; k < INPUTS.NVARNAMES_KEEP; k++ ) {
    if ( strcmp(VARNAME,INPUTS.VARNAMES_KEEP[k]) == 0 ) { KEEP=true;}
  }
  if ( ivar>0 && INPUTS.NVARNAMES_KEEP > 0 && !KEEP ) { return(1); }

  // - - - - - -
  // no SNANA file yet
  if ( IFILE_FIRST_SNANA < 0 ) { return(0); } 

  // never skip 1st SNANA file.
  if ( ifile == IFILE_FIRST_SNANA ) { return(0) ; }  

  for(j=0; j < NVARNAME_1ONLY; j++ ) {
    if ( strcmp(VARNAME,VARNAME_1ONLY[j]) == 0 ) { return(1) ; }
  }

  return(0);

} // end of SKIP_VARNAME


// ====================================
void freeVar_TMP(int ifile, int NVARTOT, int NVARSTR, int MAXLEN) {

  // Aug 2013
  // Free _TMP arrays so that they can be re-allocated
  // with a different number of variables and SN.

  int ivar, isn ;

  for ( ivar=0; ivar < NVARTOT; ivar++ ) {

    if ( ivar < NVARSTR ) {

      for ( isn=0; isn < MAXLEN; isn++ ) 
	{ free(FITRES_VALUES.STR_TMP[ivar][isn]) ; }

      free( FITRES_VALUES.STR_TMP[ivar]  ) ;
    }

    free( FITRES_VALUES.FLT_TMP[ivar] ) ;

  }  // ivar

  free(FITRES_VALUES.FLT_TMP);
  free(FITRES_VALUES.STR_TMP);

} // end of freeVar_TMP

// =====================================
void  fitres_malloc_flt(int ifile, int NVAR, int MAXLEN) {

  // allocate memory for FITRES_VALUES.TMP to read current 
  // fitres file, and extend memory for FITRES_VALUES.FLT_ALL 
  // to store all fitres values.
  // NVAR is the number of variables to read from this fitres file.
  // MAXLEN is an estimate of the max array length to allocate.

  int ivar, isn, IVAR_ALL, NTOT, MEMF ;
  char fnam[] = "fitres_malloc_flt" ;  (void)fnam;

  // ---------- BEGIN ------------

  printf("\t Allocate fitres memory for NVAR=%d and MAXLEN=%d (ifile=%d)\n",
	 NVAR, MAXLEN, ifile );

  // redo malloc on TMP arrays for each fitres file
  MEMF      = (NVAR+1) * sizeof(float*) ;
  FITRES_VALUES.FLT_TMP = (float **)malloc(MEMF) ;

  // -----------------------------------
  NTOT = NVARALL_FITRES + NVAR + 1 ;
  MEMF = sizeof(float*) * NTOT ;

  if (ifile == 0 ) 
    { FITRES_VALUES.FLT_ALL = (float**)malloc(MEMF); }
  else  
    { FITRES_VALUES.FLT_ALL = (float**)realloc(FITRES_VALUES.FLT_ALL,MEMF); }

  
  for ( ivar=0; ivar < NVAR; ivar++ ) {

    MEMF = sizeof(float  ) * MAXLEN ;
    IVAR_ALL = NVARALL_FITRES + ivar ;

    FITRES_VALUES.FLT_TMP[ivar]     = (float  *)malloc(MEMF);
    FITRES_VALUES.FLT_ALL[IVAR_ALL] = (float  *)malloc(MEMF);    

    for ( isn=0; isn < MAXLEN; isn++ ) {
      USEDCID[isn] = false ;
      FITRES_VALUES.FLT_TMP[ivar][isn]     = INPUTS.NULLVAL_FLOAT ;
      FITRES_VALUES.FLT_ALL[IVAR_ALL][isn] = INPUTS.NULLVAL_FLOAT ;
    }
  }


} // end of fitres_malloc_flt




// =====================================
void  fitres_malloc_str(int ifile, int NVAR, int MAXLEN) {

  // allocate memory for string-variables
  // NVAR is the number of string variables in this fitres file.
  // Note that NVAR >= 1 because the CID string must always
  // be there.
  //
  // Apr 27 2020: init STR_ALL and STR_TMP to 'NULL'

  char fnam[] = "fitres_malloc_str" ;  (void)fnam;
  int ivar, IVAR_ALL, isn, MEMC, NTOT ;
  
  // ---------- BEGIN ------------

  printf("\t Allocate string memory for NVAR=%d and MAXLEN=%d \n",
	 NVAR, MAXLEN );

  // re-do malloc on TMP arrays for each fitres file

  MEMC                    = (NVAR+1) * sizeof(char**) ;
  FITRES_VALUES.STR_TMP   = (char***)malloc(MEMC) ; 

  // -----------------------------------
  NTOT = NVARSTR_FITRES + NVAR + 1 ;
  MEMC = NTOT * sizeof(char**);

  if (ifile == 0 ) 
    { FITRES_VALUES.STR_ALL = (char***)malloc(MEMC) ; }
  else 
    { FITRES_VALUES.STR_ALL = (char***)realloc(FITRES_VALUES.STR_ALL,MEMC); }

  
  for ( ivar=0; ivar < NVAR; ivar++ ) {

    IVAR_ALL = NVARSTR_FITRES + ivar ;

    // allocate SN-dimension
    MEMC = sizeof(char*) * MAXLEN ;
    FITRES_VALUES.STR_TMP[ivar]      = (char**)malloc(MEMC);
    FITRES_VALUES.STR_ALL[IVAR_ALL]  = (char**)malloc(MEMC);    

    // allocate chars for each string argument
    MEMC = MXSTRLEN * sizeof(char)  ;
    for ( isn=0; isn < MAXLEN; isn++ ) {
      FITRES_VALUES.STR_TMP[ivar][isn]     = (char*)malloc(MEMC);
      FITRES_VALUES.STR_ALL[IVAR_ALL][isn] = (char*)malloc(MEMC);
      sprintf(FITRES_VALUES.STR_TMP[ivar][isn],"%s"    , DEFAULT_NULLVAL_STRING) ;
      sprintf(FITRES_VALUES.STR_ALL[IVAR_ALL][isn],"%s", DEFAULT_NULLVAL_STRING) ;
   
    } // isn
  }  // ivar


} // end of fitres_malloc_str

// ===================================
void malloc_NMATCH_PER_EVT(int N) {
  int i;
  NMATCH_PER_EVT = (char*) malloc( N * sizeof(char) );
  for(i=0; i < N; i++ ) { NMATCH_PER_EVT[i] = 0 ; }
} 

// ===================================
int NMATCH_VARNAME(char *ctag , int ntlist ) {

  // Returns number of *ctag matches in first "ntlist"
  // elements of CTAG array
  // Jun 7 2020: match with ignoreCase

  int i, NMATCH, OVP ;

  NMATCH = 0;

  for ( i=0; i < ntlist; i++ ) {
    OVP    = strcmp_ignoreCase(ctag,VARNAME_COMBINE[i]) ;
    if ( OVP == 0 )  { NMATCH++ ; }
  }

  return NMATCH;

} // end of NMATCH_VARNAME


// =========================================
void  print_stats(void) {

  // Created Jan 4 2021
  // print summary as follows

  //   ifile  NEVT_READ  NEVT_MISSING 
  //
  // and then
  //   NEVT_COMMON: 
  //

  int NFFILE = INPUTS.NFFILE ;
  int ifile, isn ;
  char key_grep[] = "SUMMARY:" ;

  // ------------ BEGIN ------------

  sprintf(BANNER,"FILE_STATISTICS %s", key_grep );
  print_banner(BANNER);

  printf("%s \n", key_grep);
  printf("%s   ifile   NEVT_READ   NEVT_MISSING \n", key_grep);
  printf("%s  ------------------------------------\n", key_grep);
  for(ifile=0; ifile < NFFILE; ifile++ ) {
    printf("%s   %2d    %8d   %8d \n",
	   key_grep, ifile,  NEVT_READ[ifile], NEVT_MISSING[ifile] );
    fflush(stdout);
  }
  printf("%s  ------------------------------------\n", key_grep);


  if ( NFFILE > 1 ) {
    for(isn=0; isn < NLIST_FIRST_FITRES; isn++ ) {
      if ( NMATCH_PER_EVT[isn] == NFFILE ) { NEVT_COMMON++; }
    }
    printf("%s NEVT_COMMON: %d  (%d missing in at least one file)\n\n", 
	   key_grep, NEVT_COMMON, NEVT_READ[0]-NEVT_COMMON );
    fflush(stdout);
  }

  return;

} // end print_stats

// =========================================
void WRITE_SNTABLE(void) {

  // Feb 2, 2013
  // create table.
  // by pre-processor flag.
  // This routine replaces NTUP_SHELL and WR_CWNT().
  //
  // Feb 26, 2017: if CIDint already exists, don't write out another one.

  char 
    OUTFILE[6][MXPATHLEN] 
    ,tableVar[60]
    ,*ptrSTR
    ,BLOCKVAR[]   = "VAR"     
    ,openOpt[40], CCIDint[40]
    ;

  double zHD;
  int GZIPFLAG = 0 ;
  int ivar, ivarstr, isn, ICAST, CIDint, NOUT, out, SKIP ;
  int IFILETYPE; (void)IFILETYPE;
  int LTRACE = 0;
  char  fnam[] = "WRITE_SNTABLE" ;  (void)fnam;
  // --------------- BEGIN ------------

  NOUT = 0 ;
  OUTFILE[NOUT][0] = 0 ;
  NWRITE_SNTABLE = 0 ;


#ifdef USE_ROOT
  if ( CREATEFILE_ROOT )  { 
    sprintf(OUTFILE[NOUT], "%s.%s", 
	    INPUTS.OUTPREFIX_COMBINE, ptrSuffix_root ); 
    sprintf(openOpt,"%s new", ptrSuffix_root);
    IFILETYPE = TABLEFILE_OPEN(OUTFILE[NOUT],openOpt, fnam );
    NOUT++ ;
  }
#endif


#ifdef USE_NPZ
  if ( IFILETYPE_INPUT == IFILETYPE_NPZ )  {   // Nov 2026: npz in -> npz out
    // name contains a dot, so the npz writer uses it as the full file name
    if ( strlen(INPUTS.OUTFILE_TEXT) > 1 ) 
      { sprintf(OUTFILE[NOUT], "%s", INPUTS.OUTFILE_TEXT); }
    else
      { sprintf(OUTFILE[NOUT], "%s.%s", INPUTS.OUTPREFIX_COMBINE, SUFFIX_NPZ_COMBINE); }
    if ( strstr(OUTFILE[NOUT],".gz") != NULL ) 
      { printf("\n WARNING: ignore .gz extension for npz output.\n"); }
    IFILETYPE = TABLEFILE_OPEN(OUTFILE[NOUT], "npz new", fnam); 
    NOUT++ ;
  }
#endif

#ifdef USE_TEXT
  if ( CREATEFILE_TEXT && IFILETYPE_INPUT != IFILETYPE_NPZ )  { 
    if ( LTRACE ) { printf(" xxx %s: TRACE-1 \n", fnam); fflush(stdout); }
    sprintf(OUTFILE[NOUT], "%s.%s", 
	    INPUTS.OUTPREFIX_COMBINE, ptrSuffix_text ); 
    outFile_text_override(OUTFILE[NOUT],&GZIPFLAG); 
    sprintf(openOpt,"%s new", ptrSuffix_text);
    if ( LTRACE ) { printf(" xxx %s: TRACE-2 \n", fnam); fflush(stdout); }
    IFILETYPE = TABLEFILE_OPEN(OUTFILE[NOUT], openOpt, fnam); 
    if ( LTRACE ) { printf(" xxx %s: TRACE-3 \n", fnam); fflush(stdout); }
    NOUT++ ;
  }
#endif

  printf("\n   Create combined SNTable with %d variables \n", 
	 NVAR_WRITE_COMBINED );

  SNTABLE_CREATE(TABLEID_COMBINE, TABLENAME_COMBINE, "combine_fitres", "KEY" ) ;

  ADD_SNTABLE_COMMENTS() ;

  // check of CIDint is already there (Feb 2017)
  int CIDint_EXISTS = 0 ;
  int GALID_EXISTS = 0 ;
  for ( ivar=0; ivar < NVARALL_FITRES; ivar++ ) {
    if ( strcmp(VARNAME_COMBINE[ivar],"CIDint")==0 ) { CIDint_EXISTS=1; }
    if ( strcmp(VARNAME_COMBINE[ivar],"GALID") ==0 ) { GALID_EXISTS=1; }
  }


  for ( ivar=0; ivar < NVARALL_FITRES; ivar++ ) {

    ICAST = ICAST_FITRES_COMBINE[ivar] ;

    if ( ICAST < 0 ) {  continue ; }

    if ( ICAST == ICAST_C ) {
      int MXLEN ;
      MXLEN = maxlen_varString(VARNAME_COMBINE[ivar]);

      // include char CCID & integer CID representation for CID
      if ( ivar == 0 ) {

	if ( GALID_EXISTS ) 
	  { sprintf(tableVar, "GALID:C*%d ", MXLEN ); }
	else
	  { sprintf(tableVar, "CCID:C*%d ", MXLEN ); }
	
	SNTABLE_ADDCOL(TABLEID_COMBINE, BLOCKVAR, 
		       TABLEROW_VALUES.CCID, tableVar, 1 ) ;

	if ( CIDint_EXISTS == 0 && GALID_EXISTS==0 ) {
	  sprintf(tableVar, "CIDint:I" );  
	  SNTABLE_ADDCOL(TABLEID_COMBINE, BLOCKVAR, 
			 &TABLEROW_VALUES.CIDint, tableVar, 1 ) ;
	}
      }
      else {       
	ivarstr = IVARSTR_STORE[ivar];
	sprintf(tableVar,"%.*s:C*%d", MXCHAR_VARNAME-5, VARNAME_COMBINE[ivar], MXLEN );  
	SNTABLE_ADDCOL(TABLEID_COMBINE, BLOCKVAR, 
	TABLEROW_VALUES.STR[ivarstr], tableVar, 1 ) ;
      }

    }
    else if ( ICAST == ICAST_I ) {
      // Nov 28 2026: write integer columns (e.g., IDSURVEY) as int, not float
      sprintf(tableVar,"%.*s:I", MXCHAR_VARNAME-5, VARNAME_COMBINE[ivar] );  
      SNTABLE_ADDCOL(TABLEID_COMBINE, BLOCKVAR, 
		     &TABLEROW_VALUES.INT[ivar], tableVar, 1) ;
    }
    else {
      sprintf(tableVar,"%.*s:F", MXCHAR_VARNAME-5, VARNAME_COMBINE[ivar] );  
      SNTABLE_ADDCOL(TABLEID_COMBINE, BLOCKVAR, 
		     &TABLEROW_VALUES.FLT[ivar], tableVar, 1) ;
    }

  }    // ivar


  // ------------------------------
  printf("   Fill combined table with %d rows ... \n", NLIST_FIRST_FITRES );
  fflush(stdout);

  if ( INPUTS.DOzCUT ) {
    printf("\n ONLY WRITE EVENTS with %.3f < zHD < %.3f \n\n",
	   INPUTS.CUTWIN_zHD[0], INPUTS.CUTWIN_zHD[1] );
    fflush(stdout);
  }

  for ( isn = 0; isn < NLIST_FIRST_FITRES ; isn++ ) {

    TABLEROW_VALUES.CIDint = -999;
    sprintf(TABLEROW_VALUES.CCID,"xxx ");

    for ( ivar=0; ivar < NVARALL_FITRES; ivar++ ) {

      ICAST = ICAST_FITRES_COMBINE[ivar] ;
      if ( ICAST < 0 ) { continue ; }

      if ( ICAST == ICAST_C )  { 
	ivarstr = IVARSTR_STORE[ivar];
	ptrSTR  = TABLEROW_VALUES.STR[ivarstr] ;

	sprintf(ptrSTR,"%s", FITRES_VALUES.STR_ALL[ivarstr][isn]);

	if ( ivar == 0 ) {
	  // Dec 8 2014 (trailing blank is for text format only; no blank in npz)
	  if ( IFILETYPE_INPUT == IFILETYPE_NPZ ) 
	    { sprintf(TABLEROW_VALUES.CCID, "%s", ptrSTR); }
	  else
	    { sprintf(TABLEROW_VALUES.CCID, "%s ", ptrSTR); }
	  CIDint = atoi(ptrSTR); 
	  sprintf(CCIDint,"%d", CIDint);
	  if ( strcmp(CCIDint,ptrSTR) == 0 ) 
	    { TABLEROW_VALUES.CIDint = CIDint; } // CCID is already int
	  else { 
	    // CCID is a string, so integer CIDint increments
	    TABLEROW_VALUES.CIDint = isn ; 
	  }
	}


      }
      else
	{ 
	  TABLEROW_VALUES.FLT[ivar] = FITRES_VALUES.FLT_ALL[ivar][isn];  
	  if ( ICAST == ICAST_I ) 
	    { TABLEROW_VALUES.INT[ivar] = (int)lroundf(TABLEROW_VALUES.FLT[ivar]); }
	}
      
      /*
      float VAL = TABLEROW_VALUES.FLT[ivar];
      if ( ivar == 54 && VAL < 0.0 ) {
	printf(" xxx %s: CID=%d  %s = %le \n", 
	       fnam, CIDint,  VARNAME_COMBINE[ivar], 
	       TABLEROW_VALUES.FLT[ivar] );
	fflush(stdout);
	}  */


    } // ivar

    SKIP = 0 ;
    if ( INPUTS.DOzCUT ) {
      zHD = TABLEROW_VALUES.FLT[IVAR_zHD];
      if ( zHD < INPUTS.CUTWIN_zHD[0] ) { SKIP = 1; }
      if ( zHD > INPUTS.CUTWIN_zHD[1] ) { SKIP = 1; }
    }
    if ( SKIP ) { continue ; }

    NWRITE_SNTABLE++ ;
    SNTABLE_FILL(TABLEID_COMBINE);

    // Jan 2020: stop if -mxrow
    if ( isn >= INPUTS.MXROW_READ-1 ) {
      printf("\n\t STOP AFTER WRITING %d ROWS. \n\n", isn);
      fflush(stdout);  goto DONE_FILL ;
    }
    
  } // isn

 DONE_FILL:

  // close it
  for(out=0; out < NOUT; out++ ) 
    { TABLEFILE_CLOSE(OUTFILE[out]);  }

  // check gzip option
  if ( GZIPFLAG )  { 
    char cmd[400];
    sprintf(cmd,"gzip %s", INPUTS.OUTFILE_TEXT);
    int isys = system(cmd);  (void)isys; 
  }

  return;

} // end of WRITE_SNTABLE


// ====================================================
void outFile_text_override(char *outFile, int *GZIPFLAG) {

  // June 2019
  // if user-input OUTFILE_TEXT is set, then set 
  //  outFile = OUTFILE_TEXT.
  //
  // If there is a .gz extension on OUTFILE_TEXT,
  // remove .gz extension and set *GZIPFLAG=1.

  char *OUTFILE_TEXT = INPUTS.OUTFILE_TEXT ;
  int LEN = strlen(OUTFILE_TEXT) ;

  // -------------- BEGIN -------------
  if ( LEN <2 ) { return; }

  // check for .gz extension

  if ( strstr(OUTFILE_TEXT,".gz") != NULL )
    { OUTFILE_TEXT[LEN-3] = 0;  *GZIPFLAG=1; }

  sprintf(outFile,"%s", OUTFILE_TEXT);


  return ;

} // end outFile_text_override

// ==================================
void  ADD_SNTABLE_COMMENTS(void) {

  // Call STORE_TABLEFILE_COMMENT(comment)
  // May 2 2019: [120] -> [MXPATHLEN]
  //
  // Oct 30 2026: break each comment read from first file into
  //              KEY and STRING and update HEADER dictionary for output.
  
  int  NLINE = READTABLE_POINTERS.NLINE_TABLECOMMENT;
  int  iline, NWD, iwd ;
  char *ptr_comment, KEY_STRING[60], VAL_STRING[MXPATHLEN], wd[MXPATHLEN] ;
  char fnam[] = "ADD_SNTABLE_COMMENTS" ;  (void)fnam;
  // ------------ BEGIN ------------

  for(iline=0; iline < NLINE; iline++ ) {
    ptr_comment = READTABLE_POINTERS.TABLECOMMENT[iline];
    //printf(" xxx %s  %d : %s \n", fnam, iline, ptr_comment);

    NWD = store_PARSE_WORDS(MSKOPT_PARSE_WORDS_STRING, ptr_comment, fnam);
    
    if ( NWD < 3 ) {
      APPEND_TABLEFILE_HEADER(TABLEID_COMBINE, "", "", fnam);
    }
    else {
      iwd = 1;
      get_PARSE_WORD(0, iwd, KEY_STRING, fnam );
      VAL_STRING[0] = 0;
      for(iwd=2; iwd < NWD; iwd++ ) {
	get_PARSE_WORD(0, iwd, wd, fnam );
	catVarList_with_sep(VAL_STRING, wd, " ");
      }
      APPEND_TABLEFILE_HEADER(TABLEID_COMBINE, KEY_STRING, VAL_STRING, fnam);
    }

    fflush(stdout);
  }

  // Nov 2026: add keys identifying this program and number of combined files
  // (keys include trailing colon, same as keys copied from input header)
  APPEND_TABLEFILE_HEADER(TABLEID_COMBINE, "PROGRAM_COMBINE:", 
			  "combine_fitres.exe", fnam);
  sprintf(VAL_STRING, "%d", INPUTS.NFFILE);
  APPEND_TABLEFILE_HEADER(TABLEID_COMBINE, "NFILE_COMBINED:", VAL_STRING, fnam);

  return;

} // end of WRITE_TABLE_COMMENTS

// ======================================
int  maxlen_varString(char *varName) {

  // Jan 2014
  // return max string length for variable nameed *varName.
  // Dec 4 2016: add VERSION
  // Nov 2023: check for  GALID

  int MXLEN ;
  MXLEN = MXSTRLEN ;

  if ( strcmp(varName,"CID") == 0 ) 
    { MXLEN = MXSTRLEN_CID; }

  if ( strcmp(varName,"CCID") == 0 ) 
    { MXLEN = MXSTRLEN_CID; }

  if ( strcmp(varName,"GALID") == 0 ) 
    { MXLEN = MXSTRLEN_CID; }

  if ( strcmp(varName,"STARID") == 0 ) 
    { MXLEN = MXSTRLEN_CID; }

  if ( strcmp(varName,"ROW") == 0 ) 
    { MXLEN = MXSTRLEN_CID; }

  if ( strcmp(varName,"BAND") == 0 ) 
    { MXLEN = MXSTRLEN_BAND; }
  
  if ( strcmp(varName,"FIELD") == 0 ) 
    { MXLEN = MXSTRLEN_FIELD; }

  if ( strcmp(varName,"IAUC_NAME") == 0 ) 
    { MXLEN = MXSTRLEN_CID; }

  if ( strcmp(varName,"VERSION") == 0 ) 
    { MXLEN = MXSTRLEN_VERSION; }


  return MXLEN ;

} // end of void  maxlen_varString


// =========================================
void relabel_rownum(int ifile) {

  int N0  = NEVT_READ[0];
  int NSN = NEVT_READ[ifile];
  int isn, rownum=0 ;

  char fnam[] = "relabel_rownum"; (void)fnam;
  
  // --------- BEGIN ----------

  if ( NSN != N0 ) {
    sprintf(c1err,"--rowmatch option requires same NSN per file, but ...");
    sprintf(c2err,"NSN = %d,%d for ifile = %d, %d ",
	    NSN, N0, ifile, 0);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err); 	
  }

  printf("   %s for ifile=%d \n", fnam, ifile); fflush(stdout);

  for(isn=0; isn < NSN; isn++ ) {   
    rownum++ ;
    sprintf(FITRES_VALUES.STR_TMP[IVARSTR_CCID][isn],"%d", rownum);
  }


  return;
} // end relabel_rownum



void WRITE_YAML(void) {
  
  FILE *fp;
  char *outfile = INPUTS.OUTFILE_YAML;
  double t_tot = (t_end - t_start)/60.0;  // total proc time, minutes
  char fnam[] = "WRITE_YAML";  (void)fnam;  
  
  // ------------ BEGIN ---------------
  if ( strlen(outfile) == 0 ) { return; }

  fp = fopen(outfile, "wt") ;
  fprintf(fp,"%s:  %d  # number of common events in combined file\n", 
	  YAMLKEY_ABORT_IF_ZERO, NWRITE_SNTABLE);
  fprintf(fp,"NFILE_COMBINE: %d \n", INPUTS.NFFILE);
  fprintf(fp,"NEVT_COMMON:   %d \n", NWRITE_SNTABLE );
  fprintf(fp,"CPU_MINUTES:   %.3f\n", t_tot );
  fclose(fp) ;

  return;
} // end WRITE_YAML

bool is_csv_file(char *file_name) {
  bool is_csv = false;
  if ( strstr(file_name,".csv") != NULL ) { is_csv = true; }
  if ( strstr(file_name,".CSV") != NULL ) { is_csv = true; }
  return is_csv ;
}
bool is_npz_file(char *file_name) {
  bool is_npz = false;
  if ( strstr(file_name,".npz") != NULL ) { is_npz = true; }
  if ( strstr(file_name,".NPZ") != NULL ) { is_npz = true; }
  return is_npz ;
}
