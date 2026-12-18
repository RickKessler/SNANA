/************************************************
 Created Feb 2013, R.Kessler

 Function tree, where MAIN refers to main program
 calling functions in this file.

 MAIN  (see SNFILE_OUT_INIT in snana.car)
   --> TABLEFILE_INIT()     ! required
   --> TABLEFILE_OPEN(...)  ! required

       The above routines are called only from snana.car


  The following CCID loop is written specific to each program
  (snana.exe, snlc_fit.exe, psnid.exe)


 To make an optional table (ntuple-like object)
     SNTABLE_CREATE(ID, NAME);
     SNTABLE_ADDCOL(ID, BLOCK, ptrVar_1, VARNAMES_1 );
     SNTABLE_ADDCOL(ID, BLOCK, ptrVar_2, VARNAMES_2 );
     ...
     SNTABLE_ADDCOL(ID, BLOCK, ptrVar_N, VARNAMES_N );
     SNTABLE_FILL(ID); 



  HISTORY

 Mar 28 2016:
   + check NVAR_ADDCOL_TOT < MXVAR_TABLE; abort otherwise

 Sep 12 2016: allow reading column into 1 or 2 different arrays.
              See .NPTR[ivar]. Need by SALT2mu to read some info
              into redundant CUTWIN array.

 Jan 27 2020: abort of no extension for root or hbook file;
              see TABLEFILE_OPEN.

 May 04 2020: add MARZ output option.

 May 30 2020: include sndata.h and remove a few redundant define statements
               in sntools_outout.h

 Nov 04 2023: add VBOSE arg to CDTOPDIR_OUTPUT to enable codes to
              suppress output for long batch jobs.

 Dec 03 2026: remove obsolete SNLCPAK/SPECPAK code (HPAK_LEGACY) and MARZ
              output option. SNLCPAK_USE_ROOT -> ROOT_OUTPUT_OPEN.

************************************************/

#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <stdbool.h>
#include <unistd.h>
#include <time.h>
#include <math.h>
#include <ctype.h>
#include <sys/stat.h>
#include <strings.h>   // strcasecmp

// #include "sntools.h"
#include "sndata.h"
#include "sntools_table.h"


// include the package-specific code(s) here.

#ifdef USE_ROOT
#include "sntools_table_root.c"
#endif

#ifdef USE_TEXT
#include "sntools_table_text.c"
#endif

#ifdef USE_NPZ
#include "cnpy.cpp"
#include "cnpy.h"    
#include "sntools_table_npz.c"
#endif



// ===============================================
void TABLEFILE_INIT(void) {

  // Created April 2014
  // general init of global flags.  
  // This function must be called once before any
  // other function below. If you forget, then the
  // next function call will abort.

  int o,t ;
  char *s ;
  char U[] = "UNKNOWN" ;
  char fnam[] = "TABLEFILE_INIT" ;  (void)fnam;

  // -------------- BEGIN --------------

  if ( CALLED_TABLEFILE_INIT == 740 ) { return ; } // Jan 11, 2017
  CALLED_TABLEFILE_INIT = 740 ; // anything but 0
  NOPEN_TABLEFILE =  NFILE_AUTOSTORE =  NREAD_AUTOSTORE = 0 ;

  SNTABLE_CREATE_INFO.NTABLE = 0 ;
  for(t=0; t < MXTABLE; t++ ) { SNTABLE_CREATE_INFO.HEADER_DICT[t].N_ITEM = 0 ; SNTABLE_CREATE_INFO.HEADER_DICT[t].N_UPDATED = 0 ; }
  // -------------------------------

  // ------ misc inits -------
  OUTLIER_INFO.USEFLAG = 0 ;
  NLINE_TABLECOMMENT = 0 ;


  for(o=0; o < MXOPENFLAG; o++ ) {
    sprintf(STRING_TABLEFILE_OPENFLAG[o],"%s", U) ; 
    for(t=0; t < MXTABLEFILETYPE; t++ ) {

      if ( o == 0 ) {
	FIRSTCALL_TABLEFILE_OPEN[t] = 1; // init to true
	sprintf(STRING_TABLEFILE_TYPE[t], "%s", U) ;
	sprintf(STRING_IDTABLE_SNANA[t],  "%s", U) ;
	sprintf(STRING_IDTABLE_FITRES[t], "%s", U) ;
	sprintf(STRING_IDTABLE_OUTLIER[t], "%s", U) ;
      } 

      NAME_TABLEFILE[o][t][0] = 0 ;
      USE_TABLEFILE[o][t] = 0 ;
    }
  }

  get_SNANA_VERSION(SNANA_VERSION);
  SNTABLE_VERSION_PHOTOMETRY[0] = 0 ; 

  ADDCOL_VARLIST_LAST[0] = 0 ;

  s = STRING_TABLEFILE_TYPE[IFILETYPE_NULL]  ;  sprintf(s,"NULL");
  s = STRING_TABLEFILE_TYPE[IFILETYPE_ROOT]  ;  sprintf(s,"ROOT");
  s = STRING_TABLEFILE_TYPE[IFILETYPE_TEXT]  ;  sprintf(s,"TEXT");
  s = STRING_TABLEFILE_TYPE[IFILETYPE_NPZ]   ;  sprintf(s,"NPZ");

  s = STRING_TABLEFILE_OPENFLAG[OPENFLAG_NULL]  ;  sprintf(s,"NULL");
  s = STRING_TABLEFILE_OPENFLAG[OPENFLAG_NEW]   ;  sprintf(s,"NEW" );
  s = STRING_TABLEFILE_OPENFLAG[OPENFLAG_READ]  ;  sprintf(s,"READ");

  s = STRING_IDTABLE_SNANA[IFILETYPE_ROOT]  ; sprintf(s,"SNANA");
  s = STRING_IDTABLE_SNANA[IFILETYPE_TEXT]  ; sprintf(s,"SNANA");
  s = STRING_IDTABLE_SNANA[IFILETYPE_NPZ]   ; sprintf(s,"SNANA");

  s = STRING_IDTABLE_FITRES[IFILETYPE_ROOT]  ; sprintf(s,"FITRES");
  s = STRING_IDTABLE_FITRES[IFILETYPE_TEXT]  ; sprintf(s,"FITRES");
  s = STRING_IDTABLE_FITRES[IFILETYPE_NPZ]   ; sprintf(s,"FITRES");

  s = STRING_IDTABLE_OUTLIER[IFILETYPE_ROOT]  ; sprintf(s,"OUTLIER");
  s = STRING_IDTABLE_OUTLIER[IFILETYPE_TEXT]  ; sprintf(s,"OUTLIER");
  s = STRING_IDTABLE_OUTLIER[IFILETYPE_NPZ]   ; sprintf(s,"OUTLIER");

  // useful string for cast manipulations
  sprintf(CCAST_TABLEVAR," CISF---D-------L--" );


#ifdef USE_TEXT
  FILEPREFIX_TEXT[0] = 0 ;
#endif

#ifdef USE_NPZ
  FILEPREFIX_NPZ[0] = 0;
#endif

} // end of TABLEFILE_INIT

void tablefile_init__(void) {  TABLEFILE_INIT();  }

// =====================================
int get_TABLEFILE_TYPE(char *FILENAME) {

  // Oct 19 2026: fix ifdef around ISFILE_TEXT (bug found by Claude)

#ifdef USE_ROOT
  if ( ISFILE_ROOT (FILENAME) ) { return IFILETYPE_ROOT ; }
#endif

#ifdef USE_NPZ
  // Nov 2026: check NPZ before TEXT because ISFILE_TEXT may open and scan the file
  if ( ISFILE_NPZ (FILENAME) ) { return IFILETYPE_NPZ ; }
#endif

#ifdef USE_TEXT
  if ( ISFILE_TEXT (FILENAME) ) { return IFILETYPE_TEXT ; }
#endif

  // if we get here we did not find a valid type so return null value
  return -9;

} // end of TABLEFILE_TYPE

// ==================================================
int TABLEFILE_OPEN(char *FILENAME, char *STRINGOPT, char *callFun) {

  // Created Apr 26 2014 by R.Kessler
  // Determine file type ( root, ...) based on suffix
  // of file name, then open it. 
  //
  // STRINGOPT is a list of option-keys:
  // -  new   -> open and create new file for writing
  // -  read  -> open existing file for readonly
  // -  q     -> quiet mode; don't print anything to screen
  // -  root or hbook or text -> use explicit file type; ignore suffix.
  //
  // and note that all string-options are case-insensitive so
  // that new or NEW will work, q or Q, etc ...
  //
  // STRINGOPT Examples:
  //   STRINGOPT = 'new'       ! open new file, use suffix for file-type
  //   STRINGOPT = 'READ q'    ! open existing file, quiet mode
  //   STRINGOPT = 'NEW ROOT'  ! open new root file, ignore suffix.
  //
  // Finally, at any given time 1 NEW and 1 OLD file can be
  // opened for each file type so that reading and writing
  // can be done simultaneously.
  // Also, 1 hbook and 1 root file can be opened for output;
  // but cannot open 2 output-hbook files or 2 output-root files.
  //
  // Oct 14 2014: call new function OPEN_TEXTFILE(...) for read-mode
  // Jul 13 2020: declare *ENV and *FMT (used if HBOOK is NOT defined)
  // Jun 27 2026: pass callFun and print fnam to show who calls this
  // Oct 10 2026: check for npz

  int  OPEN_FLAG, TYPE_FLAG, OPT_Q, USE_CURRENT, IERR ;
  char *ptrtok, local_STRINGOPT[80], ctmp[20];

  char fnam[200];
  char fnam0[] = "TABLEFILE_OPEN";
  concat_callfun_plus_fnam(callFun, fnam0, fnam);

  // ---------------------- BEGIN ---------------------

  TABLEFILE_INIT_VERIFY(fnam, FILENAME) ;

  printf(" %s: \n", fnam); fflush(stdout);

  OPEN_FLAG = TYPE_FLAG = OPT_Q = IERR = 0 ;
  
  // define allowed keys in STRINGOPT
  char key_new[]   = "new" ;  // --> write
  char key_read[]  = "read" ;
  char key_q[]     = "q" ;

  // define extensions
  char key_root[]  = "root"  ;
  char key_text[]  = "text"  ;
  char key_npz[]   = "npz"   ;

  sprintf(local_STRINGOPT,"%s", STRINGOPT);
  ptrtok = strtok(local_STRINGOPT," "); // split string

  while ( ptrtok != NULL ) {
    sprintf(ctmp, "%s", ptrtok );

    if ( strcmp_ignoreCase(ctmp,key_new)  == 0 ) 
      { OPEN_FLAG  = OPENFLAG_NEW ; }

    else if ( strcmp_ignoreCase(ctmp,key_read) == 0 ) 
      { OPEN_FLAG = OPENFLAG_READ ;  }

    else if ( strcmp_ignoreCase(ctmp,key_q)    == 0 ) 
      { OPT_Q    = 1; }  // quiet mode

    else if ( strcmp_ignoreCase(ctmp,key_root) == 0 ) 
      { TYPE_FLAG = IFILETYPE_ROOT ; }

    else if ( strcmp_ignoreCase(ctmp,key_text) == 0 ) 
      { TYPE_FLAG = IFILETYPE_TEXT ; }

    else if ( strcmp_ignoreCase(ctmp,key_npz) == 0 ) 
      { TYPE_FLAG = IFILETYPE_NPZ ; }

    else {
      sprintf(MSGERR1,"Invalid option '%s'", ctmp);
      sprintf(MSGERR2,"in STRINGOPT = '%s' ", STRINGOPT);
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2); 
    }

    ptrtok = strtok(NULL," " );
  }


  // make sure table file has some kind of extension (Jan 2020)
  if ( TYPE_FLAG == IFILETYPE_ROOT ) {
    if ( strchr(FILENAME,'.') == NULL ) {
      sprintf(MSGERR1,"Missing extension for FILENAME = '%s' ", FILENAME);
      sprintf(MSGERR2,"Add valid extension: "
	      "e.g., '.ROOT',  '.TEXT', '.fits' " );
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2); 
    }
  }


  // --------------------------------------------------
  // if file-type is not passed explicitly, then  analyze suffix.

  if ( TYPE_FLAG == 0 ) {   

#ifdef USE_ROOT
    if ( ISFILE_ROOT(FILENAME) )  {  TYPE_FLAG = IFILETYPE_ROOT ; }
    if ( TYPE_FLAG > 0 ) { goto ISFILE_DONE ; }
#endif

#ifdef USE_NPZ
    // this works for read-mode only because for writing
    // FILENAME is a prefix. Nov 2026: check NPZ before TEXT because
    // ISFILE_TEXT may open and scan unknown file types.
    if ( ISFILE_NPZ(FILENAME) )  {  TYPE_FLAG = IFILETYPE_NPZ ; }
    if ( TYPE_FLAG > 0 ) { goto ISFILE_DONE ; }
#endif

#ifdef USE_TEXT
    // Oct 2014: this works for read-mode only because for writing
    // FILENAME is a prefix.
    if ( ISFILE_TEXT(FILENAME) )  {  TYPE_FLAG = IFILETYPE_TEXT ; }
    if ( TYPE_FLAG > 0 ) { goto ISFILE_DONE ; }
#endif

  } // end of OPT_TYPE==0 check

  
 ISFILE_DONE:

  if( OPEN_FLAG > 0 && TYPE_FLAG > 0 ) 
    { USE_CURRENT = USE_TABLEFILE[OPEN_FLAG][TYPE_FLAG];  }
  else
    { USE_CURRENT = 0 ; }

  /*
  printf(" xxx %s: OPEN_FLAG=%d  TYPE_FLAG=%d  (%s) \n",
	 fnam, OPEN_FLAG, TYPE_FLAG, FILENAME);
  */

  // ---------------------------------------
  // check for fatal errors -> abort

  if ( OPEN_FLAG == 0 ) {
    print_preAbort_banner(fnam);
    printf("  file=\n %s\n", FILENAME);
    sprintf(MSGERR1,"Must specify 'new' or 'read' i STRINGOPT.");
    sprintf(MSGERR2,"Check STRINGTOP ='%s' argument.", STRINGOPT);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2); 
  }

  // abort if we still do not know the file type.
  if ( TYPE_FLAG == 0 ) {   
    print_preAbort_banner(fnam);
    printf("  file=\n %s\n", FILENAME);
    sprintf(MSGERR1,"Unknown table-file type");
    sprintf(MSGERR2,"STRINGOPT = '%s' ", STRINGOPT);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);     
  }

  if ( USE_CURRENT ) {
    print_preAbort_banner(fnam);
    printf("   file=\n %s\n", FILENAME);
    sprintf(MSGERR1,"%s %s file alread used.",
	    STRING_TABLEFILE_OPENFLAG[OPEN_FLAG],
	    STRING_TABLEFILE_TYPE[TYPE_FLAG] );
    sprintf(MSGERR2,"STRINGOPT='%s'", STRINGOPT);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2); 
  }

  // -----------------------------------------------------------
  // Determine stringOpt to pass to type-specific open function.

  char stringOpt[20] ;
  stringOpt[0] = 0 ;
  if ( OPEN_FLAG == OPENFLAG_NEW ) 
    { strcat(stringOpt,"N"); }

  if ( OPT_Q  ) 
    { strcat(stringOpt,"Q"); }

  // open file based on its type.


#ifdef USE_ROOT
  if ( TYPE_FLAG == IFILETYPE_ROOT ) {
    OPEN_ROOTFILE(FILENAME, stringOpt, &IERR, fnam);
    NOPEN_TABLEFILE++ ;
  }
#endif

#ifndef USE_ROOT
  if ( TYPE_FLAG == IFILETYPE_ROOT ) {
    char *FMT, ENV[200] ;
    FMT = STRING_TABLEFILE_TYPE[TYPE_FLAG];  // "ROOT"
    sprintf(ENV,"ROOT_DIR");                 // required ENV for make
    TABLEFILE_notCompiled_ABORT(FILENAME, FMT, ENV);  
  }
#endif

#ifdef USE_TEXT
  if ( TYPE_FLAG == IFILETYPE_TEXT ) {

    if ( OPEN_FLAG == OPENFLAG_NEW ) {
      char *PREFIX = FILENAME ;
      INIT_TEXTFILES(PREFIX) ; 
      NOPEN_TABLEFILE++ ;
    }
    else {
      char mode[] = "rt" ;
      OPEN_TEXTFILE(FILENAME,mode); // read mode
    }
  }
#endif


#ifdef USE_NPZ
  if ( TYPE_FLAG == IFILETYPE_NPZ ) {

    if ( OPEN_FLAG == OPENFLAG_NEW ) {
      char *PREFIX = FILENAME ;
      INIT_NPZFILES(PREFIX);
      NOPEN_TABLEFILE++ ;
    }
    else {
      OPEN_NPZFILE(FILENAME);
    }
  }
#endif


  

  // store USE-flag and filename
  sprintf(NAME_TABLEFILE[OPEN_FLAG][TYPE_FLAG], "%s", FILENAME);
  USE_TABLEFILE[OPEN_FLAG][TYPE_FLAG] = 1; 


  if ( IERR != 0 ) 
    { return -9 ; }  // generate error code
  else
    { return TYPE_FLAG ; }

} // end of TABLEFILE_OPEN

int  tablefile_open__(char *FILENAME, char *STRINGOPT, char *callFun ) {
  return TABLEFILE_OPEN(FILENAME,STRINGOPT, callFun);
}
		      

// ===================================
void TABLEFILE_CLOSE(char *FILENAME) {

  // Apr 2014, R.Kessler
  // Close file based on its type (text or npz or root) and how it was 
  // opened (new or read).  Note that input FILENAME here must 
  // match the name used to open the file (otherwise ABORT).
  //
  // Oct 19 2026: FILENAME == 'TEXT' or 'NPZ'  instead of "NULL"
  //
  int o, t, USE, NMATCH, OPEN_FLAG, TYPE_FLAG ;
  char fnam[] = "TABLEFILE_CLOSE" ;

  // --------------- BEGIN ---------------

  // get open & type info for FILENAME by string-matching to 
  // store list of opened files.

  USE = NMATCH = OPEN_FLAG = TYPE_FLAG = 0 ;
  for(o=0; o < MXOPENFLAG; o++ ) {
    for(t=0; t < MXTABLEFILETYPE; t++ ) {
      if ( strcmp(NAME_TABLEFILE[o][t],FILENAME) == 0 ) {
	USE     = USE_TABLEFILE[o][t] ;
	NMATCH += 1;  
	OPEN_FLAG = o; TYPE_FLAG = t ;
      }
    }
  }

  
  if ( strcmp(FILENAME,"TEXT") == 0  ) {
    TYPE_FLAG = IFILETYPE_TEXT ; 
  }
  else if ( strcmp(FILENAME,"NPZ") == 0 ) {
    TYPE_FLAG = IFILETYPE_NPZ ;   // Oct 19 2026
  }
  else {
    if ( NMATCH != 1 ) {    
      sprintf(MSGERR1,"Invalid NMATCH = %d  (USE=%d) for ", 
	      NMATCH,USE );
      sprintf(MSGERR2,"%s", FILENAME);
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);     
    }
    
    if ( USE == 0 ) {
      sprintf(MSGERR1,"Something weird: found MATCH to unused file=");
      sprintf(MSGERR2,"%s", FILENAME);
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);     
    }
  }


#ifdef USE_ROOT
  if(TYPE_FLAG == IFILETYPE_ROOT ) 
    { CLOSE_ROOTFILE(FILENAME,OPEN_FLAG); }
#endif

#ifdef USE_TEXT
  if(TYPE_FLAG == IFILETYPE_TEXT ) 
    { CLOSE_TEXTFILE(); }
#endif

#ifdef USE_NPZ
  if(TYPE_FLAG == IFILETYPE_NPZ ) 
    { CLOSE_NPZFILE(); }
#endif

  
 

  // ----------------------------------------------
  // reset info for this IO-flag and file-type;
  // e.g.., allows opening another read-only file.

  NAME_TABLEFILE[OPEN_FLAG][TYPE_FLAG][0] = 0 ;
  USE_TABLEFILE[OPEN_FLAG][TYPE_FLAG] = 0;

} // end of TABLEFILE_CLOSE


void tablefile_close__(char *FILENAME) { TABLEFILE_CLOSE(FILENAME); }



void APPEND_TABLEFILE_HEADER(int IDTABLE, const char *KEY_STRING, char *VAL_STRING, char *callFun) {

  // Created Oct 29 2026
  // Update header dictionary.

  int MEMC_KEY, MEMC_VAL ;

  TABLE_HEADER_DICT_DEF *HEADER_DICT ;
  int ITAB, i_dict ;

  char fnam[100];
  char fnam0[] = "APPEND_TABLEFILE_HEADER" ;
  concat_callfun_plus_fnam(callFun, fnam0, fnam);
  // --------- BEGIN -------- 

  if ( KEY_STRING == NULL || VAL_STRING == NULL ) { return; }  // avoid strlen(NULL)
  MEMC_KEY = (strlen(KEY_STRING) + 1 ) * sizeof(char);
  MEMC_VAL = (strlen(VAL_STRING) + 1 ) * sizeof(char);

  ITAB =  get_ITABLE_SPARSE(IDTABLE, fnam, 1 );
  HEADER_DICT = &SNTABLE_CREATE_INFO.HEADER_DICT[ITAB];

  if ( HEADER_DICT->N_ITEM >= MXKEY_TABLE_HEADER ) {   // bound was never checked
    sprintf(MSGERR1, "Too many header keys (MXKEY_TABLE_HEADER=%d) for IDTABLE=%d",
	    MXKEY_TABLE_HEADER, IDTABLE);
    sprintf(MSGERR2, "while adding KEY='%s'", KEY_STRING);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  // bail if this key has already been stored:
  for(i_dict = 0; i_dict < HEADER_DICT->N_ITEM; i_dict++ ) {
    if ( strcmp(KEY_STRING,HEADER_DICT->KEY_STRING[i_dict]) == 0 ) { return; }
  }

  i_dict = HEADER_DICT->N_ITEM ;

  HEADER_DICT->KEY_STRING[i_dict] = (char*) malloc(MEMC_KEY);
  HEADER_DICT->VAL_STRING[i_dict] = (char*) malloc(MEMC_VAL);

  sprintf(HEADER_DICT->KEY_STRING[i_dict], "%s", KEY_STRING);
  sprintf(HEADER_DICT->VAL_STRING[i_dict], "%s", VAL_STRING);

  HEADER_DICT->UPDATED[i_dict] = 0 ;
  HEADER_DICT->N_ITEM++ ;
  return;
} // end APPEND_TABLEFILE_HEADER

void append_tablefile_header__(int *IDTABLE, char *KEY_STRING, char *VAL_STRING, char *callFun) 
{ APPEND_TABLEFILE_HEADER(*IDTABLE, KEY_STRING,VAL_STRING, callFun); }


void UPDATE_TABLEFILE_HEADER(int IDTABLE, const char *KEY_STRING, char *VAL_STRING, char *callFun) {

  // Created Dec 2026
  // Replace the value of a key already stored with APPEND_TABLEFILE_HEADER.
  // Intended for values that are known only at the end (e.g., outlier fractions):
  //   * write a placeholder value when the table is created
  //   * call this function before TABLEFILE_CLOSE
  // NPZ: header dictionary is read when the table is closed, so no extra work.
  // TEXT: header was already written, so CLOSE_TEXTFILE rewrites the
  //       header lines of the updated keys.
  // Trailing colon on KEY_STRING is ignored.

  TABLE_HEADER_DICT_DEF *HEADER_DICT ;
  int  ITAB, i_dict, MEMC_VAL ;
  char KEY[100], *key_dict ;
  char fnam[100];
  char fnam0[] = "UPDATE_TABLEFILE_HEADER" ;
  concat_callfun_plus_fnam(callFun, fnam0, fnam);
  // --------- BEGIN -------- 

  if ( KEY_STRING == NULL || VAL_STRING == NULL ) { return; }

  snprintf(KEY, sizeof(KEY), "%s", KEY_STRING);
  if ( strlen(KEY) > 0 && KEY[strlen(KEY)-1] == ':' ) { KEY[strlen(KEY)-1] = 0; }

  ITAB        = get_ITABLE_SPARSE(IDTABLE, fnam, 1 );
  HEADER_DICT = &SNTABLE_CREATE_INFO.HEADER_DICT[ITAB];

  for(i_dict = 0; i_dict < HEADER_DICT->N_ITEM; i_dict++ ) {
    key_dict = HEADER_DICT->KEY_STRING[i_dict] ;
    int  len = strlen(key_dict);
    if ( len > 0 && key_dict[len-1] == ':' ) { len-- ; }   // ignore colon
    if ( (int)strlen(KEY) != len || strncmp(KEY,key_dict,len) != 0 ) { continue; }

    MEMC_VAL = (strlen(VAL_STRING) + 1 ) * sizeof(char);
    free(HEADER_DICT->VAL_STRING[i_dict]);
    HEADER_DICT->VAL_STRING[i_dict] = (char*) malloc(MEMC_VAL);
    sprintf(HEADER_DICT->VAL_STRING[i_dict], "%s", VAL_STRING);

    if ( HEADER_DICT->UPDATED[i_dict] == 0 ) { HEADER_DICT->N_UPDATED++ ; }
    HEADER_DICT->UPDATED[i_dict] = 1 ;

#ifdef USE_NPZ
    update_header_npz(IDTABLE);   // no-op unless this is an open NPZ table
#endif
    // TEXT: header rewritten by update_header_text() in CLOSE_TEXTFILE
    return ;
  }

  sprintf(MSGERR1, "Could not find header KEY='%s' to update", KEY);
  sprintf(MSGERR2, "for IDTABLE=%d (add it with APPEND_TABLEFILE_HEADER first)", IDTABLE);
  errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);

} // end UPDATE_TABLEFILE_HEADER

void update_tablefile_header__(int *IDTABLE, char *KEY_STRING, char *VAL_STRING, char *callFun) 
{ UPDATE_TABLEFILE_HEADER(*IDTABLE, KEY_STRING,VAL_STRING, callFun); }


void APPEND_READ_TABLECOMMENTS(void) {

} 

// =============================================================
void STORE_TABLEFILE_COMMENT(char *comment) {

  // Created Oct 23 2014
  // store global comment to write at top of table
  // (not part of table columns or rows)

  int N = NLINE_TABLECOMMENT ;
  sprintf(LINE_TABLECOMMENT[N], "%s", comment);
  NLINE_TABLECOMMENT++ ;

} // end of STORE_TABLEFILE_COMMENT

void store_tablefile_comment__(char *comment) 
{ STORE_TABLEFILE_COMMENT(comment); }

// =============================================================
void SNTABLE_CREATE(int IDTABLE, char *TBNAME, char *PGNAME, char *TEXT_FORMAT) {

  // Create/Initialize new table.
  // *IDTABLE and *TBNAME are integer and character udentifiers.
  // TEXT_FORMAT used only for TEXT: 'key', 'csv', 'col'
  //
  // Jun 10 2026: pass PGNAME = program name to write in table header for provenance

  int  ITAB = SNTABLE_CREATE_INFO.NTABLE;
  int  MEMC_TB = (strlen(TBNAME)+1)*sizeof(char) ;
  int  MEMC_PG = (strlen(PGNAME)+1)*sizeof(char) ;
    
  int  USE ; 
  int  LDMP = 0 ;
  char fnam[] = "SNTABLE_CREATE" ;

  // -------- BEGIN ----------

  if ( LDMP ) {
    printf(" xxx %s: IDTABLE=%d  TBNAME=%s  PGNAME=%s  TEXT_FMT=%s \n",
	   fnam, IDTABLE, TBNAME, PGNAME, TEXT_FORMAT); fflush(stdout);
  }

  if ( NOPEN_TABLEFILE == 0 ) {
    char comment[60];
    sprintf(comment, "Cannot init IDTABLE=%d(%s)", IDTABLE, TBNAME);
    TABLEFILE_notOpen_ABORT(fnam, comment );
  }

  SNTABLE_CREATE_INFO.NTABLE++ ;
  SNTABLE_CREATE_INFO.IDTABLE[ITAB] = IDTABLE;
  SNTABLE_CREATE_INFO.TBNAME[ITAB]  = (char*)malloc(MEMC_TB);
  SNTABLE_CREATE_INFO.PGNAME[ITAB]  = (char*)malloc(MEMC_PG);
  sprintf(SNTABLE_CREATE_INFO.TBNAME[ITAB],"%s", TBNAME);
  sprintf(SNTABLE_CREATE_INFO.PGNAME[ITAB],"%s", PGNAME);

  // set default header elements to be stored at top of file
  bool WRITE_HEADER = true;
  if ( strstr(PGNAME,"combine") != NULL  ) { WRITE_HEADER = false; } // avoid combine_fitres
  if ( WRITE_HEADER ) {
    APPEND_TABLEFILE_HEADER(IDTABLE, "SNANA_VERSION", SNANA_VERSION, fnam); 
    APPEND_TABLEFILE_HEADER(IDTABLE, "PROGRAM_NAME",  PGNAME, fnam); 
    APPEND_TABLEFILE_HEADER(IDTABLE, "TABLE_NAME",    TBNAME, fnam); 
  }

  NVAR_ADDCOL_TOT = 0; // Mar 28 2016

#ifdef USE_ROOT
  USE = USE_TABLEFILE[OPENFLAG_NEW][IFILETYPE_ROOT] ; 
  if ( USE ) { SNTABLE_CREATE_ROOT(IDTABLE,TBNAME);  }
#endif


#ifdef USE_TEXT
  USE = USE_TABLEFILE[OPENFLAG_NEW][IFILETYPE_TEXT] ;
  if ( USE ) { SNTABLE_CREATE_TEXT(IDTABLE, TBNAME, PGNAME, TEXT_FORMAT);  } 
#endif

#ifdef USE_NPZ
  USE = USE_TABLEFILE[OPENFLAG_NEW][IFILETYPE_NPZ] ;
  if ( USE ) { SNTABLE_CREATE_NPZ(IDTABLE, TBNAME, PGNAME); }
#endif
 

  fflush(stdout);
  return;

} // end of SNTABLE_CREATE

void sntable_create__(int *ID, char *TBNAME, char *PGNAME, char *TEXT_FORMAT) {
  SNTABLE_CREATE(*ID, TBNAME, PGNAME, TEXT_FORMAT)  ;
}

// ======================================
void sntable_create_npz_only__(int *ID, char *TBNAME, char *PGNAME) {

  // Created Dec 2026
  // Create table for NPZ output only (ROOT and TEXT are temporarily disabled),
  // so that an empty [PREFIX].[TBNAME].NPZ file is written at the end of a job
  // that read no events. Analog of SNTABLE_CREATE_TEXT_EMPTY in snana.F90.
  // Does nothing if table is already registered.

  int  IDTABLE = *ID;
  int  save_root, save_text ;
  char fnam[] = "sntable_create_npz_empty" ;
  char TEXT_FORMAT[] = "key" ;

  if ( get_ITABLE_SPARSE(IDTABLE, fnam, 0) >= 0 ) { return; }

  save_root = USE_TABLEFILE[OPENFLAG_NEW][IFILETYPE_ROOT] ;
  save_text = USE_TABLEFILE[OPENFLAG_NEW][IFILETYPE_TEXT] ;
  USE_TABLEFILE[OPENFLAG_NEW][IFILETYPE_ROOT] = 0 ;
  USE_TABLEFILE[OPENFLAG_NEW][IFILETYPE_TEXT] = 0 ;

  SNTABLE_CREATE(IDTABLE, TBNAME, PGNAME, TEXT_FORMAT);

  USE_TABLEFILE[OPENFLAG_NEW][IFILETYPE_ROOT] = save_root ;
  USE_TABLEFILE[OPENFLAG_NEW][IFILETYPE_TEXT] = save_text ;
  return;
}


// ======================================
void SNTABLE_FILL(int IDTABLE ) {

  // Called for each even after all of the pointers are filled
  // with their values, this function fills the table with one 
  // more row.

  int USE ;
  char fnam[] = "SNTABLE_FILL" ;  (void)fnam;
  // -------- BEGIN ----------
       
#ifdef USE_ROOT
  USE = USE_TABLEFILE[OPENFLAG_NEW][IFILETYPE_ROOT] ; 
  if ( USE ) { SNTABLE_FILL_ROOT(IDTABLE); }
#endif


#ifdef USE_TEXT
  USE = USE_TABLEFILE[OPENFLAG_NEW][IFILETYPE_TEXT] ; 
  if ( USE ) { SNTABLE_FILL_TEXT(IDTABLE); }
#endif

#ifdef USE_NPZ
  USE = USE_TABLEFILE[OPENFLAG_NEW][IFILETYPE_NPZ] ; 
  if ( USE ) { SNTABLE_FILL_NPZ(IDTABLE); }
#endif


  return;

} // end of SNTABLE_FILL

void sntable_fill__(int *ID) {  SNTABLE_FILL(*ID);  }


// ======================================================
void SNTABLE_ADDCOL(int IDTABLE, char *BLOCK, void* PTRVAR, 
		    char *VARLIST, int USE4TEXT ) {

  // define new column(s) in table.
  // Inputs:
  // - IDTABLE :  integer specifier previously passed to SNTABLE_CREATE
  // - BLOCK   :  OBSOLETE name of variable block (used for hbook, but not root)
  // - PTRVAR  :  pointer to variable that will be filled each event
  // - VARLIST :  comma-separated or space-separated list of variables 
  //              with cast;
  //              e.g.,  'RA:D, DEC:D',   'ITYPE:I',  'FLUX:F'
  //              Note that 'RA:D', and 'RA' are both double
  //              For list, must all have same cast.
  //
  // - USE4TEXT : logical flag for TEXT format since TEXT table keeps
  //              a subset. Ignored for ROOT and HBOOK.
  //
  //  To load a vector as a column element (e.g., fit resids per epoch),
  //  First call this function with
  //       VARLIST = 'NFIT[$maxsize]:I'
  //  and then with
  //       VARLIST = 'EPOCH_VAR1(NFIT):F'
  //       VARLIST = 'EPOCH_VAR2(NFIT):D'
  //       VARLIST = 'EPOCH_VAR1(NFIT):I'
  // etc ...
  // Note that $maxsize is an actual number giving the max size
  // of the vector. However, 'NFIT' is a string giving the name
  // of the array-size for each SN.

  int USE, LDMP=0 ;
  SNTABLE_ADDCOL_VARDEF ADDCOL_VARDEF ;  
  char fnam[] = "SNTABLE_ADDCOL" ;
  // ---------------- BEGIN --------------
  
  parse_ADDCOL_VARLIST(VARLIST, &ADDCOL_VARDEF); // return ADDCOL_VARDEF

  if ( LDMP ) { printf(" xxx %s: VARLIST = '%s' \n", fnam, VARLIST);  fflush(stdout);  }

  //Mar 28 2016: add protection against too many variables
  NVAR_ADDCOL_TOT += ADDCOL_VARDEF.NVAR;
  if ( NVAR_ADDCOL_TOT >= MXVAR_TABLE ) {
    // print_preAbort_banner(fnam);
    sprintf(MSGERR1,"NVAR_ADDCOL_TOT=%d exceeds MXVAR_TABLE=%d",
	    NVAR_ADDCOL_TOT, MXVAR_TABLE );
    sprintf(MSGERR2,"IDTABLE=%d", IDTABLE);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);     
  }


#ifdef USE_ROOT
  USE = USE_TABLEFILE[OPENFLAG_NEW][IFILETYPE_ROOT] ; 
  if ( USE ) 
    { SNTABLE_ADDCOL_ROOT(IDTABLE, PTRVAR, &ADDCOL_VARDEF); }
#endif


#ifdef USE_TEXT
  USE = USE_TABLEFILE[OPENFLAG_NEW][IFILETYPE_TEXT] ; 
  if ( USE && USE4TEXT ) 
    { SNTABLE_ADDCOL_TEXT(IDTABLE, PTRVAR, &ADDCOL_VARDEF); }
#endif


#ifdef USE_NPZ
  USE = USE_TABLEFILE[OPENFLAG_NEW][IFILETYPE_NPZ] ; 
  if ( USE && USE4TEXT ) 
    { SNTABLE_ADDCOL_NPZ(IDTABLE, PTRVAR, &ADDCOL_VARDEF); }

#endif


  return;
} // end of SNTABLE_ADDCOL


// Dec 2022:
// These cast-specific STABLE_ADDCOL_[cast] function below are tehcnically
// not necessary, but they avoid fortran compilation warnings with gcc v10.

void SNTABLE_ADDCOL_int(int IDTABLE, char *BLOCK, int *I_PTRVAR, 
			char *VARLIST, int USE4TEXT ) 
{ SNTABLE_ADDCOL(IDTABLE, BLOCK, I_PTRVAR, VARLIST, USE4TEXT ); }

void SNTABLE_ADDCOL_flt(int IDTABLE, char *BLOCK, float *F_PTRVAR, 
			char *VARLIST, int USE4TEXT ) 
{ SNTABLE_ADDCOL(IDTABLE, BLOCK, F_PTRVAR, VARLIST, USE4TEXT ); }

void SNTABLE_ADDCOL_dbl(int IDTABLE, char *BLOCK, double *D_PTRVAR, 
			char *VARLIST, int USE4TEXT ) 
{ SNTABLE_ADDCOL(IDTABLE, BLOCK, D_PTRVAR, VARLIST, USE4TEXT ); }

void SNTABLE_ADDCOL_str(int IDTABLE, char *BLOCK, char *S_PTRVAR, 
			char *VARLIST, int USE4TEXT ) 
{ SNTABLE_ADDCOL(IDTABLE, BLOCK, S_PTRVAR, VARLIST, USE4TEXT ); }

// - - - 
void sntable_addcol__(int *ID, char *BLOCK, void* PTRVAR, 
		      char *VARLIST, int *USE4TEXT) {
  SNTABLE_ADDCOL(*ID, BLOCK, PTRVAR, VARLIST, *USE4TEXT );
}
void sntable_addcol_int__(int *ID, char *BLOCK, int *I_PTRVAR, 
			  char *VARLIST, int *USE4TEXT) {
  SNTABLE_ADDCOL_int(*ID, BLOCK, I_PTRVAR, VARLIST, *USE4TEXT );
}
void sntable_addcol_flt__(int *ID, char *BLOCK, float *F_PTRVAR, 
		      char *VARLIST, int *USE4TEXT) {
  SNTABLE_ADDCOL(*ID, BLOCK, F_PTRVAR, VARLIST, *USE4TEXT );
}
void sntable_addcol_dbl__(int *ID, char *BLOCK, double *D_PTRVAR, 
			  char *VARLIST, int *USE4TEXT) { 
  SNTABLE_ADDCOL(*ID, BLOCK, D_PTRVAR, VARLIST, *USE4TEXT ); 
} 
void sntable_addcol_str__(int *ID, char *BLOCK, char *S_PTRVAR, 
		      char *VARLIST, int *USE4TEXT) {
  SNTABLE_ADDCOL(*ID, BLOCK, S_PTRVAR, VARLIST, *USE4TEXT );
}

// =====================================
void parse_ADDCOL_VARLIST(char *VARLIST,
			  SNTABLE_ADDCOL_VARDEF *ADDCOL_VARDEF) {

  // Created May 2014
  // parse input VARLIST and fill output struct  *ADDCOL_VARDEF.
  // Each  VARLIST element is separated by a blank space or comma.
  //
  // Allow variable declarations in *VARLIST
  //
  // *  RA          -> implicit double
  // *  RA:D        -> declared double
  // *  FLUX:F      -> declared float
  // *  ITYPE:I     -> declared int
  // *  FIELD:C*20  -> 20 char 
  // *  NFIT[600]   -> vector array size, max size = 600
  // *  FLUX(NFIT)  -> vector of size NFIT
  //
  // and lists such as
  // *  'RA:D,DEC:D'
  // *  'SNRMAX1:F SNRMAX2:F SNRMAX3:F'
  //

  int NVAR, ICAST, ICAST_FIRST, VECFLAG, ISIZE, LDMP ;
  char local_VARLIST[MXCHAR_VARLIST];
  char *ptrtok, tmpVarName_withCast[80], tmpVarName[80] ;

  char fnam[] = "parse_ADDCOL_VARLIST" ;

  // ------------ BEGIN -------------

  LDMP = 0 ; // ( strlen(VARLIST) > 100) ;

  // store original [unparsed] VARLiST
  sprintf(ADDCOL_VARDEF->VARLIST_ORIG,"%s", VARLIST);


  NVAR = ICAST_FIRST = 0;
  sprintf(local_VARLIST,"%s", VARLIST);
  ptrtok = strtok(local_VARLIST,", "); // split string

  if ( LDMP ) {
    printf(" xxx ---------------------- \n" ) ;
    printf(" xxx VARLIST = '%s' \n", VARLIST);
    fflush(stdout);
  }

  while ( ptrtok != NULL ) {

    sprintf(tmpVarName_withCast, "%s", ptrtok );

    parse_TABLEVAR(tmpVarName_withCast,   // input
		   tmpVarName, &ICAST, &VECFLAG, &ISIZE); // returned

    if ( NVAR == 0 ) { ICAST_FIRST = ICAST ; }

    if ( ICAST != ICAST_FIRST ) {
      print_preAbort_banner(fnam);
      printf(" Invalid VARLIST = '%s' (ICAST_FIRST=%d  ICAST=%d) \n", 
	     VARLIST, ICAST_FIRST, ICAST );

      sprintf(MSGERR1,"Cannot change CAST in VARLIST.");
      sprintf(MSGERR2,"Invalid VARLIST printed above.");
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);         
    }

    if( NVAR < MXVAR_ADDCOL ) {
      // load global struct to be used by any SNTABLE implemenation
      sprintf(ADDCOL_VARDEF->VARNAME[NVAR],"%s", tmpVarName);
      sprintf(ADDCOL_VARDEF->CCAST[NVAR],  "%c", CCAST_TABLEVAR[ICAST] );
      ADDCOL_VARDEF->ICAST[NVAR] = ICAST ;
      ADDCOL_VARDEF->ISIZE[NVAR] = ISIZE ;
      ADDCOL_VARDEF->VECTOR_FLAG[NVAR] = VECFLAG ;
    }

    if ( LDMP ) {
      printf(" xxx VARNAME[%d]='%s'  ICAST=%d  ISIZE=%d  VECFLAG=%d\n",
	     NVAR, tmpVarName, ICAST, ISIZE, VECFLAG);
      fflush(stdout);
    }

    NVAR++ ;

    if ( NVAR > MXVAR_ADDCOL ) {
      sprintf(MSGERR1,"NVAR  exceeds bound of MXVAR_ADDCOL=%d for",
	      MXVAR_ADDCOL);
      sprintf(MSGERR2,"VARLIST = %s", VARLIST);
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);   
    }

    ptrtok = strtok(NULL,", " );
  } // end while


  ADDCOL_VARDEF->NVAR = NVAR ;
  
  if ( NVAR <=0 ) {
    print_preAbort_banner(fnam);
    printf("  Last valid VARLIST = \n\t '%s' \n", ADDCOL_VARLIST_LAST);
    printf("  VARLIST(orig) = \n\t '%s' \n", ADDCOL_VARDEF->VARLIST_ORIG);
    sprintf(MSGERR1, "NVAR=0 for VARLIST(orig); see above. ");
    sprintf(MSGERR2, "See last valid VARLIST above");
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2); 
  }

  sprintf(ADDCOL_VARLIST_LAST,"%s", VARLIST); // for abort message only

  return;

} // end of parse_ADDCOL_VARLIST

// ===============================
void parse_TABLEVAR(char *varName_with_cast, char *varName, 
		    int *ICAST, int *VECFLAG, int *ISIZE) {

  // Created Apr 24 2014 by R.Kessler
  //
  // Parse string containing single var-name plus cast, 
  // and possible vector-information. Can use for writing or reading.
  //
  // Input : *varName_with_cast
  // Ouptut:
  //    *varName = variable name without cast or [] or ().
  //    *ICAST   = integer cast
  //    *VECFLAG = 0=scalar, 1=vec size, 2=vector
  //    *ISIZE   = char size (for char) or  vector length
  //
  //
  // Input *varName_with_cast can have optional casting suffix
  //  ':F', '/F', ':I', '/I', etc ...
  // If there is no suffix-cast, assume double precision.
  //  
  // Return function value ICAST and function argument
  // *varName with cast-suffix removed.
  //
  // Examples:
  //  *varName_with_cast = 'REDSHIFT' 
  //    -> varName = 'REDSHIFT'  and ICAST = ICAST_D
  //
  //  *varName_with_cast = 'REDSHIFT:F' 
  //    -> varName = 'REDSHIFT'  and ICAST = ICAST_F
  //
  //  *varName_with_cast = 'REDSHIFT:R'   [fortran real]
  //    -> varName = 'REDSHIFT'  and ICAST = ICAST_F
  //
  //  *varName_with_cast = 'ITYPE:/I' 
  //    -> varName = 'ITYPE'  and ICAST = ICAST_I
  //
  //  *varName_with_cast = 'ITYPE:/S' 
  //    -> varName = 'ITYPE'  and ICAST = ICAST_S
  //
  // May 7 2014:  for fortran specifier, allow
  //     ':R' and '/R' -> float
  //     ':8' --> double
  // 
  // Jan 8 2017: if char cast has no *20, then set isize=MXCHAR_CCID
  //             to avoid parsing bug.
  //
  // Jun 07 2019: add S for short int
  //

  int  icast, icast_tmp, vecFlag, isize ;
  int  i, ncp, ibr0, ibr1 ;
  char varName2[60], c1[2], cBRACKET[20] ;
  char fnam[] = "parse_TABLEVAR" ;  (void)fnam;

  // --------------- BEGIN ------------------

  varName[0] = 0 ;
  varName2[0] = 0 ;

  icast = vecFlag = isize = 0 ; // init outputs

  // in case of options, get varname2 = VARNAME without :
  ncp = strlen(varName_with_cast)  ;
  int ENDVAR = 0 ;
  ibr0 = ibr1 = 9999 ;  cBRACKET[0] = 0 ;

  for(i=0; i < ncp; i++ ) { 
    sprintf(c1, "%c", varName_with_cast[i] );
    if ( *c1 == ':' ) { ENDVAR = 1; }
    if ( *c1 == '/' ) { ENDVAR = 1; } // added Jun 9 2013 (bug-fix)
    if ( *c1 == '[' ) { ENDVAR = 1; ibr0  = i; }
    if ( *c1 == ']' ) { ENDVAR = 1; ibr1  = i; }

    // construct varName2 = name without cast or vector info
    if ( ENDVAR == 0 ) { strcat(varName2,c1); }

    // construct string-contents of []; should be integer array size
    if ( i > ibr0 && i < ibr1 )  { strcat(cBRACKET,c1); }

  } // end of i loop

  // check for /F or :F  or /I or :I  at end of string.

  if ( strstr(varName_with_cast,"/F") != NULL ) 
    { icast = ICAST_F ;  }
  else if ( strstr(varName_with_cast,":F") != NULL ) 
    { icast = ICAST_F ;  }

  else if ( strstr(varName_with_cast,"/R") != NULL ) 
    { icast = ICAST_F ;  }
  else if ( strstr(varName_with_cast,":R") != NULL ) 
    { icast = ICAST_F ;  }

  else if ( strstr(varName_with_cast,"/I") != NULL ) 
    { icast = ICAST_I ;  }
  else if ( strstr(varName_with_cast,":I") != NULL ) 
    { icast = ICAST_I ;  }

  else if ( strstr(varName_with_cast,":S") != NULL ) // short int
    { icast = ICAST_S ;  }

  else if ( strstr(varName_with_cast,"/L") != NULL ) 
    { icast = ICAST_L ; }
  else if ( strstr(varName_with_cast,":L") != NULL ) 
    { icast = ICAST_L ; }

  else if ( strstr(varName_with_cast,"/D") != NULL ) 
    { icast = ICAST_D ;  }
  else if ( strstr(varName_with_cast,":D") != NULL ) 
    { icast = ICAST_D ;  }

  else if ( strstr(varName_with_cast,"/8") != NULL ) 
    { icast = ICAST_D ;  }
  else if ( strstr(varName_with_cast,":8") != NULL ) 
    { icast = ICAST_D ;  }

  else if ( strstr(varName_with_cast,"/C") != NULL ) 
    { icast = ICAST_C ; }
  else if ( strstr(varName_with_cast,":C") != NULL ) 
    { icast = ICAST_C ; }


  if ( icast == ICAST_C ) {
    // get size of char array from :C*20 -> isize=20
    int lenvar = strlen(varName2);
    if ( lenvar+3 < ncp ) 
      { sscanf( &varName_with_cast[lenvar+3], "%d", &isize ); }
    else
      { isize = MXCHAR_CCID ; } 
      
  }

  // check for vector options :
  // [] --> this variable is an array size, return isize = inside []
  // () --> this variable is a vector ; set vecFlag and return it with ().
  if ( ibr0 < 9999 ) {
    vecFlag = 1 ;  
    icast   = ICAST_I ; // vector size must be integer
    sscanf(cBRACKET,"%d", &isize);
  }

  if ( strstr(varName_with_cast,"(") != NULL )  
    { vecFlag = 2; }
  
  // July 2017: if icast<0, check for char castings
  if ( icast <= 0 ) {
    icast_tmp = ICAST_for_textVar(varName_with_cast) ;
    // printf(" xxx icast_tmp=%d for '%s' \n", icast_tmp, varName_with_cast);
    if ( icast_tmp == ICAST_C ) { icast = ICAST_C; }
  }

  // ------------
  if ( icast > 0 ) 
    { sprintf(varName, "%s", varName2); }
  else { 
    // default is double
    sprintf(varName, "%s", varName_with_cast) ; 
    icast = ICAST_D ;  
  } 


  // load output args
  *ICAST   = icast ;
  *VECFLAG = vecFlag ;
  *ISIZE   = isize ;

  return ;

} // end of parse_TABLEVAR


// ==========================================
int SNTABLE_READPREP(int IFILETYPE, char *TABLENAME) {

  // Created Oct 14 2014
  // read list of variables and fill struct READTABLE_POINTERS
  // with NVARTOT and VARLIST array.
  // Functions returns number of variables in table.
  //
  // Inputs:
  //   IFILETYPE  : specifiies root, text ...
  //   TABLENAME  : name of table to read
  //

  int  NVAR, ISOPEN_DEJA, ivar ;
  char msg[180], TBNAME_LOCAL[40] ;
  char fnam[] = "SNTABLE_READPREP" ;
  // --------------- BEGIN --------------

  sprintf(msg,"read VARLIST from table = %s", TABLENAME);
  TABLEFILE_INIT_VERIFY(fnam, msg) ;

  // init pointers
  READTABLE_POINTERS.NVAR_TOT  = 0 ;
  READTABLE_POINTERS.NVAR_READ = 0 ;
  READTABLE_POINTERS.IFILETYPE = IFILETYPE_NULL ;
  READTABLE_POINTERS.NROW      = 0 ;
  READTABLE_POINTERS.FP_DUMP   = NULL ;
  for(ivar=0; ivar < MXVAR_TABLE; ivar++ ) {
    READTABLE_POINTERS.NPTR[ivar] = 0 ;
    sprintf(READTABLE_POINTERS.VARNAME[ivar], "unknown");
    READTABLE_POINTERS.ICAST_READ[ivar]     = -9 ;
    READTABLE_POINTERS.ICAST_STORE[ivar]    = -9 ;
    READTABLE_POINTERS.PTRINDEX[ivar]       = -9 ;
  }

  sprintf(TBNAME_LOCAL, "%s", TABLENAME);

  NVAR         = -9;

  ISOPEN_DEJA = USE_TABLEFILE[OPENFLAG_READ][IFILETYPE] ;
  if ( ISOPEN_DEJA == 0 ) {
    sprintf(MSGERR1,"Cannot read VARLIST from table=%s", TABLENAME);
    sprintf(MSGERR2,"because %s file is not open.",
	    STRING_TABLEFILE_TYPE[IFILETYPE] );
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2); 
  }


#ifdef USE_ROOT
  if ( IFILETYPE == IFILETYPE_ROOT ) {
    NVAR = SNTABLE_READPREP_ROOT(TABLENAME); 
  }
#endif

#ifdef USE_TEXT
  if ( IFILETYPE == IFILETYPE_TEXT ) {
    NVAR = SNTABLE_READPREP_TEXT(); 
  }
#endif

#ifdef USE_NPZ
  if ( IFILETYPE == IFILETYPE_NPZ ) {
    NVAR = SNTABLE_READPREP_NPZ();   // Nov 2026
  }
#endif

  // store file type and name of table
  READTABLE_POINTERS.NVAR_TOT  = NVAR ;
  READTABLE_POINTERS.IFILETYPE = IFILETYPE ;
  sprintf(READTABLE_POINTERS.TABLENAME, "%s", TBNAME_LOCAL );

  // ---------------------------------------------  
  printf("   Read %d table varNames from %s table=%s \n",
	 NVAR, STRING_TABLEFILE_TYPE[IFILETYPE], TABLENAME );
  fflush(stdout);
  // -----------------

  if ( NVAR <= 0 ) {
    sprintf(MSGERR1,"NVAR=%d for IFILETYPE=%d ??? ", NVAR, IFILETYPE);
    sprintf(MSGERR2,"Table = %s ", TBNAME_LOCAL );
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2); 
  }

  return(NVAR);

} // end of SNTABLE_READPREP



// ========================================================
int SNTABLE_READPREP_VARDEF(char *VARLIST, void *ptr, 
			    int mxlen, int optMask) {

  // Oct 2014
  // Define and store pointer to read entire table column.
  // Check each element of *VARLIST to allow for ambiguous names;
  // e.g., VARLIST = 'z Z zcmb'.
  // If multiple names are given, select first one on the list.
  //
  // This function is just a shell to examine VARLIST, find the
  // defined VARNAME, and call sntable_readprep_vardef1() with the 
  // single valid variable name.
  //
  //
  // Inputs:
  //   - ptr : pointer to store
  //   - mxlen = max length of input ptr
  //   - optMask:
  //       bit0 (+=1) -> print for each var
  //       bit1 (+=2) -> abort on missing var
  //       bit2 (+=4) -> print warning on missing var
  //
  // Function returns absolute IVAR index.
  //
  // Feb 6 2023 RK - for multuple VARLIST names, select 1st on list 
  //                 instead of last.
  //
  int  istat, ISTAT,  NVAR_TOT, NVAR_FOUND;
  int  FLAG_VBOSE, FLAG_ABORT, FLAG_WARN ;
  char VARLIST_LOCAL[MXCHAR_VARLIST], VARLIST_FOUND[MXCHAR_VARLIST];
  char VARNAME_withCast[MXCHAR_VARNAME]; 
  char VARNAME_noCast[MXCHAR_VARNAME]; 
  char *ptrtok ;
  char fnam[] = "SNTABLE_READPREP_VARDEF" ;

  // ---------------- BEGIN -------------------

  NVAR_TOT = NVAR_FOUND = 0 ;
  ISTAT = -9 ;

  sprintf(VARLIST_LOCAL, "%s", VARLIST);
  VARLIST_FOUND[0] = 0 ;

  FLAG_VBOSE = (optMask & 1); // flag to print comment for each variable
  FLAG_ABORT = (optMask & 2); // flag to abort on missing variable
  FLAG_WARN  = (optMask & 4); // flag to print warning on missing variable  

  ptrtok = strtok(VARLIST_LOCAL," ");
  while ( ptrtok != NULL ) {
    sprintf(VARNAME_withCast,"%s", ptrtok);
    istat = sntable_readprep_vardef1(VARNAME_withCast, ptr, mxlen, FLAG_VBOSE,
				     VARNAME_noCast );

    NVAR_TOT++ ;
    if ( istat >= 0 ) { 
      ISTAT = istat ;  
      strcat(VARLIST_FOUND," ") ;
      strcat(VARLIST_FOUND,VARNAME_withCast);
      NVAR_FOUND++ ; 
      break; // Feb 2023
    }
    
    ptrtok = strtok(NULL," " );
  }

  // error checking.

  // check flag to abort on missing variable
  if ( FLAG_ABORT && NVAR_FOUND == 0 ) {
    sprintf(MSGERR1,"Could not find variable among VARLIST='%s'",
	    VARLIST);
    sprintf(MSGERR2,"Check variables in table = %s",
	    READTABLE_POINTERS.TABLENAME );
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2 );
  }

  if ( FLAG_WARN && NVAR_FOUND == 0 ) {
    printf(" %s WARNING: variable %s not found\n", fnam, VARLIST);
    fflush(stdout);      
  }
  
  return ISTAT ;

} // end of SNTABLE_READPREP_VARDEF

// ===========================================================
int sntable_readprep_vardef1(char *varName_withCast, void *ptr, 
			     int mxlen, int vboseflag, 
			     char *varName_noCast) {

  // Oct 2014
  // do the dirty work described in SNTABLE_READPREP_VARDEF.
  // Find place of *varname and store *ptr for reading
  // Returns index of *varname if *varname exists;
  // returns -1 otherwise. 
  //
  // Inputs:
  //  varName_withCast : name of variable including cast: e.g. z:D
  //  ptr              : pointer to array to fill
  //  mxlen            : max len of ptr array to protect during read;
  //                     mxlen=0 --> do NOT store ptr (for text dump)
  //  vboseflag        : bit0-> print info to stdout if non-zero
  //                     bit1-> abort on missing variable
  // 
  // Output:
  //   varName_noCast 
  //
  // Default cast is double. Options are
  //   [VARNAME]/D or [VARNAME]:D  -> double
  //   [VARNAME]/F or [VARNAME]:F  -> float
  //   [VARNAME]/I or [VARNAME]:I  -> int
  //   [VARNAME]/C or [VARNAME]:C  -> char
  //
  // Sep 12 2016: allow up to 2 pointers for each column.

  int ivar, i, NVAR_TOT, NVAR_READ, VECFLAG, ISIZE, NPTR, MATCH, LEN ;
  int ICAST_STORE ;
  char varName[MXCHAR_VARNAME*2], *varTmp ;
  char fnam[] = "sntable_readprep_vardef1" ;

  // ---------------- BEGIN ---------------

  NVAR_TOT  = READTABLE_POINTERS.NVAR_TOT ;
  NVAR_READ = READTABLE_POINTERS.NVAR_READ ;

  // xxx  printf("\t xxx %s: varName_withCast = '%s' \n", fnam, varName_withCast);

  if ( NVAR_TOT <= 0 ) {
    sprintf(MSGERR1,"Cannot find ' %s' because NVAR_TOT=%d",
	    varName_withCast, NVAR_TOT );
    MSGERR2[0] = 0 ;
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2 );
  }

  // parse to get ICAST and 'varName' without cast-suffix.
  // Ignore VECFLAG and ISIZE args.
  // Note that ICAST is the cast of the array to be filled
  // on read-back, and it is NOT the cast of the stored column data.

  parse_TABLEVAR(varName_withCast,                    // (I)
		 varName,  &ICAST_STORE, &VECFLAG, &ISIZE);  // (O)

  LEN = strlen(varName);
  if ( LEN > MXCHAR_VARNAME ) {
    print_preAbort_banner(fnam);
    printf("\t varName = '%s' \n", varName);
    sprintf(MSGERR1,"len(varName) = %d exceeds bound of MXCHAR_VARNAME=%d .",
	    LEN, MXCHAR_VARNAME);
    sprintf(MSGERR2,"Try shorter name.");
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  sprintf(varName_noCast, "%s", varName); // load output arg.

  // store max length of array to make check when reading later.
  READTABLE_POINTERS.MXLEN = mxlen ;


  // abort if this varname has already been stored by user
  // more than once

  for ( i=0; i < NVAR_READ; i++ ) {
    ivar = READTABLE_POINTERS.PTRINDEX[i] ;

    varTmp = READTABLE_POINTERS.VARNAME[ivar] ;
    NPTR   = READTABLE_POINTERS.NPTR[ivar];
    MATCH  = ( strcmp(varName,varTmp) == 0 );

    if ( MATCH && NPTR > 1 && ivar > 0 ) {
      sprintf(MSGERR1, "'%s' already stored (ivar=%d).", 
	      varName, ivar);
      sprintf(MSGERR2, "Cannot store the same variable %d times", 
	      NPTR+1);
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
    }
  }

  ivar = -777 ;

  // search VARNAMES list
  for ( ivar=0; ivar < NVAR_TOT; ivar++ ) {

    if ( strcmp(varName,READTABLE_POINTERS.VARNAME[ivar]) != 0 ) 
      { continue ; }
    
    i = READTABLE_POINTERS.NVAR_READ ;
    READTABLE_POINTERS.PTRINDEX[i] = ivar ;
    READTABLE_POINTERS.NVAR_READ++ ;    
    READTABLE_POINTERS.ICAST_STORE[ivar]  = ICAST_STORE;
    READTABLE_POINTERS.NPTR[ivar]++ ;  // Sep 2016 
    NPTR = READTABLE_POINTERS.NPTR[ivar] ;

    if ( mxlen == 0 ) { goto  PTRSTORE_DONE ; }

    if ( ICAST_STORE == ICAST_D ) 
      { READTABLE_POINTERS.PTRVAL_D[NPTR-1][ivar] = (double*)ptr ; } 

    else if ( ICAST_STORE == ICAST_F )
      { READTABLE_POINTERS.PTRVAL_F[NPTR-1][ivar] = (float*)ptr ; }  

    else if ( ICAST_STORE == ICAST_I ) 
      { READTABLE_POINTERS.PTRVAL_I[NPTR-1][ivar] = (int*)ptr ; }

    else if ( ICAST_STORE == ICAST_S ) // short int 
      { READTABLE_POINTERS.PTRVAL_S[NPTR-1][ivar] = (short int*)ptr ; }

    else if ( ICAST_STORE == ICAST_L ) 
      { READTABLE_POINTERS.PTRVAL_L[NPTR-1][ivar] = (long long int*)ptr ; }

    else if ( ICAST_STORE == ICAST_C ) 
      { READTABLE_POINTERS.PTRVAL_C[NPTR-1][ivar] = (char**)ptr ; }

    else {
      sprintf(MSGERR1,"Unknown ICAST = %d", ICAST_STORE );
      sprintf(MSGERR2,"See ICAST_[D,F,I] parameters in sntools_table.h");
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2 );
    }
    
  PTRSTORE_DONE:
    if ( (vboseflag & 1) > 0  ) {
      //      sprintf(ctmp,"");
      //      if ( NPTR > -1 ) { sprintf(ctmp, " <== fill %d arrays", NPTR); }
      printf("\t Prepare read-variable '%s' (ivar=%d, CAST=%c) \n", 
	     varName, ivar, CCAST_TABLEVAR[ICAST_STORE]  );
      fflush(stdout);
    }

    return ivar ;
      
  } // end of ivar


  if  ( (vboseflag & 2) > 0 ) {
    sprintf(MSGERR1,"Could not find required variable '%s' in table.", 
	    varName);
    sprintf(MSGERR2, "Check VARNAMES list (VBOSEFLAG=%d)", vboseflag );
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
    return (-1);
  }
  else 
    { return(-1) ; }


}  // end of  sntable_readprep_vardef1


// ===============================================================
void load_READTABLE_POINTER(int IROW, int IVAR, double DVAL, char *CVAL) {

  // Oct 26 2014
  // load user-defined array for
  // Inputs:
  //   IROW:  row or event number (starts at 0)
  //   IVAR:  sprase variable index
  //   DVAL:  value (double,float or int)
  //   CVAL:  char val (only if char)
  //

  char fnam[] = "load_READTABLE_POINTER" ;
  char *VARNAME ;
  int  IVAR_TOT, ICAST ;
  // ---------------- BEGIN ----------

  // translate sparse IVAR index into absolute index
  IVAR_TOT =  READTABLE_POINTERS.PTRINDEX[IVAR] ;
  ICAST    =  READTABLE_POINTERS.ICAST_STORE[IVAR_TOT] ;
  VARNAME  =  READTABLE_POINTERS.VARNAME[IVAR_TOT] ; // for err-msg only

  // avoid over-writing user-define array bound
  if ( IROW >= READTABLE_POINTERS.MXLEN ) {
    sprintf(MSGERR1, "IROW=%d exceeds user-defined array bound for", IROW) ;
    sprintf(MSGERR2, "VARNAME='%s'  (IVAR_TOT=%d  ICAST=%d)",
	    VARNAME, IVAR_TOT, ICAST);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
    return ;
  }

  int nptr;
  for(nptr=0; nptr<READTABLE_POINTERS.NPTR[IVAR_TOT]; nptr++ ) {
    if ( ICAST == ICAST_D ) 
      { READTABLE_POINTERS.PTRVAL_D[nptr][IVAR_TOT][IROW] = (double)DVAL ; }

    else if ( ICAST == ICAST_L ) 
      { READTABLE_POINTERS.PTRVAL_L[nptr][IVAR_TOT][IROW] =
	  (long long int)DVAL;}
    
    else if ( ICAST == ICAST_F ) 
      { READTABLE_POINTERS.PTRVAL_F[nptr][IVAR_TOT][IROW] = (float)DVAL ; }
    
    else if ( ICAST == ICAST_I ) 
      { READTABLE_POINTERS.PTRVAL_I[nptr][IVAR_TOT][IROW] = (int)DVAL ; }

    else if ( ICAST == ICAST_S )  // short int
      { READTABLE_POINTERS.PTRVAL_S[nptr][IVAR_TOT][IROW] = (int)DVAL ; }
    
    else if ( ICAST == ICAST_C ) 
      { sprintf(READTABLE_POINTERS.PTRVAL_C[nptr][IVAR_TOT][IROW],"%s",CVAL);}
  }

} // end of load_READTABLE_POINTER


// ============================================
void load_DUMPLINE(int OPT, char *LINE, double DVAL) {

  // Oct 26 2014
  // update input *LINE with DVAL.
  // If DVAL is an int, write int format.
  // *LINE is intended for a dump to ascii file.
  // If OPT=1, DVAL is IFILTOBS and write char band before IFILTOBS

  // Mar 11 2019: use 'long long' instead of int.
  // Mar 04 2021: add OPT arg

  long long int LVAL = (long long int)DVAL;
  char STRVAL[40], BAND[2];
  int  IFILTOBS;
  // -------------- BEGIN ----------------
  if ( OPT == 1 ) {
    IFILTOBS = (int)DVAL ;
    sprintf(BAND,"%c", FILTERSTRING[IFILTOBS]);
    strcat(LINE," ");      strcat(LINE,BAND);
  }

  if ( (DVAL - (double)LVAL) == 0.0 ) 
    { sprintf(STRVAL," %lld", LVAL ); }
  else
    { sprintf(STRVAL," %.4f", DVAL ); }

  strcat(LINE,STRVAL);

  return ;

} // end of load_DUMPLINE

// ============================================
void load_DUMPLINE_STR(char *LINE, char *STRING) {
  strcat(LINE," "); strcat(LINE,STRING);
}

int get_ITABLE_SPARSE(int IDTABLE, char *FUNNAM, int OPT_ABORT ) {

  // Created Oct 2026
  // Generalize original ITABLE_TEXT to work for both TEXT and NPZ format.
  // Return sparse table index for IDTABLE
  // On error, print calling function FUNNAM.

  int  NTAB  = SNTABLE_CREATE_INFO.NTABLE;
  int *IDPTR = SNTABLE_CREATE_INFO.IDTABLE;
  int i, ITAB;
  char fnam[] = "get_ITABLE_SPARSE" ;

  // ---------- BEGIN -------------
  ITAB = -9 ;
  for(i=0; i < NTAB ; i++ ) {
    if ( IDTABLE == IDPTR[i] ) { ITAB = i ; }
  }

  if ( ITAB < 0 && OPT_ABORT > 0 ) {
    sprintf(MSGERR1, "%s could not find table with ", FUNNAM );
    sprintf(MSGERR2, "IDTABLE = %d", IDTABLE );
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  return ITAB ;

} // end of get_ITABLE_SPARSE

// ========================================
int  get_ICAST_READTBLE_POINTER(char *varName) {

  // Created Jan 2017
  // Return integet ICAST for input *varName
  // This ICAST is what is stored in the file,
  // not what is stored in memoery after readback.

  int ivar, ICAST ;
  char *tmpVar;
  // ----------- BEGIN ---------

  ICAST = -9 ;
  for( ivar=1; ivar <= READTABLE_POINTERS.NVAR_TOT; ivar++ ) {    
    tmpVar = READTABLE_POINTERS.VARNAME[ivar];  
    if ( strcmp(tmpVar,varName) == 0 ) 
      { ICAST = READTABLE_POINTERS.ICAST_READ[ivar];  }
  }

  return(ICAST);

} // end get_ICAST_READTBLE_POINTER

// ============================================
int SNTABLE_READ_EXEC(int OPTMASK) {

  // Oct 2014: 
  // execute table-read and fill arrays defined by
  // previous calls to SNTABLE_READPREP_VARDEF.
  // Function returns number of table rows read.
  //
  // input OPTMASK:
  //     +=1  -> read & store header values along with table
  //
  // Oct 30 2026: add OPTMASK arg

  int IFILETYPE = READTABLE_POINTERS.IFILETYPE ;
  int NROW ;
  char fnam[] = "SNTABLE_READ_EXEC" ;

  // --------------- BEGIN ---------------

  NROW = -777 ;

#ifdef USE_ROOT
  if ( IFILETYPE == IFILETYPE_ROOT ) {
    NROW = SNTABLE_READ_EXEC_ROOT();
  }
#endif

#ifdef USE_TEXT
  if ( IFILETYPE == IFILETYPE_TEXT ) {
    NROW = SNTABLE_READ_EXEC_TEXT(OPTMASK);
  }
#endif
  
#ifdef USE_NPZ
  if ( IFILETYPE == IFILETYPE_NPZ ) {
    NROW = SNTABLE_READ_EXEC_NPZ(OPTMASK);   // Nov 2026
  }

#endif

  // sanity check
  if ( NROW == -777 ) {
    sprintf(MSGERR1,"Unknown file type -> cannot exec table-read for");
    sprintf(MSGERR2,"table = '%s'", READTABLE_POINTERS.TABLENAME );
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);   
  }


  printf("\t ==> Finished reading %d of %d variables with %d entries\n",
         READTABLE_POINTERS.NVAR_READ, 
         READTABLE_POINTERS.NVAR_TOT,
	 NROW );
  fflush(stdout);

  READTABLE_POINTERS.NROW = NROW ; // store in global

  return NROW ;

} // end of  SNTABLE_READ_EXEC

// =====================================
void SNTABLE_LIST(char *FILENAME) {

  // list tables inside *FILENAME.

  char msg[] = "none." ;
  char fnam[] = "SNTABLE_LIST" ;
  int  FOUND_FILE = 0 ;

  TABLEFILE_INIT_VERIFY(fnam, msg) ;


#ifdef USE_ROOT
  if ( ISFILE_ROOT(FILENAME) )  { 
    SNTABLE_LIST_ROOT(FILENAME); 
    FOUND_FILE = 1; 
  }
#endif

  // if we get here, abort.
  if( FOUND_FILE==0 ) { TABLEFILE_noFile_ABORT(fnam,FILENAME); }
  
} // end of SNTABLE_LIST


// ===================================================
void TABLEFILE_noFile_ABORT(char *FUNNAME, char *FILENAME) {
  sprintf(MSGERR1,"Unable to determine file type for TABLEFILE=");
  sprintf(MSGERR2,"%s", FILENAME);
  errmsg(SEV_FATAL, 0, FUNNAME, MSGERR1, MSGERR2);   
}

// =========================================
void TABLEFILE_notOpen_ABORT(char *FUNNAME, char *comment) {

  // Sep 2014
  // abort because no table files are open.
  char fnam[] = "TABLEFILE_notOpen_ABORT" ;

  print_preAbort_banner(fnam);
  printf("\t Check &SNLCINP namelist variables \n");
  printf("\t HFILE_OUT, ROOTFILE_OUT, TEXTFILE_PREFIX \n" );

  sprintf(MSGERR1,"%s", comment);
  sprintf(MSGERR2,"because no table-files are open.");
  errmsg(SEV_FATAL, 0, FUNNAME, MSGERR1, MSGERR2);     
  
} // end of TABLEFILE_notOpen_ABORT

// =========================================
void TABLEFILE_notCompiled_ABORT(char*FILENAME, char*FORMAT, char *ENV) {

  // Apr 2015
  // Leave Abort message because *FORMAT is not compiled in code,
  // and therefore *FILENAME cannot be opened.
  // Also leave message that *ENV is required for *FORMAT 
  // to be compiled.

  char fnam[] = "TABLEFILE_notCompiled_ABORT" ;
  
  print_preAbort_banner(fnam);
  printf("   Cannot open %s out-file \n\t '%s' \n", 
	 FORMAT, FILENAME);
  printf("   because code is not compiled with %s.\n", 
	 FORMAT);
  printf("   To compile with %s, make sure ENV $%s is set.\n",
	 FORMAT, ENV);

  sprintf(MSGERR1,"Cannot open %s file above", FORMAT);
  sprintf(MSGERR2,"because code is compiled without %s", FORMAT);
  errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);

}  // end of TABLEFILE_notCompiled_ABORT

// ===================================================
void TABLEFILE_INIT_VERIFY(char *FUNNAME, char *MSG) {

  if ( CALLED_TABLEFILE_INIT != 740 ) {
    sprintf(MSGERR1,"Must call TABLEFILE_INIT ! ");
    sprintf(MSGERR2,"USER MSG: %s", MSG);
    errmsg(SEV_FATAL, 0, FUNNAME, MSGERR1, MSGERR2); 
  }
}

// ===========================================================
void SNTABLE_DUMP_VARNAMES(char *FILENAME, char *TABLENAME) {

  char fnam[] = "SNTABLE_DUMP_VARNAMES" ;
  char msg[80];
  int  FOUND_FILE = 0 ;

  // --------------- BEGIN --------------

  sprintf(msg,"Dump Table = '%s'", TABLENAME);
  TABLEFILE_INIT_VERIFY(fnam, msg) ;


#ifdef USE_ROOT
  if ( ISFILE_ROOT(FILENAME) )  { 
    SNTABLE_DUMP_VARNAMES_ROOT(FILENAME,TABLENAME); 
    FOUND_FILE = 1; 
  }
#endif


  if ( FOUND_FILE == 0 )  { TABLEFILE_noFile_ABORT(fnam,FILENAME); }

} // end of SNTABLE_DUMP_VARNAMES


// ============================================================
int SNTABLE_DUMP_VALUES(char *FILENAME, char *TABLENAME, 
			int NVAR, char **VARLIST, int IVAR_NPT, 
			FILE *FP_OUTFILE, 
			char *LINEKEY_DUMP, char *SEPKEY_DUMP ) {

  // create text/fitres file with list if variables
  // from input VARLIST. Function returns number of
  // rows dumped.
  // 
  // Inputs:
  //  FILENAME     name of table file to read (text or root)
  //  TABLENAME    name of table to read
  //  NVAR:        number of variables to read from table
  //  **VARLIST    list of variable names in table
  //  FP_OUTFILE   pointer to ascii file to write to
  //                 (note that file must be opened by calling function)
  //  LINEKEY_DUMP: key at start of each row.
  // 
  // Dec 8 2014: change VBOSE from 1 to 3 to that it aborts on missing var.
  //
  // Jul 22 2017: if LINEKEY == "IGNORE:" then write out char BAND
  // Oct 31 2019: give better error message if NPTFIT is missing.

  int  NREAD = 0 ;
  char msg[80] ;
  char fnam[] = "SNTABLE_DUMP_VALUES" ;

  // --------------- BEGIN -------------

  sprintf(msg,"Dump Table = '%s'", TABLENAME);
  TABLEFILE_INIT_VERIFY(fnam, msg) ;

  int ivar, ICAST,  NC=0, IFILETYPE, NVAR_TOT, MXLEN=0 ;
  int    VBOSE = 3 ; // 1-->print each var; 2--> abort in missing var
  double DDUMMY ;
  char   CDUMMY[80], *ptrVar, varName_NPT[20];
  char stringOpt[] = "read";

  
  IFILETYPE = TABLEFILE_OPEN(FILENAME, stringOpt, fnam); // open file to read
  (void)IFILETYPE;

  NVAR_TOT  = SNTABLE_READPREP(IFILETYPE,TABLENAME);
  (void)NVAR_TOT ;


  // Oct 2019: 
  //   Abort if OUTLIER flag is set but NPTFIT isn't defined in table.
  //   Code below aborts anyway if NPTFIT is missing, but generic
  //   'missing variable' error message is cryptic. Here the error 
  //   message explains what to do and how to set SNTABLE_LIST.
  
  if ( OUTLIER_INFO.USEFLAG ) {
    sprintf(varName_NPT, "%s", VARLIST[IVAR_NPT] ) ; // Nov 30 2020
    ivar = IVAR_READTABLE_POINTER(varName_NPT) ;
    if ( ivar < 0 ) {
      sprintf(MSGERR1,"Cannot extract obs/outiers "
	      "because %s is missing.", varName_NPT);
      sprintf(MSGERR2,"Try SNTABLE_LIST = 'FITRES+RESIDUALS' ");
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2); 
    }
  }


  // store each variable to read and dump
  for(ivar=0; ivar < NVAR; ivar++ ) {   
    ptrVar = VARLIST[ivar] ;

    ICAST = ICAST_for_textVar(ptrVar);
  
    if ( ICAST == ICAST_C ) {
      SNTABLE_READPREP_VARDEF(ptrVar, CDUMMY, MXLEN, VBOSE); 
      NC++ ;
    }    
    else {
      SNTABLE_READPREP_VARDEF(ptrVar, &DDUMMY, MXLEN, VBOSE); 
    }
  }


  // store misc info.
  READTABLE_POINTERS.FP_DUMP   = FP_OUTFILE ;
  sprintf(READTABLE_POINTERS.LINEKEY_DUMP,"%s", LINEKEY_DUMP);
  sprintf(READTABLE_POINTERS.SEPKEY_DUMP, "%s", SEPKEY_DUMP);


  // do the read & write
  NREAD = SNTABLE_READ_EXEC(0);

  // close file that was read.
  TABLEFILE_CLOSE(FILENAME);

  return NREAD ;

} // end of SNTABLE_DUMP_VALUES


// =========================================
int  SNTABLE_DUMP_OUTLIERS(char *FILENAME, char *TABLENAME, 
			   int NVAR, char **VARLIST, int IVAR_NPT, 
			   float *OUTLIER_NSIGMA, 
			   FILE *FP_OUTFILE, char *LINEKEY, char *SEPKEY ) {

  // Created Aug 2014
  // create text/fitres file with list if variables
  // from input VARLIST.
  // Function returns number of outliers dumped.
  //
  // Oct 26 2014: use refactored system.
  // Jul 22 2017: add LINEKEY argument.
  // Feb    2018: check opton to dump everything
  // Nov 30 2020: pass IVAR_NPT to get column name NOBS or NPTFIT
  
  int  NDUMP, ivar, indx_store ;
  bool match ;
  char msg[80], *varName, simVar[80] ;
  char fnam[] = "SNTABLE_DUMP_OUTLIERS" ;

  // --------------- BEGIN -------------

  sprintf(msg,"Dump Outliers from Table = '%s'", TABLENAME);
  TABLEFILE_INIT_VERIFY(fnam, msg) ;

  // set global OUTLIER_INFO struct

  float Nsig0 = OUTLIER_NSIGMA[0] ;
  float Nsig1 = OUTLIER_NSIGMA[1] ;

  OUTLIER_INFO.USEFLAG = 1 ; // set global flag
  if ( Nsig0 == 0.0 && Nsig1 > 0.99E8 ) 
    { OUTLIER_INFO.USEFLAG = 2; } // flag to dump all OBS

  OUTLIER_INFO.CUTWIN_NSIGMA[0] = Nsig0 ;
  OUTLIER_INFO.CUTWIN_NSIGMA[1] = Nsig1 ;

  OUTLIER_INFO.CUTWIN_CHI2FLUX[0] = Nsig0*Nsig0 ;
  OUTLIER_INFO.CUTWIN_CHI2FLUX[1] = Nsig1*Nsig1 ;

  varName = OUTLIER_INFO.VARNAME[INDX_OUTLIER_NPTFIT] ;
  sprintf(varName, "%s", VARLIST[IVAR_NPT] ); // Nov 30 2020

  varName = OUTLIER_INFO.VARNAME[INDX_OUTLIER_IFILT] ;
  sprintf(varName, "%s", OUTLIER_VARNAME_IFILT) ;

  varName = OUTLIER_INFO.VARNAME[INDX_OUTLIER_CHI2] ;
  sprintf(varName, "%s", OUTLIER_VARNAME_CHI2) ;

  for(indx_store=0; indx_store < NVAR_OUTLIER_DECODE; indx_store++ ) 
    { OUTLIER_INFO.IVAR[indx_store] = -9 ; }

  for(ivar=0; ivar < NVAR; ivar++ ) {
    for(indx_store=0; indx_store < NVAR_OUTLIER_DECODE; indx_store++ ) {
      varName = OUTLIER_INFO.VARNAME[indx_store] ;
      match = false;

      if ( strcmp(VARLIST[ivar],varName) == 0 ) 
	{  OUTLIER_INFO.IVAR[indx_store] = ivar;  match = true;  }

      // try CHI2FLUX_SIM
      sprintf(simVar,"%s_SIM", OUTLIER_INFO.VARNAME[indx_store]);
      if ( strcmp(VARLIST[ivar],simVar) == 0 ) 
	{ OUTLIER_INFO.IVAR[indx_store] = ivar;  match = true; }

      (void)match;
      /* xxx
      if ( match ) {
	printf(" xxx %s: varname = %s  indx_store=%d -> ivar=%d\n", 
	       fnam, varName, indx_store, ivar ); 
      }
      xxxx*/

    }
  } // end ivar loop


  NDUMP = 
    SNTABLE_DUMP_VALUES(FILENAME,TABLENAME, NVAR, VARLIST, IVAR_NPT,
			FP_OUTFILE, LINEKEY, SEPKEY );

  // print summary-stats to stdout
  if ( OUTLIER_INFO.USEFLAG == 1 ) { SNTABLE_SUMMARY_OUTLIERS(); }

  return NDUMP ;

} // end of SNTABLE_DUMP_OUTLIERS


// ================================
bool ISTABLEVAR_IFILT(char *VARNAME) {
  bool ISVAR = ( strcmp(VARNAME,OUTLIER_VARNAME_IFILT) == 0 )  ;
  return ISVAR;
} 

// ============================================================
void SNTABLE_SUMMARY_OUTLIERS(void) {

  // print outlier summary for each band, and for grand total.
  // print to stdout.

  float frac = 0.0 ;
  int   N1, N0, ISBAND, IFILT ;
  char  txt[20];

  printf("\n");
  
  for(IFILT=1; IFILT <= MXFILTINDX; IFILT++ ) {
    frac = 0.0 ;

    if ( IFILT < MXFILTINDX ) {
      N0 = OUTLIER_INFO.NEP_TOT[IFILT] ;
      N1 = OUTLIER_INFO.NEP_SELECT[IFILT] ; 
      sprintf(txt, "%c-band", FILTERSTRING[IFILT] );
      ISBAND = 1;
    }
    else {  
      // total over all filters
      N0 = OUTLIER_INFO.NEP_TOT[0] ;
      N1 = OUTLIER_INFO.NEP_SELECT[0] ; 
      sprintf(txt, "Total " );
      ISBAND = 0 ;
    }

    // bail for filter with no epochs, but always print
    // something for the total, even if there are no epochs.
    if ( N0 == 0 && ISBAND ) { continue ; }
    if ( N0 >  0 ) { frac = (float)N1 / (float)N0 ; }

    printf("  %s Outlier fraction : %5d/%6d = %.5f ",  txt, N1, N0, frac);
    if ( ISBAND )  { printf("  (IFILTOBS=%2d) ", IFILT ); }
    printf("\n");
    fflush(stdout);
  } // end IFILT loop

} // end of  SNTABLE_SUMMARY_OUTLIERS

void SNTABLE_AUTOSTORE_RESET(void) {
  NFILE_AUTOSTORE = 0 ;
}

void sntable_autostore_reset__(void)
{ SNTABLE_AUTOSTORE_RESET(); }

// =====================================================
int SNTABLE_AUTOSTORE_INIT(char *fileName, char *tableName, 
			   char *varList, int optMask) {

  // Created Oct 2014
  // One-call init to replace 3 functions:
  // SNTABLE_READPREP, SNTABLE_READPREP_VARDEF, SNTABLE_READ_EXEC.
  // *varList is a comma-separated list of variables.
  // Note that pointers are NOT passed, thus variables
  // are all auto-stored internally as double.
  //
  // Retreive values with 
  //   SNTABLE_AUTOSTORE_READ(CCID, varName, *istat, &VAL_D, VAL_C);
  //
  // This function is useful if you do NOT want to bother allocating 
  // your own memory, or if you need a fortran interface.
  // 
  // Inputs:
  //  *fileName  : name of file, any format (root or ascii)
  //  *tableName : name of table to read
  //  *varList   : comma-separated list of variables to read/store
  //               varList = 'ALL' --> read everything.
  //   optMask   : mask of options (was vboseflag)
  //      1=print, 2=abort if no varname matches, 4=append next file
  //
  // Output:
  //   Function returns number of table entries/rows.
  //
  // Nov 29 2016: avoid filling array when indx=-9 --> no variable.
  //              Free un-used storage memory.
  //
  // Dec 7 2016: allow ROW column name in addition to CID or CCID
  //
  // Jan 6 2017: (optMask & 4) -> append next file.
  //             Allow multiple files to be read & stored.
  //             Check for UNIQUE varName.
  //
  // Jan 11 2017: call TABLEFILE_CLOSE at end.
  //
  // May 11 2017: call IVAR_READTABLE_POINTER so that non-existent
  //              variables are NOT stored in autoStore arrays.
  //
  // July 11 2017: pass 'CID CCID' instead of 'CCID CID' so that
  //               last element (CCID) has priority if both are defined.
  //               Needed to work with ML_APPLY in NN pipeline.
  //
  // Oct 14 2020: 
  //   + fix ABORT feature if no variable name matches
  //   + use catVarList_with_comma util
  //
  // Aug 26 2026: construct varName_withCast using global VARNAME_TABLE_IDLIST,
  //              that has ROW as first element to take priority over CID, CCID, etc ...
  //              ROW priority is needed for, e.g. MAGCOR_FILE
  //
  // Sep 10 2026: abort of NFILE_AUTOSTORE exceeds bound

  bool APPEND_FLAG, ABORT_FLAG;
  int  IFILETYPE, NF, ICAST, UNIQUE ;
  int  NVAR_USR, ivar, NROW, indx, j ;
  char *ptrtok, *tmpVar, varName_withCast[MXCHAR_VARNAME+20];
  char *varList_table, *varList_table_ptrtok;
  char varName[MXCHAR_VARNAME], ctmp[40] ;
  char readOpt[] = "read";
  char blankFile[] = "" ;
  void *ptrStore;
  char fnam[] = "SNTABLE_AUTOSTORE_INIT" ;

  // -------------- BEGIN --------------

  // do global init if not already done.
  if ( CALLED_TABLEFILE_INIT != 740 ) { TABLEFILE_INIT();  }
  printf("   %s\n", fnam); fflush(stdout);

  // May 2022:
  // after reading autostore, reset NFILE for different autostore usage
  if ( NREAD_AUTOSTORE > 0 ) 
    { NFILE_AUTOSTORE = NREAD_AUTOSTORE = 0;  } 

  // check option to store multiple files
  ABORT_FLAG  = ( optMask & 2 ) ;
  APPEND_FLAG = ( optMask & 4 ) ; // append more variables
  if ( APPEND_FLAG || NFILE_AUTOSTORE==0 ) { NFILE_AUTOSTORE++ ; }
	
  if ( NFILE_AUTOSTORE > MXFILE_AUTOSTORE ) {
    print_preAbort_banner(fnam);
    printf("\t fileName = %s \n", fileName);
    printf("\t varList  = %s \n", varList);
    printf("\t optMask  = %d \n", optMask);
    sprintf(MSGERR1,"NFILE_AUTOSTORE=%d exceeds MXFILE_AUTOSTORE bound", NFILE_AUTOSTORE);
    sprintf(MSGERR2,"Either combine files or increase MXFILE_AUTOSTORE");
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2); 
  } 

  varList_table        = (char*) malloc( MXCHAR_VARLIST * sizeof(char) );
  varList_table_ptrtok = (char*) malloc( MXCHAR_VARLIST * sizeof(char) );
  varList_table[0] = 0;

  NF = NFILE_AUTOSTORE-1;  // file index
  SNTABLE_AUTOSTORE[NF].NVAR = 0 ;
  SNTABLE_AUTOSTORE[NF].NROW = 0 ;
  SNTABLE_AUTOSTORE[NF].IFILETYPE = -9;
  SNTABLE_AUTOSTORE[NF].IROW_SEARCH[0] = -9;
  SNTABLE_AUTOSTORE[NF].IROW_SEARCH[1] = -9;

  // open file and return file type(root,text)
  IFILETYPE = TABLEFILE_OPEN(fileName,readOpt, fnam) ;
  SNTABLE_READPREP(IFILETYPE,tableName );


  // make comma-sep list of variables in table header;
  // skip CID by starting at ivar=1
  for( ivar = 1 ; ivar < READTABLE_POINTERS.NVAR_TOT; ivar++ ) {    
    tmpVar = READTABLE_POINTERS.VARNAME[ivar];  
    catVarList_with_comma(varList_table, tmpVar); 
  }

  if ( strcmp(varList,"ALL") == 0 ) 
    { sprintf(varList_table_ptrtok, "%s", varList_table); }
  else
    { sprintf(varList_table_ptrtok, "%s", varList); }

  // printf("\n xxx varList = '%s' \n\n", varList_local); fflush(stdout);

  // get list of variables
  ptrtok = strtok(varList_table_ptrtok,",");
  NVAR_USR = 0 ;
  while ( ptrtok != NULL ) {
    sprintf(varName, "%s",   ptrtok );
    ptrtok = strtok(NULL,"," );	

    if ( strcmp(varName,"CID" )  == 0 ) { continue ; } // avoid duplicate CCID
    if ( strcmp(varName,"CIDint")== 0 ) { continue ; } 
    if ( strcmp(varName,"CCID" ) == 0 ) { continue ; } // avoid duplicate CCID
    if ( strcmp(varName,"ROW"  ) == 0 ) { continue ; } // May 1 2017
    if ( strcmp(varName,"SNID" ) == 0 ) { continue ; } // Mar 13 2021
    if ( strcmp(varName,"GALID") == 0 ) { continue ; } // May 2021

    if ( IVAR_READTABLE_POINTER(varName) < 0 ) { continue ; }

    if ( EXIST_VARNAME_AUTOSTORE(varName) ) {
      sprintf(MSGERR1,"varName='%s' already defined in AUTOSTORE", varName);
      sprintf(MSGERR2,"Check previous AUTOSTORE declarations.");
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2); 
    }

    sprintf(SNTABLE_AUTOSTORE[NF].VARNAME[NVAR_USR],"%s", varName);
    NVAR_USR++ ;
  }


  // abort if no variables are found 
  if ( ABORT_FLAG && NVAR_USR == 0 ) {
    print_preAbort_banner(fnam);

    printf("\n Requested variables to find:\n\t%s\n", varList);   
    printf("\n Available VARNAMES in file: \n\t%s\n", varList_table);

    sprintf(MSGERR1,"Found no varName matches in");
    sprintf(MSGERR2,"%s", fileName);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2); 
  }

  // get number of rows needed to allocate memory
  NROW = SNTABLE_NEVT(blankFile,tableName);

  // - - - - - -
  // load scalars into global
  SNTABLE_AUTOSTORE[NF].NVAR      = NVAR_USR ; 
  SNTABLE_AUTOSTORE[NF].NROW      = NROW ;
  SNTABLE_AUTOSTORE[NF].IFILETYPE = IFILETYPE ; 

  printf("\t Malloc %d autoStore arrays for %d rows (IFILE=%d).\n", 
	 NVAR_USR, NROW, NF ); fflush(stdout);

  //  maloc CCID and pointers.
  SNTABLE_AUTOSTORE_malloc(0,NF,-9); 

  // init each variable with auto-generated memory
  // Tack on CID since user will fetch values based on CID (or GALID)
  const char *TABLE_IDLIST[] = VARNAME_TABLE_IDLIST ;
  varName_withCast[0] = 0 ;
  for(j=0; j < N_VARNAME_TABLE_IDLIST; j++ ) {
    sprintf(ctmp,"%s:C ", TABLE_IDLIST[j] );
    strcat(varName_withCast,ctmp);
  }


  ivar = SNTABLE_READPREP_VARDEF(varName_withCast, 
				 SNTABLE_AUTOSTORE[NF].CCID, NROW, 1);


  if ( ivar < 0 ) {
    sprintf(MSGERR1,"Could not find required '%s'", varName_withCast);
    sprintf(MSGERR2,"Check %s", fileName);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2); 
  }

  for(ivar=0; ivar < NVAR_USR; ivar++ ) {

    SNTABLE_AUTOSTORE[NF].EXIST[ivar] = 0 ;

    sprintf(varName,"%s", SNTABLE_AUTOSTORE[NF].VARNAME[ivar]) ;
    ICAST = get_ICAST_READTBLE_POINTER(varName); // cast in file

    // if varName is a duplicate from previous file, then append
    // varName -> varName_[NF+1] so that each stored varName is unique.
    // Allows combining files with same varNames.
    UNIQUE = UNIQUE_AUTOSTORE_VARNAME(NF,varName);
    if ( UNIQUE == 0 ) {
      sprintf(SNTABLE_AUTOSTORE[NF].VARNAME[ivar], "%s_%d", varName, NF+1);
    }

    if ( ICAST < 0 ) { continue ; }   

    if ( ICAST == ICAST_C )  {  
      sprintf(varName_withCast,"%s:C", varName ); 
      SNTABLE_AUTOSTORE_malloc(ICAST_C,NF,ivar); 
      ptrStore = SNTABLE_AUTOSTORE[NF].CVAL[ivar] ; 
    }
    else  {
      sprintf(varName_withCast,"%s:D", varName ); 
      SNTABLE_AUTOSTORE_malloc(ICAST_D,NF,ivar); 
      ptrStore = SNTABLE_AUTOSTORE[NF].DVAL[ivar] ;  
    }

    indx = SNTABLE_READPREP_VARDEF(varName_withCast, ptrStore, NROW, 1);

    if ( indx >= 0 ) { 
      SNTABLE_AUTOSTORE[NF].IVARMAP[indx] = ivar ; 
      SNTABLE_AUTOSTORE[NF].EXIST[ivar]   = 1; 
      SNTABLE_AUTOSTORE[NF].ICAST_READ[ivar]   = ICAST ; 
    }
    else {
      sprintf(MSGERR1,"Invalid indx=%d for %s", indx, varName_withCast);
      sprintf(MSGERR2,"returned from SNTABLE_READPREP_VARDEF" );
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2); 
    }
    
  } // end ivar loop


  // read table and store values.
  NROW = SNTABLE_READ_EXEC(0);
  SNTABLE_AUTOSTORE[NF].NROW = NROW ;

  // init LASTREAD quantities
  LASTREAD_AUTOSTORE.IFILE = -9;
  LASTREAD_AUTOSTORE.IROW_MATCH[0]  = -9;
  LASTREAD_AUTOSTORE.IROW_MATCH[1]  = -9;
  sprintf(LASTREAD_AUTOSTORE.CCID,"XXX");

  free(varList_table); free(varList_table_ptrtok);

  return NROW ;

} // SNTABLE_AUTOSTORE_INIT


// fortran/mangled function
int sntable_autostore_init__(char *fileName, char *tableName, 
			     char *varList, int *optMask ) {
  return SNTABLE_AUTOSTORE_INIT(fileName,tableName,varList,*optMask);
}


// ===================================================
void  SNTABLE_AUTOSTORE_malloc(int OPT, int IFILE, int IVAR) {

  // Created Jan 2017
  // OPT =  0  --> mallic CCID, and create NVAR pointers
  // OPT = +1  --> malloc char for each row
  // OPT = +8  --> malloc double for each row
  // OPT = -1  --> free char mem 
  // OPT = -8  --> free double mem 
  //
  // IVAR used only to free memory for undefined variable.
  //

  float FMEMTOT = 0.0 ;
  int MEMC, MEMD, NROW, NVAR_USR ;
  char fnam[] = "SNTABLE_AUTOSTORE_malloc" ;

  // -------------- BEGIN -------------

  MEMC = sizeof(char);  (void)MEMC;
  MEMD = sizeof(double);
  NROW = SNTABLE_AUTOSTORE[IFILE].NROW ;
  NVAR_USR =  SNTABLE_AUTOSTORE[IFILE].NVAR ;

  if ( OPT == 0 ) {

    // setup CCID for each row
    FMEMTOT += malloc_strlist(+1, NROW, MXCHAR_CCID, &SNTABLE_AUTOSTORE[IFILE].CCID );

    // set up char pointer for each variable (but not over rows)
    SNTABLE_AUTOSTORE[IFILE].CVAL  = (char***)malloc( NVAR_USR*sizeof(char**));

    // set up double pointer for each variable
    SNTABLE_AUTOSTORE[IFILE].DVAL = (double**) malloc( NVAR_USR*sizeof(double*));

  }

  else if ( OPT == ICAST_C) {
    FMEMTOT += malloc_strlist(+1, NROW, MXCHAR_CCID, &SNTABLE_AUTOSTORE[IFILE].CVAL[IVAR] );    
  }
  else if ( OPT == ICAST_D ) {
    SNTABLE_AUTOSTORE[IFILE].DVAL[IVAR] = (double*)malloc(NROW*MEMD); 

  }
  else if ( OPT == -ICAST_C ) {

    FMEMTOT = malloc_strlist(-11, NROW, MXCHAR_CCID, &SNTABLE_AUTOSTORE[IFILE].CVAL[IVAR] );
  }
  else if ( OPT == -ICAST_D ) {
    free( SNTABLE_AUTOSTORE[IFILE].DVAL[IVAR] );
  }

  if ( OPT < 0 ) {
    char *ptrVar = SNTABLE_AUTOSTORE[IFILE].VARNAME[IVAR] ;
    printf("\t %s: free mem for IFILE=%d IVAR=%d(%s) \n",
	   fnam, IFILE, IVAR, ptrVar ); fflush(stdout);
  }

  return ;

} // end SNTABLE_AUTOSTORE_malloc

// ============================================
int EXIST_VARNAME_AUTOSTORE(char *varName) {

  // Created Nov 29 2016
  // Returns 1 if varName exists.
  // 
  // Jan 6, 2017: check all files. 
  // Oct 27 2020: if varName == LIST, list all varNames and return 0
  // Dec 13 2021: refactor to use IVAR_VARNAME_AUTOSTORE
  //
  int ivar, icast, ifile ;
  // ------- BEGIN ---------

  ivar = IVAR_VARNAME_AUTOSTORE(varName, &icast, &ifile);

  if ( ivar >=  0 ) 
    { return 1; }  // true
  else
    { return(0); } // false
  
} // end   int EXIST_VARNAME_AUTOSTORE

int exist_varname_autostore__(char *varName) {
  return EXIST_VARNAME_AUTOSTORE(varName);
}


void GET_MINMAX_VARNAME_AUTOSTORE(char *VARNAME, double *VALMIN, double *VALMAX) {

  // Created Aug 2026
  // Return VALMIN and VALMAX for this VARNAME

  int irow, NROW=0, IVAR_READ=-9, ICAST_READ=-9, IFILE_READ = -9;
  double dval;
  char fnam[] = "GET_MINMAX_VARNAME_AUTOSTORE";  (void)fnam;
  // ------------ BEGIN -------------

  *VALMIN =  1.0E20 ;
  *VALMAX = -1.0E20 ;

  IVAR_READ = IVAR_VARNAME_AUTOSTORE(VARNAME, &ICAST_READ, &IFILE_READ);
  NROW      = SNTABLE_AUTOSTORE[IFILE_READ].NROW ; // total number of rows read

  if ( IVAR_READ < 0  ) {
    sprintf(MSGERR1,"Cannot find min/max for %s", VARNAME);
    sprintf(MSGERR2,"because %s does not exist in AUTOSTORE table.", VARNAME ); 
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2); 
  }

  if ( ICAST_READ == ICAST_C  ) {
    sprintf(MSGERR1,"Cannot find min/max for %s", VARNAME);
    sprintf(MSGERR2,"because %s is a character string", VARNAME ); 
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2); 
  }


  for (irow=0; irow < NROW; irow++ ) {
    dval = (double)SNTABLE_AUTOSTORE[IFILE_READ].DVAL[IVAR_READ][irow];
    if ( dval < *VALMIN ) { *VALMIN = dval; }
    if ( dval > *VALMAX ) { *VALMAX = dval; }
  }
  

  //.xyz
  return;

} // end GET_MINMAX_VARNAME_AUTOSTORE

void get_minmax_varname_autostore__(char *VARNAME, double *VALMIN, double *VALMAX)
{ GET_MINMAX_VARNAME_AUTOSTORE(VARNAME, VALMIN, VALMAX); }

// ============================================
int IVAR_VARNAME_AUTOSTORE(char *varName, int *ICAST, int *IFILE) {

  // Created Dec 13 2021
  // Returns ivar [0:NVAR-1] if varName exists; else return -9
  // Jan 2025: return *ICAST to allow for double and chars
  // Aug 2026: return *IFILE
  // Sep 3 2026: return ivar instead of ivar_tot (to work with multiple autostore files)

  int ivar, ifile, ivar_tot, NVAR_USR ;
  char *varName_autostore, CCAST[2] ;
  bool EXIST ;
  bool PRINT_LIST = ( strcmp(varName,"LIST") == 0 ) ;
  // ------- BEGIN ---------

  *ICAST = *IFILE = -9;

  ifile = ivar_tot = 0;
  for(ifile=0; ifile < NFILE_AUTOSTORE; ifile++ ) {
    NVAR_USR = SNTABLE_AUTOSTORE[ifile].NVAR ;
    for(ivar=0; ivar < NVAR_USR; ivar++ ) {
      EXIST             = SNTABLE_AUTOSTORE[ifile].EXIST[ivar];
      varName_autostore = SNTABLE_AUTOSTORE[ifile].VARNAME[ivar];
      *ICAST            = SNTABLE_AUTOSTORE[ifile].ICAST_READ[ivar];
      *IFILE            = ifile;
      sprintf(CCAST, "%c", CCAST_TABLEVAR[*ICAST]);
      if ( PRINT_LIST ) {
	printf("\t VARNAME[ifile=%d,ivar=%2.2d] = %s  (ICAST=%d / CAST=%s) \n", 
	       ifile, ivar, varName_autostore, *ICAST, CCAST);
	fflush(stdout);
      }
      if ( strcmp(varName_autostore,varName)==0 ) {
	if ( EXIST ) { return(ivar) ; }
      }
      ivar_tot++ ;
    }
  }

  // varName does NOT exist
  return(-9);
  
} // end   int IVAR_VARNAME_AUTOSTORE


// =========================================================
int NVAR_MATCH_AUTOSTORE(char *varString, char *varList) {

  // Created May 2023
  // For input *varString, return comma-sep *varList of AUTOSTORE
  // varNames that contain *varString.
  // Example: varString = "REDSHIFT" -> 
  //  *varList = "REDSHIFT_CMB,REDSHIFT_CMB_ERR,REDSHIFT_HELIO,REDSHIFT_HELIO_ERR"
  //
  int NVAR_MATCH = 0 ;
  int ivar, ifile, NVAR_USR ;
  char *varName_autostore ;
  //  char fnam[] = "NVAR_MATCH_AUTOSTORE" ;

  // ----------- BEGIN ------------

  varList[0] = 0 ;

  for(ifile=0; ifile < NFILE_AUTOSTORE; ifile++ ) {
    NVAR_USR = SNTABLE_AUTOSTORE[ifile].NVAR ;
    for(ivar=0; ivar < NVAR_USR; ivar++ ) {
      if ( !SNTABLE_AUTOSTORE[ifile].EXIST[ivar] ) { continue; }

      varName_autostore = SNTABLE_AUTOSTORE[ifile].VARNAME[ivar];

      if ( strstr(varName_autostore,varString) != NULL ) {
	catVarList_with_comma(varList,varName_autostore);
	NVAR_MATCH++ ;
      }

    } // end ivar
  } // end ifile

  return NVAR_MATCH ;

} // end NVAR_MATCH_AUTOSTORE


// ===========================================
int IVAR_READTABLE_POINTER(char *varName) {

  // Created May 11 2017
  // For input varName, returns IVAR index in READTABLE_POINTERS.
  // If no match, returns -9.

  int ivar, IVAR = - 9;
  char *tmp_varName;
  char fnam[] = "IVAR_READTABLE_POINTER"; (void)fnam;

  // ------------- BEGIN ------------

  for( ivar = 1 ; ivar < READTABLE_POINTERS.NVAR_TOT; ivar++ ) {    
    tmp_varName = READTABLE_POINTERS.VARNAME[ivar];  
    if ( strcmp(varName,tmp_varName) == 0 ) { IVAR = ivar; }
  }

  return(IVAR);

} // end IVAR_READTABLE_POINTER

// ===========================================
int  UNIQUE_AUTOSTORE_VARNAME(int IFILE, char *VARNAME) {

  // Created Jan 2017
  // Returns true (=1) of this VARNAME is unique.
  // Returns false (=0) of VARNAME exists in previous ifile.

  int ifile, ivar, NVAR_USR ;
  char *tmpVarName ;
  //  char fnam[] =  "UNIQUE_AUTOSTORE_VARNAME" ;

  // ------------- BEGIN ------------

  // on first file, all varNames are unique by definition
  if ( IFILE == 0 ) { return(1); }

  for(ifile=0; ifile < IFILE; ifile++ ) {
    NVAR_USR = SNTABLE_AUTOSTORE[ifile].NVAR ;
    for(ivar=0; ivar < NVAR_USR; ivar++ ) {
      tmpVarName = SNTABLE_AUTOSTORE[ifile].VARNAME[ivar] ;
      if ( strcmp(tmpVarName,VARNAME) == 0 ) { return(0); }
    }
  }

  return(1);

} // end UNIQUE_AUTOSTORE_VARNAME

// =====================================
int SNTABLE_AUTOSTORE_READ(char *CCID, char *VARNAME, int *ISTAT,
			   double *DVAL, char *CVAL ) {

  // Created Oct 2013 by R.Kessler
  //
  // For input CCID and variable name *varName,
  // If *VARNAME is double, return *DVAL
  // If *VARNAME is char,   return *CVAL
  //
  // *ISTAT =  0  if CCID is found;
  // *ISTAT = -1  if CCID is NOT found 
  // *ISTAT = -2  if VARNAME is NOT found
  //
  // Function return number of *DVAL values returned
  //  
  //
  // Jan 6, 2017: 
  //   + check each autoStore file for varName.
  //   + refactor to return both double (DVAL) and char (CVAL), 
  //     but only one is set according to the cast of VARNAME.
  //
  // Oct 20 2020:
  //   + do NOT abort on missing varname; instead, return ISTAT = -2
  //
  // Apr 11 2026: change function from void to int, and return number of
  //      rows matching CCID; e.g., light curve or quantiles.
  //      Note that IROW is now IROW[2] = first and last row matching CID.
  //
  // Sep 10 2026: 
  //  + call new utility fetch_autostore_indices(..) to get IFILE_READ and IVAR_READ
  //  + call new util get_autostore_irow to return IROW_MATCH
  //  + check IROW_SEARCH for faster search

  int NROW_MATCH = 0;  
  int IVAR_READ, IFILE_READ, irow ;
  int NROW_TOT, ICAST, *PTR_IROW_SEARCH_AUTOSTORE,  IROW_SEARCH[2], IROW_MATCH[2] ;
  bool REQUIRE_FULLMATCH = true;
  int  LDMP = 0; // ( strstr(VARNAME,"MAGCOR") != NULL  && strcmp(CCID,"1341390-62472.348-Z")==0 );
  char fnam[] = "SNTABLE_AUTOSTORE_READ" ;

  // ------------- BEGIN --------------

  // DVAL[0] = -999.0; // this causes wierd problems, so don't init this
  CVAL[0] = 0; // init outputs

  *ISTAT = -1 ;       // default is that CCID is not found.
  IROW_MATCH[0] = IROW_MATCH[1] = -9 ;
  NREAD_AUTOSTORE++ ;


  fetch_autostore_indices(VARNAME, &IFILE_READ, &IVAR_READ );
  if ( IFILE_READ >= 0 && IVAR_READ >= 0 ) { goto FIND_CCID; }

  if ( LDMP ) {
    printf(" 0. xxx ---------------------------------------------- \n");
    printf(" 1. xxx %s: IVAR_READ=%d  IFILE_READ=%d \n", fnam, IVAR_READ, IFILE_READ);    
    fflush(stdout);
  }

  if ( IVAR_READ < 0  || IFILE_READ < 0 ) { *ISTAT = -2; return 0 ; }

 FIND_CCID:

  if ( LDMP ) {
    printf(" 0.  xxx ---------------------------------------------- \n");
    printf(" 1.  xxx %s: IVAR_READ=%d  IFILE_READ=%d \n", fnam, IVAR_READ, IFILE_READ);    
    fflush(stdout);
  }

  ICAST    = SNTABLE_AUTOSTORE[IFILE_READ].ICAST_READ[IVAR_READ] ;    
  NROW_TOT = SNTABLE_AUTOSTORE[IFILE_READ].NROW ; // total number of rows read

  // if IFILE and CCID are the same as last time, 
  // skip slow check of all CCIDs

  bool IS_SAME_FILE = ( IFILE_READ == LASTREAD_AUTOSTORE.IFILE );
  bool IS_SAME_CCID = ( strcmp(CCID,LASTREAD_AUTOSTORE.CCID)==0);

  if ( LDMP ) {
    printf(" 2a. xxx %s: CCID = '%s'   VARNAME = '%s'  \n", fnam, CCID, VARNAME); 
    printf(" 2b. xxx %s: IS_SAME_[FILE,CCID]=%d,%d LAST IROWS=%d to %d \n", 
	   fnam, IS_SAME_FILE, IS_SAME_CCID, 
	   LASTREAD_AUTOSTORE.IROW_MATCH[0], LASTREAD_AUTOSTORE.IROW_MATCH[1]);
    fflush(stdout);
  }

  if (IS_SAME_FILE && IS_SAME_CCID )  { 
    IROW_MATCH[0] =  LASTREAD_AUTOSTORE.IROW_MATCH[0] ;   // first row
    IROW_MATCH[1] =  LASTREAD_AUTOSTORE.IROW_MATCH[1] ;   // last row
    goto SET_OUTVAL; 
  }

  // .xyz something similar to abive is needed for WAVECOR lookup in magcor file.

  if (LDMP ) { printf(" 3.  xxx %s search for IROW ... \n", fnam); fflush(stdout); }


  PTR_IROW_SEARCH_AUTOSTORE = SNTABLE_AUTOSTORE[IFILE_READ].IROW_SEARCH ;
  if ( PTR_IROW_SEARCH_AUTOSTORE[0] >= 0 ) {
    // use restricted row range to search (based on external call to SET_AUTOSTORE_ROWRANGE)
    IROW_SEARCH[0] = PTR_IROW_SEARCH_AUTOSTORE[0];
    IROW_SEARCH[1] = PTR_IROW_SEARCH_AUTOSTORE[1];
  }
  else {
    // search entire table (default)
    IROW_SEARCH[0] = 0;  
    IROW_SEARCH[1] = NROW_TOT-1; 
  }
  get_autostore_irow(IFILE_READ, CCID, REQUIRE_FULLMATCH, IROW_SEARCH, IROW_MATCH);

  if ( IROW_MATCH[0] < 0 ) { return 0; } // could not find CCID

 SET_OUTVAL:

  if(LDMP) { printf(" 4. xxx %s IROW_MATCH = %d %d  ICAST=%d \n", 
		    fnam, IROW_MATCH[0], IROW_MATCH[1], ICAST ); fflush(stdout); }

  *ISTAT = 0 ;
  if ( ICAST == ICAST_C ) {  
    irow = IROW_MATCH[0]; // maybe later put loop here, but need to modify CVAL cast
    sprintf(CVAL, "%s", SNTABLE_AUTOSTORE[IFILE_READ].CVAL[IVAR_READ][irow]) ; 
  }
  else  { 
    // return double for D,F,I    
    for (irow=IROW_MATCH[0]; irow <= IROW_MATCH[1]; irow++ ) {
      DVAL[NROW_MATCH] = SNTABLE_AUTOSTORE[IFILE_READ].DVAL[IVAR_READ][irow]; 
      NROW_MATCH++ ;
    }
  }

  LASTREAD_AUTOSTORE.IFILE = IFILE_READ ;
  LASTREAD_AUTOSTORE.IROW_MATCH[0]  = IROW_MATCH[0];
  LASTREAD_AUTOSTORE.IROW_MATCH[1]  = IROW_MATCH[1];
  sprintf(LASTREAD_AUTOSTORE.CCID,"%s", CCID );

  // if we get here, return 'not found' value.
  return NROW_MATCH ;

} // end of SNTABLE_AUTOSTORE_READ

// fortran/mangle function
void sntable_autostore_read__(char *CCID, char *varName, int *ISTAT, 
			      double *DVAL, char *CVAL ) {
  SNTABLE_AUTOSTORE_READ(CCID,varName,ISTAT,DVAL,CVAL);
}


void get_autostore_irow(int IFILE, char *CCID, bool REQUIRE_FULLMATCH, 
			int *IROW_SEARCH, int *IROW_MATCH ) {

  // Created Sep 10 2026
  int irow ;
  bool MATCH ;
  char *tmpCCID;
  char fnam[] = "get_autostore_irow" ;  (void)fnam;
  
  // ------------ BEGIN -------------

  for(irow=IROW_SEARCH[0]; irow <= IROW_SEARCH[1]; irow++ ) {
    tmpCCID = SNTABLE_AUTOSTORE[IFILE].CCID[irow] ;

    MATCH = false;

    if ( REQUIRE_FULLMATCH ) {
      if ( tmpCCID[0]  == CCID[0]      ) {  // quick check first char
	MATCH = ( strcmp(tmpCCID,CCID) == 0 ) ;
      }
    }
    else {
      // partial match to first n chars where n = strlen(CCID)
      MATCH = ( strncmp(tmpCCID, CCID, strlen(CCID) ) == 0 );
    }

    if ( MATCH )  {
      if ( IROW_MATCH[0] < 0 ) { IROW_MATCH[0] = irow; } // first row
      IROW_MATCH[1] = irow ;                       // last row
    }
    else if ( IROW_MATCH[0] >= 0 ) {
      break; // if IROW is set and no CID match, then stop looking
    }
  }
  
  return;

} // end get_autostore_irow

void fetch_autostore_indices(char *VARNAME, int *IFILE, int *IVAR) {

  // Created Sep 2026
  // For input *VARNAME, return IFILE index and IVAR index/

  int IFILE_LOC = -9, IVAR_LOC = -9 ;
  int i, ivar, NVAR_USR ;
  char *tmpVar;
  char fnam[] = "fetch_autostore_indices" ;  (void)fnam ;

  // ------------------- BEGIN ----------------

  // search file and variable indices
  for(i=0; i < NFILE_AUTOSTORE; i++ ) {
    NVAR_USR = SNTABLE_AUTOSTORE[i].NVAR ;
    for(ivar=0; ivar < NVAR_USR; ivar++ ) {
      tmpVar = SNTABLE_AUTOSTORE[i].VARNAME[ivar] ;
      if ( strcmp(tmpVar,VARNAME) == 0 ) 
	{ IVAR_LOC = ivar ; IFILE_LOC = i ;  break ; }   
    }
  }

  // load output args
  *IFILE = IFILE_LOC ;
  *IVAR  = IVAR_LOC ;

  return;

} // end fetch_autostore_indices

void fetch_autostore_ccid(int ifile, int isn, char *ccid) {
  // Created Jan 4 2021
  // If autostore CID names are not known, pass indices here to
  // get ccid.
  sprintf(ccid, "%s", SNTABLE_AUTOSTORE[ifile].CCID[isn] ) ;

} // end fetch_autostore_ccid

void fetch_autostore_ccid__(int *ifile, int *isn, char *ccid) 
{ fetch_autostore_ccid(*ifile, *isn, ccid); }


// ==================================================
void SNTABLE_VARNAMES(char *FILENAME, char *VARNAMES) {

  // Created Oct 2023
  // Return space-sep string of VARNAMES in table, EXCLUDING
  // CID/GALID.
  // Beware: works only for TEXT format

  int  ISOPEN_DEJA, ISTYPE_TEXT ;
  char fnam[] = "SNTABLE_VARNAMES";  (void)fnam; 

  // ------- BEGIN ---------

#ifdef USE_TEXT
  ISOPEN_DEJA = USE_TABLEFILE[OPENFLAG_READ][IFILETYPE_TEXT] ;
  ISTYPE_TEXT = ISFILE_TEXT(FILENAME); 
  if ( ISOPEN_DEJA || ISTYPE_TEXT ) {
    SNTABLE_VARNAMES_TEXT(FILENAME, VARNAMES);
    return ;
  }
#endif

  return;

} // end end SNTABLE_VARLIST


// ========================================
void SET_AUTOSTORE_ROWRANGE(char *SUBSTRING_MATCH, char *VARNAME) {

  // Created Sep 10 2026
  // Find IROW_MATCH range for which CCID (row ID) contains SUBSTRING_MATCH;
  // set this globally to be used for faster lookup by SNTABLE_AUTOSTORE_READ.
  //
  // Initial use is for MAGCOR/WAVECOR file that contains row-ID column
  // ROW = CID-MJD-BAND;
  // setting SUBSTRING_MATCH = "{CID}-" results is much smaller IROW range
  // to search each epoch.

  int   IFILE_READ, IVAR_READ, NROW_TOT, IROW_SEARCH[2], IROW_MATCH[2] ;
  bool  REQUIRE_FULLMATCH = false;  // require partial match, not full match
  int   LDMP = 0;
  char fnam[] = "SET_AUTOSTORE_ROWRANGE" ;  (void)fnam; 

  // --------------- BEGIN ----------------

  fetch_autostore_indices(VARNAME, &IFILE_READ, &IVAR_READ );

  NROW_TOT = SNTABLE_AUTOSTORE[IFILE_READ].NROW ; // total number of rows read
  IROW_SEARCH[0] =  0;   IROW_SEARCH[1] = NROW_TOT-1;
  IROW_MATCH[0]  = -9;   IROW_MATCH[1] = -9;
  get_autostore_irow(IFILE_READ, SUBSTRING_MATCH, REQUIRE_FULLMATCH, IROW_SEARCH, 
		     IROW_MATCH);  // <== return IROW_MATCH

  if ( LDMP ) {
    printf(" xxx %s: SUBSTRING_MATCH='%s' -> IROW_MATCH = %d-%d from IROW_SEARCH=%d-%d \n",
	   fnam, SUBSTRING_MATCH,
	   IROW_MATCH[0], IROW_MATCH[1], IROW_SEARCH[0], IROW_SEARCH[1] );
    fflush(stdout);
  }

  // set next SEARCH range (global) to the match-range
  SNTABLE_AUTOSTORE[IFILE_READ].IROW_SEARCH[0] = IROW_MATCH[0] ;
  SNTABLE_AUTOSTORE[IFILE_READ].IROW_SEARCH[1] = IROW_MATCH[1] ;

  return;
} // SET_AUTOSTORE_ROWRANGE

void set_autostore_rowrange__(char *substring_match, char *varname) 
{ SET_AUTOSTORE_ROWRANGE(substring_match, varname); }


// ========================================
int SNTABLE_NEVT(char *FILENAME, char *TABLENAME) {

  // Created April 2014
  // return number of rows in *TABLENAME (ntuple ID or tree).
  // If input FILENAME is non-null, open/read Nrow/close.
  // If input FILENAME == "", then assume that file is 
  // alread open and just read Nrow.
  // Note that file-type logic is 
  //  [already open (USE_TABLEFILE)] || [ or FILENAME has type ]
  //
  // If there is no file, return NROW=0 (do NOT abort).
  //
  // Nov 2026: update to work for NPZ

  int  ISOPEN_DEJA, ISTYPE_ROOT, ISTYPE_TEXT, ISTYPE_NPZ ;
  int  NEVT = 0 ;
  char msg[80] ;
  char fnam[] = "SNTABLE_NEVT";

  // -------------- BEGIN -------------

  sprintf(msg,"search NROW from table = %s", TABLENAME);
  TABLEFILE_INIT_VERIFY(fnam, msg) ;

  ISTYPE_ROOT = ISTYPE_TEXT = 0 ;

#ifdef USE_ROOT
  ISOPEN_DEJA = USE_TABLEFILE[OPENFLAG_READ][IFILETYPE_ROOT] ;
  ISTYPE_ROOT = ISFILE_ROOT(FILENAME) ;
  if ( ISOPEN_DEJA || ISTYPE_ROOT )  { 
    NEVT = SNTABLE_NEVT_ROOT(FILENAME,TABLENAME); 
    return(NEVT);
  }
#endif

#ifdef USE_NPZ
  // Nov 2026: npz is checked first because ISFILE_TEXT may scan the file
  ISOPEN_DEJA = USE_TABLEFILE[OPENFLAG_READ][IFILETYPE_NPZ] ;
  ISTYPE_NPZ  = ISFILE_NPZ(FILENAME); 
  if ( ISOPEN_DEJA || ISTYPE_NPZ ) {
    NEVT = SNTABLE_NEVT_NPZ(FILENAME); 
    return(NEVT);
  }
#endif

#ifdef USE_TEXT
  ISOPEN_DEJA = USE_TABLEFILE[OPENFLAG_READ][IFILETYPE_TEXT] ;
  ISTYPE_TEXT = ISFILE_TEXT(FILENAME); 
  if ( ISOPEN_DEJA || ISTYPE_TEXT ) {
    NEVT = SNTABLE_NEVT_TEXT(FILENAME); 
    return(NEVT);
  }
#endif

  return NEVT ;

} // end of SNTABLE_NEVT

int  sntable_nevt__(char *FILENAME, char *NAME) {
  return SNTABLE_NEVT(FILENAME,NAME);
}


// ============================================================
// ==================== SNHIST FUNCTIONS ======================
// ============================================================


void SNHIST_INIT(int NDIM, int ID, char *TITLE, 
		 int *NBIN, double *XMIN, double *XMAX ) {

  char fnam[] = "SNHIST_INIT" ;

  if ( NOPEN_TABLEFILE == 0 ) {
    char comment[100];
    sprintf(comment, "Cannot init HISTID=%d (%s)", ID, TITLE );
    TABLEFILE_notOpen_ABORT(fnam, comment );
  }
  

#ifdef USE_ROOT
  if ( ROOT_OUTPUT_OPEN ) 
    { SNHIST_INIT_ROOT( NDIM, ID, TITLE, NBIN, XMIN, XMAX ) ; }
#endif

} // end of SNHIST_INIT


void snhist_init__(int *NDIM, int *ID, char *TITLE, 
		   int *NBIN, double *XMIN, double *XMAX ) {
  SNHIST_INIT(*NDIM, *ID, TITLE, NBIN, XMIN, XMAX);
}

void SNHIST_FILL(int NDIM, int ID, double *VALUE, double WGT) {
  
  // ---------------- BEGIN ----------
  
#ifdef USE_ROOT
  if ( ROOT_OUTPUT_OPEN ) 
    { SNHIST_FILL_ROOT(NDIM,ID,VALUE,WGT); }
#endif

}  // end of SNHIST_FILL

void snhist_fill__(int *NDIM, int *ID, double *VALUE, double *WGT) {
  SNHIST_FILL(*NDIM, *ID, VALUE, *WGT);
}




// ====================
void SNHIST_RDBINS(int NDIM, int ID, char *CTIT, int *NBIN,
		   double *XMIN, double *XMAX) {

  // Jun 2013
  // Read & return histogram binning info and text-title (CTIT).  
  // NBIN, XMIN and XMAX are 1d or 2d arrays depending 
  // on dimension of histogram.
  //
  // Input: ID = integer histogram identifier
  // Outputs:
  //   CTIT = title
  //   NBIN = Number of bins for each dimension
  //   XMIN = min value for each dimension
  //   XMAX = max value for each dimension
  //
  
  char fnam[] = "SNHIST_RDBINS" ;
  int  ISOPEN_DEJA ;
  // ------------- BEGIN -----------

  if ( NDIM < 1 || NDIM > 2 ) {
    sprintf(MSGERR1,"Invalid NDIM=%d for ID=%d", NDIM, ID );
    sprintf(MSGERR2,"NDIM = 1 or 2" ); 
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2); 
  }


#ifdef USE_ROOT
  ISOPEN_DEJA = USE_TABLEFILE[OPENFLAG_READ][IFILETYPE_ROOT] ;
  if ( ISOPEN_DEJA )  { 
    SNHIST_RDBINS_ROOT(NDIM,ID,CTIT,NBIN,XMIN,XMAX); 
    return ;
  }
#endif


  // if we get here, abort.
  sprintf(MSGERR1,"Could not find %dD histogram, HID=%d", NDIM, ID);
  sprintf(MSGERR2,"Check histograms with sntable_dump.pl" ); 
  errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2); 

} // end of SNHIST_RDBINS

void snhist_rdbins__(int *NDIM, int *ID, char *CTIT, int *NBIN,
		     double *XMIN, double *XMAX) {
  SNHIST_RDBINS(*NDIM, *ID, CTIT, NBIN, XMIN, XMAX);
}



void SNHIST_RDCONT(int NDIM, int ID, int NRDBIN, double *CONTENTS) {

  // read histogram contents
  // Inputs: 
  //   NDIM = 1 or 2 ==> dimenstion of histogram
  //   ID   = histogram id
  //   NRDBIN = number of bins
  //
  // Ouptut:
  //   *CONTENTS = histogram contents
  //

  char fnam[] = "SNHIST_RDCONT" ;
  int  ISOPEN_DEJA ;
  // ------------- BEGIN -----------

  if ( NDIM < 1 || NDIM > 2 ) {
    sprintf(MSGERR1,"Invalid NDIM=%d for ID=%d", NDIM, ID );
    sprintf(MSGERR2,"NDIM = 1 or 2" ); 
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2); 
  }


#ifdef USE_ROOT
  ISOPEN_DEJA = USE_TABLEFILE[OPENFLAG_READ][IFILETYPE_ROOT] ;
  if ( ISOPEN_DEJA ) { 
    SNHIST_RDCONT_ROOT(NDIM,ID,NRDBIN,CONTENTS); 
    return ;
  }
#endif

  // if we get here, abort.
  sprintf(MSGERR1,"Could not find %dD histogram, HID=%d", NDIM, ID);
  sprintf(MSGERR2,"Check histograms with sntable_dump.pl" ); 
  errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2); 

} // end of SNHIST_RDCONT

void snhist_rdcont__(int *NDIM, int *ID, int *NRDBIN, double *CONTENTS) {
  SNHIST_RDCONT(*NDIM, *ID, *NRDBIN, CONTENTS) ;
}


// =======================================================
// ================== SUBDIR FUNCTIONS ===================
// =======================================================


// =======================================================
void MAKEDIR_OUTPUT( char *CCID, int CID ) {

  // create directory for this SN.
  // (I) CCID : character representation
  // (I) CID  : integer representation 
  //
  // if CID >= 0 then create subdir SN[CCID]
  // if CID < 0  then CCID is just a generic dirName 
  //

  //  char fnam[] = "MAKEDIR_OUTPUT" ;

  // --------------- BEGIN --------------

  if ( NOPEN_TABLEFILE == 0 ) { return ; }

#ifdef USE_ROOT
  if ( ROOT_OUTPUT_OPEN ) { MAKEDIR_ROOT(CCID,CID); }
#endif

#ifdef USE_TEXT
#endif

  fflush(stdout);

}  // end of MAKEDIR_OUTPUT

void makedir_output__(char *CCID, int *CID ) {
  MAKEDIR_OUTPUT(CCID, *CID);
}


// ===================================================
void CDTOPDIR_OUTPUT(int VBOSE) {

  // cd top topdir if in OPEN-NEW mode; do nothing for READ mode.
  // Nov 2023: pass VBOSE flag to print what it's doing.

  int  NEW ;
  //  char fnam[] = "CDTOPDIR_OUTPUT" ;

  if ( NOPEN_TABLEFILE == 0 ) { return ; }

#ifdef USE_ROOT
  NEW = USE_TABLEFILE[OPENFLAG_NEW][IFILETYPE_ROOT] ;
  if ( NEW && ROOT_OUTPUT_OPEN )  { CDTOPDIR_ROOT(VBOSE);  }
#endif
  
} // end of CDTOPDIR_OUTPUT

void cdtopdir_output__ (int *VBOSE) {
  CDTOPDIR_OUTPUT(*VBOSE);
}



// ===============================================
char *replace_str(char *st, const char *orig, const char *repl) {
  static char buffer[4096];
  char *ch;
  if (!(ch = strstr(st, orig)))
    return st;
  strncpy(buffer, st, ch-st);  
  buffer[ch-st] = 0;
  sprintf(buffer+(ch-st), "%s%s", repl, ch+strlen(orig));
  return buffer;
}


/*  =======================================
      ISFILE_XXX function

   These functions are usable regardless of format,
   so at least we can figure out the file type.

 =========================================== */



// ==============================
int ISFILE_ROOT(char *fileName) {

  // returns true if suffix corresponds to a root file.

#define NSUFFIX_ROOT 2
  int   isuf ;
  char  SUFFIX_ROOT[NSUFFIX_ROOT][8] = 
    { ".root" , ".ROOT"  } ;

  for ( isuf=0; isuf<NSUFFIX_ROOT; isuf++ ) {
    if ( strstr(fileName, SUFFIX_ROOT[isuf] ) != NULL )  { return 1 ; }
  }
  
  return 0;

} // end of ISFILE_ROOT

// ==============================              
int ISFILE_TEXT(char *fileName) {

  // Created Oct 2014
  // returns 1 (true) if suffix corresponds to ascii/text file,
  // or if VARNAMES key is found in header.
  // Returs 0 (false) otherwise.
  //
  // Note that the suffix method must be used for files
  // that don't yet exist; i.e., to be written.
  // The header-key method works only for reading.
  //
  // May 04 2020: return false for fits or FITS file extension.
  // Jan 22 2021: check HOSTLIB extension
  // Oct 04 2021: add M0DIF

#define NSUFFIX_TEXT 20
  int   isuf ;
  char  SUFFIX_TEXT_LIST[NSUFFIX_TEXT][10] = 
    { 
      ".text" ,   ".TEXT",
      ".txt" ,    ".TXT",
      ".fitres",  ".FITRES",
      ".m0dif",   ".M0DIF",
      ".snana",   ".SNANA",    // added Apr 17 2021 (for merged SNANA table)
      ".dat",     ".DAT",
      ".out",     ".OUT",      // added Feb 7 2017
      ".table",   ".TABLE",    // idem
      ".hostlib", ".HOSTLIB",  // added Jan 22 2021
      ".dump",    ".DUMP"      // added Apr 16 2021
    } ;

#define NSUFFIX_SKIP 6
  char  SUFFIX_SKIP_LIST[NSUFFIX_SKIP][10] =   // Nov 2026
    { 
      ".fits",  ".FITS",
      ".npz",   ".NPZ",
      ".root",  ".ROOT"
    };

  char fnam[] = "ISFILE_TEXT" ;

  // ---------- BEGIN ---------

  // ----------------------
  // if fileName is blank then return 0 since we don't know what it is.
  if ( strlen(fileName) == 0 ) { return 0; }

  // Nov 2026: check SKIP list to bail out (fits, npz, root ...)
  for ( isuf=0; isuf < NSUFFIX_SKIP;  isuf++ ) {
    if ( strstr(fileName, SUFFIX_SKIP_LIST[isuf] ) != NULL )  
      { return 0 ; }
  }


  // ------ try each suffix --------
  for ( isuf=0; isuf < NSUFFIX_TEXT;  isuf++ ) {
    if ( strstr(fileName, SUFFIX_TEXT_LIST[isuf] ) != NULL )  
      { return 1 ; }
  }


  // if we get here, the extension is not known so open file
  // and check for for recognizable header key VARNAMES

  FILE *fp ;
  char ctmp[60];
  int NWD=0 ;

  if ( (fp = fopen(fileName,"rt")) == NULL ) {
    sprintf(MSGERR1, "Could not open TEXT FILE = ");
    sprintf(MSGERR2, "'%s'", fileName);    
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  while( (fscanf(fp, "%s", ctmp)) != EOF && NWD < 1000 ) {   
    if ( strcmp(ctmp,"VARNAMES:") == 0 ) { return 1; }
    NWD++ ;
  }

  return 0;

} // end of ISFILE_TEXT

// ==============================              
int ISFILE_NPZ(char *fileName) {

  // Created Oct 19 2026 
  // Nov 2026: fix reversed strstr args (always returned 0 before)

  
  if ( strstr(fileName, ".npz") != NULL ) { return 1;}
  if ( strstr(fileName, ".NPZ") != NULL ) { return 1;}

  if ( strstr(fileName, ".npy") != NULL ) { return 1;}
  if ( strstr(fileName, ".NPY") != NULL ) { return 1;}

  return 0;

} // end ISFILE_NPZ



// =============================================================
//   Nov 26 2026
//   SNTABLE_APPENDCOL tools: append entire columns to an existing table
//   (TEXT or NPZ), instead of appending one row at a time. 
//   The output table format is the same as the input table format.
//   Format-specific work is done in
//     SNTABLE_APPENDCOL_EXEC_TEXT   (sntools_table_text.c)
//     SNTABLE_APPENDCOL_EXEC_NPZ    (sntools_table_npz.c)
//   while everything that is format-independent (storing the columns,
//   hash table to match rows) is here.
//
//   Matching of table rows to stored rows uses an open-addressing hash
//   table keyed by (ID,IFILE), so the cost is O(NROW), not O(NROW^2).
// =============================================================

static void appendcol_free_all(void) {
  int i;
  SNTABLE_APPENDCOL_DEF *A = &SNTABLE_APPENDCOL ;
  if ( !A->INIT_DONE ) { return; }
  for(i=0; i < A->NFILE_INP;   i++ ) { free(A->INPFILE[i]); }
  for(i=0; i < A->NVAR_SELECT; i++ ) { free(A->VARNAME_SELECT[i]); }
  if ( A->VARNAME_SELECT ) { free(A->VARNAME_SELECT); }
  for(i=0; i < A->NHDR; i++ ) { free(A->HDR_KEY[i]);  free(A->HDR_VAL[i]); }
  memset(A, 0, sizeof(SNTABLE_APPENDCOL_DEF));
  A->INIT_DONE = false;
}

// ----------------------------------------------
void SNTABLE_APPENDCOL_INIT(int OPTMASK, char *VARNAME_ID, 
			    char *INPFILE, char *OUTFILE) {

  // OPTMASK = OPTMASK_APPENDCOL_SUBSET  (1): OUTFILE includes only the rows 
  //                 whose ID is in the list passed to SNTABLE_APPENDCOL_STORE.
  //         = OPTMASK_APPENDCOL_ALLROWS (2): OUTFILE includes every INPFILE row;
  //                 rows with no stored ID get VAL_UNDEF_APPENDCOL (-888) 
  //                 in the appended columns.
  //
  // VARNAME_ID : name of row-identifier column in INPFILE (e.g., CID); also the
  //              name of the stored ID column.
  //
  // INPFILE  : input table (TEXT[.gz] or NPZ); read but never modified.
  //            May be a comma-separated list of files with the same format.
  //            Rows of all files are written, in order, to the one OUTFILE.
  //
  // OUTFILE  : table to create. Has same format as INPFILE.

  SNTABLE_APPENDCOL_DEF *A = &SNTABLE_APPENDCOL ;
  int  ifile, ISNPZ=0, ISTEXT=0 ;
  char *tok, *list ;
  char fnam[] = "SNTABLE_APPENDCOL_INIT" ;

  // -------------- BEGIN --------------

  appendcol_free_all();   // clean up any earlier call that never reached EXEC
  memset(A, 0, sizeof(SNTABLE_APPENDCOL_DEF));

  if ( OPTMASK != OPTMASK_APPENDCOL_SUBSET && OPTMASK != OPTMASK_APPENDCOL_ALLROWS ) {
    sprintf(MSGERR1,"Invalid OPTMASK=%d", OPTMASK);
    sprintf(MSGERR2,"Valid OPTMASK = %d (subset of rows) or %d (all rows)",
	    OPTMASK_APPENDCOL_SUBSET, OPTMASK_APPENDCOL_ALLROWS );
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  if ( strlen(VARNAME_ID) == 0 || strlen(VARNAME_ID) >= MXCHAR_VARNAME ) {
    sprintf(MSGERR1,"Invalid VARNAME_ID = '%.40s'", VARNAME_ID);
    sprintf(MSGERR2,"Must be non-blank and less than %d chars", MXCHAR_VARNAME);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  A->OPTMASK = OPTMASK ;
  sprintf(A->VARNAME_ID, "%s", VARNAME_ID);
  A->ICOL_ID = -9 ;

  // split comma-separated list of input files
  list = (char*) malloc( (strlen(INPFILE)+2) * sizeof(char) );
  sprintf(list, "%s", INPFILE);
  tok = strtok(list, ",");
  while ( tok != NULL ) {
    if ( A->NFILE_INP >= MXFILE_APPENDCOL ) {
      sprintf(MSGERR1,"Too many input files; MXFILE_APPENDCOL=%d", MXFILE_APPENDCOL);
      sprintf(MSGERR2,"INPFILE = %.100s ...", INPFILE);
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
    }
    A->INPFILE[A->NFILE_INP] = (char*) malloc( (strlen(tok)+2) * sizeof(char) );
    sprintf(A->INPFILE[A->NFILE_INP], "%s", tok);
    A->NFILE_INP++ ;
    tok = strtok(NULL, ",");
  }
  free(list);

  if ( A->NFILE_INP == 0 ) {
    sprintf(MSGERR1,"No input file");  sprintf(MSGERR2,"INPFILE = '%s'", INPFILE);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  // all input files must have same format ; output format is the same
  for(ifile=0; ifile < A->NFILE_INP; ifile++ ) {
    if ( ISFILE_NPZ(A->INPFILE[ifile]) ) { ISNPZ++ ; } else { ISTEXT++ ; }
  }
  if ( ISNPZ > 0 && ISTEXT > 0 ) {
    sprintf(MSGERR1,"Cannot mix TEXT and NPZ input tables");
    sprintf(MSGERR2,"INPFILE = %.150s", INPFILE);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }
  A->IFILETYPE = ( ISNPZ > 0 ) ? IFILETYPE_NPZ : IFILETYPE_TEXT ;

  if ( strlen(OUTFILE) >= MXCHAR_FILENAME ) {
    sprintf(MSGERR1,"len(OUTFILE)=%d exceeds bound MXCHAR_FILENAME=%d", 
	    (int)strlen(OUTFILE), MXCHAR_FILENAME);
    sprintf(MSGERR2,"OUTFILE = %.100s ...", OUTFILE);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }
  sprintf(A->OUTFILE, "%s", OUTFILE);

  for(ifile=0; ifile < A->NFILE_INP; ifile++ ) {
    if ( strcmp(A->INPFILE[ifile], A->OUTFILE) == 0 ) {
      sprintf(MSGERR1,"OUTFILE cannot be the same as INPFILE");
      sprintf(MSGERR2,"%s", OUTFILE);
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
    }
  }

  A->INIT_DONE = true ;
  return ;

} // end SNTABLE_APPENDCOL_INIT

// ----------------------------------------------
void SNTABLE_APPENDCOL_SELECT(int NVAR, char **VARNAME_LIST) {

  // Optional: list the INPFILE columns to carry over to OUTFILE, in the 
  // order to write them. Default is all columns of the (first) INPFILE.
  // For multiple INPFILEs, a selected column that is missing from some file
  // is filled with -9 for that file.

  SNTABLE_APPENDCOL_DEF *A = &SNTABLE_APPENDCOL ;
  int i;
  char fnam[] = "SNTABLE_APPENDCOL_SELECT" ;

  if ( !A->INIT_DONE ) {
    sprintf(MSGERR1,"Must call SNTABLE_APPENDCOL_INIT first");  MSGERR2[0] = 0;
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  if ( NVAR <= 0 || NVAR >= MXVAR_TABLE ) {
    sprintf(MSGERR1,"Invalid NVAR=%d", NVAR);
    sprintf(MSGERR2,"Must be 1 to %d", MXVAR_TABLE-1);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  for(i=0; i < A->NVAR_SELECT; i++ ) { free(A->VARNAME_SELECT[i]); }
  if ( A->VARNAME_SELECT ) { free(A->VARNAME_SELECT); }

  A->VARNAME_SELECT = (char**) malloc( NVAR * sizeof(char*) );
  for(i=0; i < NVAR; i++ ) {
    A->VARNAME_SELECT[i] = (char*) malloc( (strlen(VARNAME_LIST[i])+2) * sizeof(char) );
    sprintf(A->VARNAME_SELECT[i], "%s", VARNAME_LIST[i]);
  }
  A->NVAR_SELECT = NVAR ;

  return;
} // end SNTABLE_APPENDCOL_SELECT

// ----------------------------------------------
void SNTABLE_APPENDCOL_HEADER(const char *KEY, const char *VAL) {

  // Add key/value to the header dictionary of OUTFILE.
  // TEXT: written as '# KEY: VAL' ;  NPZ: stored in JSON zip comment.
  // Header info in INPFILE is NOT copied to OUTFILE; only the items passed 
  // here are written. KEY may include a colon, or not.

  SNTABLE_APPENDCOL_DEF *A = &SNTABLE_APPENDCOL ;
  int  j, n, lenkey = strlen(KEY) ;
  char fnam[] = "SNTABLE_APPENDCOL_HEADER" ;

  if ( !A->INIT_DONE ) {
    sprintf(MSGERR1,"Must call SNTABLE_APPENDCOL_INIT first");  MSGERR2[0] = 0;
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  if ( lenkey == 0 ) { return; }

  // strip trailing colon so that the key is stored in a standard way
  char key[200];  snprintf(key, sizeof(key), "%s", KEY);
  n = strlen(key);
  if ( key[n-1] == ':' ) { key[n-1] = 0; }

  // if key already exists, replace its value
  for(j=0; j < A->NHDR; j++ ) {
    if ( strcmp(A->HDR_KEY[j], key) == 0 ) {
      free(A->HDR_VAL[j]);
      A->HDR_VAL[j] = (char*) malloc( (strlen(VAL)+2) * sizeof(char) );
      sprintf(A->HDR_VAL[j], "%s", VAL);
      return;
    }
  }

  if ( A->NHDR >= MXHDR_APPENDCOL ) {
    sprintf(MSGERR1,"Too many header items; MXHDR_APPENDCOL=%d", MXHDR_APPENDCOL);
    sprintf(MSGERR2,"while adding key = %.60s", key);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  j = A->NHDR ;
  A->HDR_KEY[j] = (char*) malloc( (strlen(key)+2) * sizeof(char) );
  A->HDR_VAL[j] = (char*) malloc( (strlen(VAL)+2) * sizeof(char) );
  sprintf(A->HDR_KEY[j], "%s", key);
  sprintf(A->HDR_VAL[j], "%s", VAL);
  A->NHDR++ ;

  return;
} // end SNTABLE_APPENDCOL_HEADER

// ----------------------------------------------
void SNTABLE_APPENDCOL_STORE_IFILE(int NLIST, int *IFILE_LIST) {

  // Optional, for multiple INPFILEs: IFILE_LIST[i] is the index (0,1,2,..) of the
  // input file that stored row 'i' belongs to. Rows are then matched on (ID,IFILE), 
  // which is needed if the same ID appears in more than one input file.

  SNTABLE_APPENDCOL_DEF *A = &SNTABLE_APPENDCOL ;
  int i;
  char fnam[] = "SNTABLE_APPENDCOL_STORE_IFILE" ;

  if ( !A->INIT_DONE ) {
    sprintf(MSGERR1,"Must call SNTABLE_APPENDCOL_INIT first");  MSGERR2[0] = 0;
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  if ( A->NCOL > 0 && NLIST != A->NLIST ) {
    sprintf(MSGERR1,"NLIST=%d, but NLIST=%d for earlier stored columns", NLIST, A->NLIST);
    sprintf(MSGERR2,"All stored arrays must have the same length.");
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }
  A->NLIST = NLIST ;
  A->IFILE_LIST = IFILE_LIST ;

  for(i=0; i < NLIST; i++ ) {
    if ( IFILE_LIST[i] < 0 || IFILE_LIST[i] >= A->NFILE_INP ) {
      sprintf(MSGERR1,"Invalid IFILE_LIST[%d] = %d", i, IFILE_LIST[i]);
      sprintf(MSGERR2,"NFILE_INP = %d", A->NFILE_INP);
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
    }
  }
  return;
} // end SNTABLE_APPENDCOL_STORE_IFILE

// ----------------------------------------------
void SNTABLE_APPENDCOL_STORE_IROW(int NLIST, int *IROW_LIST) {

  // Optional: IROW_LIST[i] is the absolute row index (0-based) of stored row 'i',
  // counting the data rows of all INPFILEs in order (first row of 2nd file has
  // index = number of rows in 1st file). Rows are then matched on this index
  // and not on the ID, which is needed if the same ID can appear more than
  // once (e.g., same CID in different surveys). The ID column must still be stored,
  // but it is not used for matching. Overrides STORE_IFILE.

  SNTABLE_APPENDCOL_DEF *A = &SNTABLE_APPENDCOL ;
  int i;
  char fnam[] = "SNTABLE_APPENDCOL_STORE_IROW" ;

  if ( !A->INIT_DONE ) {
    sprintf(MSGERR1,"Must call SNTABLE_APPENDCOL_INIT first");  MSGERR2[0] = 0;
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  if ( A->NCOL > 0 && NLIST != A->NLIST ) {
    sprintf(MSGERR1,"NLIST=%d, but NLIST=%d for earlier stored columns", NLIST, A->NLIST);
    sprintf(MSGERR2,"All stored arrays must have the same length.");
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }
  A->NLIST = NLIST ;
  A->IROW_LIST = IROW_LIST ;

  for(i=0; i < NLIST; i++ ) {
    if ( IROW_LIST[i] < 0 ) {
      sprintf(MSGERR1,"Invalid IROW_LIST[%d] = %d", i, IROW_LIST[i]);
      MSGERR2[0] = 0 ;
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
    }
  }
  return;
} // end SNTABLE_APPENDCOL_STORE_IROW

// ----------------------------------------------
void SNTABLE_APPENDCOL_STORE(char *VARDEF, int NLIST, void *PTRLIST) {
  SNTABLE_APPENDCOL_STORE_FMT(VARDEF, NULL, NLIST, PTRLIST);
}

void SNTABLE_APPENDCOL_STORE_FMT(char *VARDEF, char *TEXTFMT, 
				 int NLIST, void *PTRLIST) {

  // Store one column to append. 
  //   VARDEF  = 'NAME:X' where X is the cast of PTRLIST array:
  //             D (double), F (float), I (int), S (short), L (long long),
  //             or C*N  (flat char array with N bytes per row).
  //   NLIST   = number of rows (same for every call)
  //   PTRLIST = array with NLIST elements. It is not copied, so it must stay valid
  //             until SNTABLE_APPENDCOL_EXEC.
  //   TEXTFMT = optional printf-format for TEXT output (e.g., '%8.5f'). If NULL,
  //             floats are formatted by formatFloat_TEXT. Ignored for NPZ output.
  //
  // The column with name VARNAME_ID is the row identifier used for matching.
  // A column whose name matches a column of the input table replaces that column
  // in place (e.g., to override a value); other columns are appended at the end.

  SNTABLE_APPENDCOL_DEF *A = &SNTABLE_APPENDCOL ;
  SNTABLE_ADDCOL_VARDEF  VARDEF_PARSED ;
  int  icol, ICAST, ISIZE ;
  char *VARNAME ;
  char fnam[] = "SNTABLE_APPENDCOL_STORE" ;

  // ------------- BEGIN ------------

  if ( !A->INIT_DONE ) {
    sprintf(MSGERR1,"Must call SNTABLE_APPENDCOL_INIT first");  
    sprintf(MSGERR2,"before storing '%.60s'", VARDEF);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  parse_ADDCOL_VARLIST(VARDEF, &VARDEF_PARSED);
  if ( VARDEF_PARSED.NVAR != 1 ) {
    sprintf(MSGERR1,"Expected 1 variable per STORE call, but found %d", VARDEF_PARSED.NVAR);
    sprintf(MSGERR2,"VARDEF = '%.100s'", VARDEF);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  VARNAME = VARDEF_PARSED.VARNAME[0] ;
  ICAST   = VARDEF_PARSED.ICAST[0] ;
  ISIZE   = VARDEF_PARSED.ISIZE[0] ;
  if ( ICAST == ICAST_C && ISIZE <= 0 ) { ISIZE = MXCHAR_CCID ; }

  if ( A->NCOL >= MXCOL_APPENDCOL ) {
    sprintf(MSGERR1,"Too many columns; MXCOL_APPENDCOL = %d", MXCOL_APPENDCOL);
    sprintf(MSGERR2,"while storing '%s'", VARNAME);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  if ( A->NCOL > 0 || A->IFILE_LIST != NULL || A->IROW_LIST != NULL ) {
    if ( NLIST != A->NLIST ) {
      sprintf(MSGERR1,"NLIST=%d for '%s', but NLIST=%d for earlier stored arrays", 
	      NLIST, VARNAME, A->NLIST);
      sprintf(MSGERR2,"All stored arrays must have the same length.");
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
    }
  }
  if ( NLIST < 0 ) {
    sprintf(MSGERR1,"Invalid NLIST=%d for '%s'", NLIST, VARNAME);  MSGERR2[0] = 0;
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }
  if ( NLIST > 0 && PTRLIST == NULL ) {
    sprintf(MSGERR1,"NULL pointer for '%s'", VARNAME);  MSGERR2[0] = 0;
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  for(icol=0; icol < A->NCOL; icol++ ) {
    if ( strcmp(A->VARNAME[icol], VARNAME) == 0 ) {
      sprintf(MSGERR1,"Column '%s' is already stored.", VARNAME);  MSGERR2[0] = 0;
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
    }
  }

  icol = A->NCOL ;
  A->NLIST = NLIST ;
  sprintf(A->VARNAME[icol], "%s", VARNAME);
  A->ICAST[icol]  = ICAST ;
  A->ISIZE[icol]  = ISIZE ;
  A->PTR[icol]    = PTRLIST ;
  A->TEXTFMT[icol][0] = 0 ;
  if ( TEXTFMT != NULL && strlen(TEXTFMT) > 0 ) {
    if ( strlen(TEXTFMT) >= sizeof(A->TEXTFMT[icol]) || strchr(TEXTFMT,'%') == NULL ) {
      sprintf(MSGERR1,"Invalid TEXTFMT = '%.30s' for '%s'", TEXTFMT, VARNAME);
      sprintf(MSGERR2,"Must be a printf format such as %%8.5f");
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
    }
    sprintf(A->TEXTFMT[icol], "%s", TEXTFMT);
  }

  // check if this is the ID column (allow CID <-> CCID)
  bool IS_ID = ( strcasecmp(VARNAME, A->VARNAME_ID) == 0 ) ;
  if ( !IS_ID ) {
    bool v1 = ( strcmp(VARNAME,"CID")==0 || strcmp(VARNAME,"CCID")==0 ) ;
    bool v2 = ( strcmp(A->VARNAME_ID,"CID")==0 || strcmp(A->VARNAME_ID,"CCID")==0 ) ;
    IS_ID   = ( v1 && v2 ) ;
  }
  if ( IS_ID ) { A->ICOL_ID = icol ; }

  A->NCOL++ ;
  return ;

} // end SNTABLE_APPENDCOL_STORE_FMT

// ----------------------------------------------
int appendcol_check_stored(char *fnam) {

  // verify that stored info is usable; return number of stored rows

  SNTABLE_APPENDCOL_DEF *A = &SNTABLE_APPENDCOL ;
  
  if ( A->ICOL_ID < 0 ) {
    sprintf(MSGERR1,"ID column '%.*s' was never stored.", 40, A->VARNAME_ID);
    sprintf(MSGERR2,"Call SNTABLE_APPENDCOL_STORE('%.*s:C*N', NLIST, ID_LIST)", 40, A->VARNAME_ID);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  if ( A->NFILE_INP > 1 && A->IFILE_LIST == NULL && A->IROW_LIST == NULL ) {
    // not an error, but make sure the user knows about the IFILE option
    printf("\n  %s: NFILE_INP=%d and SNTABLE_APPENDCOL_STORE_IFILE was not called;\n"
	   "    IDs must be unique among the input files. \n", fnam, A->NFILE_INP);
    fflush(stdout);
  }

  return A->NLIST ;
}  // end appendcol_check_stored

// ----------------------------------------------
void appendcol_get_idstring(int ICAST, void *ptr, int isize, int irow, char *ID) {

  // return ID string for row irow of the stored ID column.
  // ID must have at least 40 bytes

  char fnam[] = "appendcol_get_idstring" ;

  if ( ICAST == ICAST_C ) {
    char *c = (char*)ptr + (size_t)irow*isize ;
    int  n  = (int)strnlen(c, isize); 
    if ( n > 39 ) { n = 39; }
    memcpy(ID, c, n);  ID[n] = 0 ;
  }
  else if ( ICAST == ICAST_I ) { sprintf(ID,"%d",   ((int*)ptr)[irow] ); }
  else if ( ICAST == ICAST_S ) { sprintf(ID,"%d",   (int)((short int*)ptr)[irow] ); }
  else if ( ICAST == ICAST_L ) { sprintf(ID,"%lld", ((long long int*)ptr)[irow] ); }
  else {
    sprintf(MSGERR1,"ID column must be integer or string, but ICAST=%d", ICAST);
    sprintf(MSGERR2,"Cannot use float for row identifier.");
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }
} // end appendcol_get_idstring

// ----------------------------------------------
static unsigned long long appendcol_hashkey(const char *ID, int len, int IFILE) {
  // FNV-1a hash of ID string, mixed with IFILE
  unsigned long long h = 1469598103934665603ULL ;
  int i;
  for(i=0; i < len; i++ ) { h ^= (unsigned char)ID[i];  h *= 1099511628211ULL; }
  h ^= (unsigned long long)(IFILE+1) ;  h *= 1099511628211ULL ;
  h ^= (h >> 29);
  return h;
}

void appendcol_hash_init(APPENDCOL_HASH_DEF *H) {

  // Build hash table for the stored rows. Memory is 4 bytes per slot, 
  // with 2-4 slots per row, plus a flat copy of the IDs if they are not strings.

  SNTABLE_APPENDCOL_DEF *A = &SNTABLE_APPENDCOL ;
  int  NLIST = A->NLIST, ICOL = A->ICOL_ID ;
  int  i, k, ICAST = A->ICAST[ICOL], ISIZE = A->ISIZE[ICOL];
  size_t NSLOT=16;
  char ID[40], *ID_STORED ;
  char fnam[] = "appendcol_hash_init" ;

  // ---------- BEGIN ---------

  while ( NSLOT < 2*(size_t)NLIST ) { NSLOT *= 2; }
  H->NSLOT = (int)NSLOT ;
  H->ISLOT = (int*) malloc( NSLOT * sizeof(int) );
  for(k=0; k < (int)NSLOT; k++ ) { H->ISLOT[k] = -1; }
  H->IFILE_LIST = A->IFILE_LIST ;
  H->IROWMAP = NULL ;  H->NROWMAP = 0 ;

  if ( A->IROW_LIST != NULL ) {
    // match on absolute row index: ID is not used, so duplicate IDs are allowed.
    int MAXROW = -1 ;
    for(i=0; i < NLIST; i++ ) { if ( A->IROW_LIST[i] > MAXROW ) { MAXROW = A->IROW_LIST[i]; } }
    H->NROWMAP = MAXROW + 1 ;
    H->IROWMAP = (int*) malloc( ((size_t)H->NROWMAP+1) * sizeof(int) );
    for(k=0; k < H->NROWMAP; k++ ) { H->IROWMAP[k] = -1; }
    for(i=0; i < NLIST; i++ ) {
      k = A->IROW_LIST[i] ;
      if ( H->IROWMAP[k] >= 0 ) {
	print_preAbort_banner(fnam);
	sprintf(MSGERR1,"Duplicate row index %d in stored list (rows %d and %d)", k, H->IROWMAP[k], i);
	sprintf(MSGERR2,"Stored row indices must be unique.");
	errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
      }
      H->IROWMAP[k] = i ;
    }
    H->ISLOT[0] = -1 ;  H->IDLIST = NULL ;  H->OWN_IDLIST = 0 ;
    return ;
  }

  if ( ICAST == ICAST_C ) {
    H->IDLIST = (char*)A->PTR[ICOL];  H->ISIZE = ISIZE;  H->OWN_IDLIST = 0;
  }
  else {
    // convert integer IDs to flat string array
    H->ISIZE = 24;  H->OWN_IDLIST = 1;
    H->IDLIST = (char*) malloc( ((size_t)NLIST+1) * H->ISIZE );
    for(i=0; i < NLIST; i++ ) {
      appendcol_get_idstring(ICAST, A->PTR[ICOL], ISIZE, i, ID);
      memset(H->IDLIST + (size_t)i*H->ISIZE, 0, H->ISIZE);
      strcpy(H->IDLIST + (size_t)i*H->ISIZE, ID);
    }
  }

  for(i=0; i < NLIST; i++ ) {
    ID_STORED = H->IDLIST + (size_t)i*H->ISIZE ;
    int len   = (int)strnlen(ID_STORED, H->ISIZE);
    int ifile = ( H->IFILE_LIST ) ? H->IFILE_LIST[i] : 0 ;
    k = (int)( appendcol_hashkey(ID_STORED, len, ifile) & (NSLOT-1) );
    while ( H->ISLOT[k] >= 0 ) {
      int j = H->ISLOT[k];
      char *ID_J = H->IDLIST + (size_t)j*H->ISIZE ;
      int  lenj  = (int)strnlen(ID_J, H->ISIZE);
      int  ifj   = ( H->IFILE_LIST ) ? H->IFILE_LIST[j] : 0 ;
      if ( len == lenj && ifile == ifj && memcmp(ID_STORED, ID_J, len) == 0 ) {
	print_preAbort_banner(fnam);
	snprintf(MSGERR1,sizeof(MSGERR1),
		 "Duplicate %.60s = '%.*s' in stored list (rows %d and %d, IFILE=%d)", 
		 A->VARNAME_ID, (len>60)?60:len, ID_STORED, j, i, ifile);  // Nov 2026: avoid overflow
	sprintf(MSGERR2,"Stored IDs must be unique; for multiple input files call "
		"SNTABLE_APPENDCOL_STORE_IFILE");
	errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
      }
      k = (k+1) & (int)(NSLOT-1) ;
    }
    H->ISLOT[k] = i ;
  }

  return;
} // end appendcol_hash_init

int appendcol_hash_find(APPENDCOL_HASH_DEF *H, char *ID, int IFILE, int IROW_ABS) {

  // return index of stored row matching (ID,IFILE), or -1 if there is no match.
  // If stored rows were defined with STORE_IROW, match on IROW_ABS only
  // (absolute row index of the input table row) and ignore ID and IFILE.

  if ( H->IROWMAP ) {
    return ( IROW_ABS >= 0 && IROW_ABS < H->NROWMAP ) ? H->IROWMAP[IROW_ABS] : -1 ;
  }

  int len   = (int)strlen(ID);
  int ifile = ( H->IFILE_LIST ) ? IFILE : 0 ;
  unsigned int mask = (unsigned int)H->NSLOT - 1 ;
  unsigned int k    = (unsigned int)( appendcol_hashkey(ID, len, ifile) & mask );

  while ( H->ISLOT[k] >= 0 ) {
    int   j    = H->ISLOT[k];
    char *ID_J = H->IDLIST + (size_t)j*H->ISIZE ;
    if ( (int)strnlen(ID_J, H->ISIZE) == len && memcmp(ID, ID_J, len) == 0 ) {
      int ifj = ( H->IFILE_LIST ) ? H->IFILE_LIST[j] : 0 ;
      if ( ifj == ifile ) { return j; }
    }
    k = (k+1) & mask ;
  }
  return -1;
} // end appendcol_hash_find

void appendcol_hash_free(APPENDCOL_HASH_DEF *H) {
  if ( H->ISLOT ) { free(H->ISLOT);  H->ISLOT = NULL; }
  if ( H->IROWMAP ) { free(H->IROWMAP);  H->IROWMAP = NULL; }
  if ( H->OWN_IDLIST && H->IDLIST ) { free(H->IDLIST); }
  H->IDLIST = NULL ;
}

// ----------------------------------------------
void appendcol_replaced_index(int NVAR, char **VARNAME_LIST, 
			      int *ICOL_REPLACE, int *IS_APPENDED) {

  // Define output-column layout for a list of NVAR carried-over input columns.
  // Output:
  //   ICOL_REPLACE[ivar] = index of stored column that replaces carried-over 
  //                        column ivar, or -1 if there is no replacement.
  //   IS_APPENDED[icol]  = 1 if stored column icol is added at the end of table;
  //                        0 if it is the ID column or replaces an existing column.

  SNTABLE_APPENDCOL_DEF *A = &SNTABLE_APPENDCOL ;
  int ivar, icol ;

  for(icol=0; icol < A->NCOL; icol++ ) { IS_APPENDED[icol] = (icol != A->ICOL_ID) ; }

  for(ivar=0; ivar < NVAR; ivar++ ) {
    ICOL_REPLACE[ivar] = -1 ;
    for(icol=0; icol < A->NCOL; icol++ ) {
      if ( icol == A->ICOL_ID ) { continue; }
      if ( strcmp(VARNAME_LIST[ivar], A->VARNAME[icol]) == 0 ) {
	ICOL_REPLACE[ivar]  = icol ;
	IS_APPENDED[icol]   = 0 ;
	break ;
      }
    }
  }
} // end appendcol_replaced_index

// ----------------------------------------------
void appendcol_print_stats(int NROW_INP, int NROW_OUT, int NMATCH, int NLIST_UNMATCHED) {

  SNTABLE_APPENDCOL_DEF *A = &SNTABLE_APPENDCOL ;
  printf("\n APPENDCOL: wrote %d of %d table rows to %s\n", NROW_OUT, NROW_INP, A->OUTFILE);
  printf("            %d rows matched to %d stored rows; %d stored rows not found in table.\n",
	 NMATCH, A->NLIST, NLIST_UNMATCHED );
  fflush(stdout);

  if ( NLIST_UNMATCHED > 0 ) {
    printf(" WARNING: %d stored %s values not found in input table(s) %.100s\n", 
	   NLIST_UNMATCHED, A->VARNAME_ID, A->INPFILE[0] );
    fflush(stdout);
  }
}

// ----------------------------------------------
void SNTABLE_APPENDCOL_EXEC(void) {

  // Create OUTFILE: all columns of INPFILE (or those passed to SNTABLE_APPENDCOL_SELECT), 
  // with stored columns appended (or replacing existing columns of the same name),
  // for the rows selected by OPTMASK. Header contains only the 
  // SNTABLE_APPENDCOL_HEADER items.

  SNTABLE_APPENDCOL_DEF *A = &SNTABLE_APPENDCOL ;
  char fnam[] = "SNTABLE_APPENDCOL_EXEC" ;

  if ( !A->INIT_DONE ) {
    sprintf(MSGERR1,"Must call SNTABLE_APPENDCOL_INIT first");  MSGERR2[0] = 0;
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  printf("\n %s: create %s (%d stored rows, %d columns, %d input file(s))\n", 
	 fnam, A->OUTFILE, A->NLIST, A->NCOL, A->NFILE_INP);
  fflush(stdout);

  if ( A->IFILETYPE == IFILETYPE_NPZ ) 
    { SNTABLE_APPENDCOL_EXEC_NPZ(); }
  else 
    { SNTABLE_APPENDCOL_EXEC_TEXT(); }

  appendcol_free_all();
  return;

} // end SNTABLE_APPENDCOL_EXEC

