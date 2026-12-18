// **********************************************
// Created Feb 23 2013 by R. Kessler  
//
// functions to write and read ascii tables.
//
// - - - - - - - - - - - 
// HISTORY  
//
// Apr 17 2019: in SNTABLE_NEVT_TEXT, rewind -> snana_rewind.
//
// Aug 25 2019: MXCHAR_LINE -> 2500 (was 2000)
//
// Oct 30 2019: begin adding optional ERRCALC column, but got
//    stuck passing flag to INIT_TEXTFILES. Also realized that
//    for fluxError maps we need more variables (PSF,SKY ..)
//    so better to use EPOCH table from ROOT or HBOOK file.
//    Bottom line is no change.
//
// Dec 19 2019: for sims, write SIM_FLUXCAL column to LCPLOT file.
//
// Jun 03 2020: if MARZ option is set, remove [z=xxx] from CCID
//              in TEXT SPECPLOT table.
//
// Jan 4 2021: MXCHAR_LINE -> 3200 (was 2500)
// Sep 07 2021: abort if found too few variables (SNTABLE_READ_EXEC_TEXT)
// Jan 07 2025: MXCHAR_LINE -> 4000 (was 3200)
//
// Jun 25 2026: FILEPREFIX_TEXT[100] -> FILEPREFIX_TEXT[MXPATHLEN]
//              and abort if len(PREFIX) > MXPATHLEN
//              [found by code crash using -D_FORTIFY_SOURCE compilation flag]
//
// **********************************************

char FILEPREFIX_TEXT[MXPATHLEN];

#define MXTABLE_TEXT 10 
#define MXVAR_TEXT   MXVAR_TABLE
#define MXCHAR_LINE  4000 

#define OPT_FORMAT_KEY   1
#define WIDTH_KEY_SECTION  6   // width of key (with colon) for items in header sections
#define OPT_FORMAT_CSV   2
#define OPT_FORMAT_COL   3
#define OPT_FORMAT_NONE  4  // no ascii output

#define SUFFIX_TEXT           "TEXT"   
#define SUFFIX_LCPLOT_TEXT    "LCPLOT.TEXT" 
#define SUFFIX_LCPHOT_TEXT    "LCPHOT.TEXT"    // Feb 8 2026: altername name for LCPLOT table
#define TEXTMODE_rt           "rt"
#define TEXTMODE_wt           "wt"

#define MSKOPT_PARSE_WORDS_STRING 2 // must match same param in sntools.h
#define MSKOPT_PARSE_WORDS_IGNORECOMMA 4 

FILE *PTRFILE_TEXT ;                   // generic ascii file pointer
char FILENAME_TEXT[MXCHAR_FILENAME];   // name of opened text file
int  GZIPFLAG_TEXT;                    // gzipped or not


// structure for writing table.
struct TABLEINFO_TEXT {
  FILE  *FP[MXTABLE_TEXT] ;
  char   FILENAME[MXTABLE_TEXT][MXCHAR_FILENAME] ;
  char   FORMAT[MXTABLE_TEXT][12] ;
  int    OPT_FORMAT[MXTABLE_TEXT] ;

  int    NVAR[MXTABLE_TEXT];
  char  *VARLIST[MXTABLE_TEXT];
  char **VARNAME[MXTABLE_TEXT];

  int    NFILL[MXTABLE_TEXT] ; // number of SNTABLE_FILL_TEXT calls.

  int        *ICAST[MXTABLE_TEXT] ;
  double    **ptr_D[MXTABLE_TEXT] ;
  float     **ptr_F[MXTABLE_TEXT] ;
  int       **ptr_I[MXTABLE_TEXT] ;
  short int **ptr_S[MXTABLE_TEXT] ;
  long long int  **ptr_L[MXTABLE_TEXT] ;
  char   **ptr_C[MXTABLE_TEXT] ;

} TABLEINFO_TEXT ;


// -----------------------------

#ifdef __cplusplus
extern"C" {          
#endif

  void INIT_TEXTFILES(char *PREFIX) ;  // analog of OPEN_ROOTFILE[HFILE]

  void SNTABLE_CREATE_TEXT(int IDTABLE, char *TBNAME, char *PGNAME, char *TEXT_FORMAT );
  void sntable_create_text__(int *IDTABLE, char *TBNAME, char *PGNAME, char *TEXT_FORMAT);

  void SNTABLE_ADDCOL_TEXT(int IDTABLE, void *PTRVAR, 
			   SNTABLE_ADDCOL_VARDEF *ADDCOL_VARDEF) ;

  void SNTABLE_WRITE_HEADER_TEXT(int ITAB) ;

  void SNTABLE_FILL_TEXT(int IDTABLE);

  int  get_ITABLE_SPARSE(int IDTABLE, char *FUNNAM, int OPT_ABORT );

  void formatFloat_TEXT(char *VARNAME, double VAL, char *CVAL); // return CVAL

  void OPEN_TEXTFILE(char *FILENAME, char *mode) ;
  void CLOSE_TEXTFILE(void);
  void update_header_text(int IDTABLE);  // Dec 2026

  void get_sepchar(int OPT_FORMAT, char *comment, char *sep) ;
  int  get_OPT_FORMAT(char *FORMAT, char *comment) ;

  void set_FILENAME_OVERRIDE_TEXT(int IDTABLE, char *fileName);
  void set_filename_override_text__(int *IDTABLE, char *fileName);

  int  SNTABLE_NEVT_TEXT(char *FILENAME);
  int  SNTABLE_NEVT_APPROX_TEXT(char *FILENAME, int NVAR);
  void SNTABLE_VARNAMES_TEXT(char *FILENAME, char *VARNAMES);

  int  SNTABLE_READPREP_TEXT(void);
  int  SNTABLE_READ_EXEC_TEXT(int OPTMASK);
  void SNTABLE_CLOSE_TEXT(void) ;

  int validRowKey_TEXT(char *string) ;

  void  store_read_comment_TEXT(char *comment);

  // misc. sntools functions
  void  readint(FILE *fp, int nint, int *list) ;
  void  readchar(FILE *fp, char *clist) ;
  FILE *open_TEXTgz(char *FILENAME, const char *mode, int OPTMASK_NOFILE,
		    int *GZIPFLAG, char *callFun);
  int   store_PARSE_WORDS(int OPT, char *FILENAME, char *callFun );
  void  get_PARSE_WORD(int langFlag, int iwd, char *word, char *callFun );
  void  trim_blank_spaces(char *string);
  void  debugexit(char *string);
  FILE *snana_rewind(FILE *fp, char *FILENAME, int GZIPFLAG);
  void  snana_close(FILE *fp, char *FILENAME, int GZIPFLAG);

#ifdef __cplusplus
}
#endif


// =============================================
//
//   BEGIN FUNCTIONS 
//
// =============================================


void INIT_TEXTFILES(char *PREFIX) {

  // May 2014
  // store prefix, and misc inits.
  // Cannot open table file(s) here because we don't know
  // which one(s). Table File(s) opened at SNTABLE_CREATE stage.

  int LEN_PREFIX = strlen(PREFIX);
  char fnam[] = "INIT_TEXTFILES" ;

  // -------------- BEGIN ----------------


  if ( LEN_PREFIX >= MXPATHLEN ) {
    print_preAbort_banner(fnam);
    printf("  PREFIX = '%s' \n", PREFIX);
    sprintf(MSGERR1, "LEN(PREFIX) = %d", LEN_PREFIX);
    sprintf(MSGERR2, "Cannot copy to FILEPREFIX_TEXT");
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  sprintf(FILEPREFIX_TEXT, "%s", PREFIX);

} // end of INIT_TEXTFILES


// ============================================
void SNTABLE_CREATE_TEXT(int IDTABLE, char *TBNAME, char *PGNAME, char *TEXT_FORMAT) {

  // open file and store pointer to file.
  // File name is [PREFIX].[NAME].TEXT.
  // Store TEXT_FORMAT to be used when writing.
  //
  // Jun 10 2026: add PGNAME arg for program name to be written into table header.
  //

  int  ITAB, ivar, OPT_FORMAT, GZIPFLAG ;
  char FILENAME[2*MXCHAR_FILENAME], comment[100];
  char fnam[] = "SNTABLE_CREATE_TEXT" ;

  // --------- BEGIN ---------


  ITAB = get_ITABLE_SPARSE(IDTABLE, fnam, 0 ); // sparse index

  printf("  %s: init %s TEXT-table in %s format. \n", 
	 fnam, TBNAME, TEXT_FORMAT); fflush(stdout);
  fflush(stdout);

  // construct file name from stored prefix and table name.
  if ( strchr(FILEPREFIX_TEXT,'.') == NULL ) {   
    // no dot --> add on table and suffix to file name
    sprintf(FILENAME, "%s.%s.%s", FILEPREFIX_TEXT, TBNAME, SUFFIX_TEXT);
  }
  else {
    // if there is a dot in the prefix, assume it's the full filename
    sprintf(FILENAME, "%s", FILEPREFIX_TEXT);
  }


  // store other info
  TABLEINFO_TEXT.NFILL[ITAB]   = 0 ;
  sprintf(TABLEINFO_TEXT.FILENAME[ITAB], "%s", FILENAME);
  sprintf(TABLEINFO_TEXT.FORMAT[ITAB],   "%s", TEXT_FORMAT);  

  sprintf(comment,"Called from %s with IDTABLE=%d (%s)", 
	  fnam, IDTABLE, TBNAME);
  OPT_FORMAT = get_OPT_FORMAT(TEXT_FORMAT,comment);
  TABLEINFO_TEXT.OPT_FORMAT[ITAB] = OPT_FORMAT ; 

  // if format = 'none', return here after defining this text-table
  // so that it can be skipped in the ADDCOL and FILL functions.
  if ( OPT_FORMAT == OPT_FORMAT_NONE ) { return ; }

  // init NVAR and VARNAMES list
  TABLEINFO_TEXT.NVAR[ITAB] = 0 ;

  // - - - - - - - - - - - -
  // open text file  
  TABLEINFO_TEXT.FP[ITAB] = open_TEXTgz(FILENAME,TEXTMODE_wt, 0, &GZIPFLAG, fnam) ;
  if ( !TABLEINFO_TEXT.FP[ITAB] ) {
    sprintf(MSGERR1, "Could not open TEXT FILE = ");
    sprintf(MSGERR2, "%.*s", MXCHAR_MSGERR, FILENAME);    
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }


  TABLEINFO_TEXT.VARLIST[ITAB] = (char*)malloc( MXCHAR_LINE*sizeof(char));
  TABLEINFO_TEXT.VARLIST[ITAB][0] = 0 ;

  TABLEINFO_TEXT.VARNAME[ITAB] = (char**)malloc(MXVAR_TABLE * sizeof(char*));
  for(ivar=0; ivar < MXVAR_TABLE; ivar++ ) {
    TABLEINFO_TEXT.VARNAME[ITAB][ivar] = (char*)malloc(40 * sizeof(char));
  }


  // allocate memory for pointers
  int MX = MXVAR_TABLE ;
  TABLEINFO_TEXT.ICAST[ITAB] = (int*)     malloc ( MX * sizeof(int )    );  
  TABLEINFO_TEXT.ptr_I[ITAB] = (int**)    malloc ( MX * sizeof(int*)    );
  TABLEINFO_TEXT.ptr_S[ITAB] = (short int**) malloc ( MX * sizeof(short int*)    );
  TABLEINFO_TEXT.ptr_L[ITAB] = (long long int**) malloc( MX*sizeof(long long int*) );
  TABLEINFO_TEXT.ptr_F[ITAB] = (float**)  malloc ( MX * sizeof(float*)  );
  TABLEINFO_TEXT.ptr_D[ITAB] = (double**) malloc ( MX * sizeof(double*) );  
  TABLEINFO_TEXT.ptr_C[ITAB] = (char**)   malloc ( MX * sizeof(char*)   );


  int IVAR;
  for(IVAR=0; IVAR < MXVAR_TABLE; IVAR++ )
    { TABLEINFO_TEXT.ICAST[ITAB][IVAR] = -9 ; }


  return ;
} // end of SNTABLE_CREATE_TEXT

void sntable_create_text__(int *IDTABLE, char *TBNAME, char *PGNAME, char *TEXT_FORMAT) {
  SNTABLE_CREATE_TEXT(*IDTABLE, TBNAME, PGNAME, TEXT_FORMAT);
}


// =============================================
void SNTABLE_ADDCOL_TEXT(int IDTABLE, void *PTRVAR, 
			 SNTABLE_ADDCOL_VARDEF *ADDCOL_VARDEF) {

  // store column info name and pointer.
  // Note that only a subset of all variables is kept;
  // The HBOOK & ROOT tables keep everything.
  //
  // Apr 12 2019: abort of VARLIST > MXCHAR_LINE

  int  IVAR, ivar, ITAB, ICAST, LENV ;
  char VARNAME[MXCHAR_VARNAME], *varList, *TBNAME ;
  char fnam[] = "SNTABLE_ADDCOL_TEXT" ;

  // ------------- BEGIN --------------


  // find sparse index ITAB for this IDTABLE

  ITAB = get_ITABLE_SPARSE(IDTABLE, fnam, 0 );
  TBNAME = SNTABLE_CREATE_INFO.TBNAME[ITAB];

  if ( ITAB < 0 ) {
    print_preAbort_banner(fnam);
    printf("   VARLIST_ORIG = '%s' \n", ADDCOL_VARDEF->VARLIST_ORIG);
    printf("   NVAR = %d \n", ADDCOL_VARDEF->NVAR );
    sprintf(MSGERR1, "Could not find text table with ");
    sprintf(MSGERR2, "IDTABLE = %d  TBNAME=%s",   IDTABLE, TBNAME ); 
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);    
  }


  int OPT_FORMAT =   TABLEINFO_TEXT.OPT_FORMAT[ITAB] ;
  if ( OPT_FORMAT == OPT_FORMAT_NONE ) { return ; }

  for(ivar=0 ; ivar < ADDCOL_VARDEF->NVAR; ivar++ ) {

    TABLEINFO_TEXT.NVAR[ITAB]++ ;
    IVAR =  TABLEINFO_TEXT.NVAR[ITAB] - 1 ; // global counter
    if ( IVAR >= MXVAR_TEXT ) { continue ; }

    // construct VARNAMES list for header
    sprintf(VARNAME, "%s", ADDCOL_VARDEF->VARNAME[ivar] );    

    // replace CCID -> CID in text file
    if ( strcmp(VARNAME,"CCID") == 0 )  { sprintf(VARNAME,"CID") ; }

    varList = TABLEINFO_TEXT.VARLIST[ITAB] ;

    // check varlist bound
    LENV = strlen(varList) + strlen(VARNAME) + 1 ;
    if ( LENV >= MXCHAR_LINE ) {
      print_preAbort_banner(fnam);
      printf(" varList = '%s' \n", varList);
      printf(" VARNAME to add: '%s' \n", VARNAME);
      sprintf(MSGERR1, "len(VARLIST)=%d exceeds bound of %d",
	      LENV, MXCHAR_LINE );
      sprintf(MSGERR2, "after adding VARNAME='%s'", VARNAME );
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);    
    }
   
    strcat(varList," "); strcat(varList,VARNAME);
    sprintf(TABLEINFO_TEXT.VARNAME[ITAB][IVAR],"%s", VARNAME);

    // store pointer based on cast.

    ICAST = ADDCOL_VARDEF->ICAST[ivar] ;
    TABLEINFO_TEXT.ICAST[ITAB][IVAR] = ICAST ;    

    if ( ICAST == ICAST_D ) 
      { TABLEINFO_TEXT.ptr_D[ITAB][IVAR] = (double*)PTRVAR + ivar ; }
    else if ( ICAST == ICAST_F ) 
      { TABLEINFO_TEXT.ptr_F[ITAB][IVAR] = (float*)PTRVAR + ivar ; }
    else if ( ICAST == ICAST_I ) 
      { TABLEINFO_TEXT.ptr_I[ITAB][IVAR] = (int*)PTRVAR + ivar ; }    
    else if ( ICAST == ICAST_S ) 
      { TABLEINFO_TEXT.ptr_S[ITAB][IVAR] = (short int*)PTRVAR + ivar ; }    
    else if ( ICAST == ICAST_L ) 
      { TABLEINFO_TEXT.ptr_L[ITAB][IVAR] = (long long int*)PTRVAR+ivar;}    
    else if ( ICAST == ICAST_C )
      { TABLEINFO_TEXT.ptr_C[ITAB][IVAR] = (char*)PTRVAR ; }
    
  } // end of ivar


} // end of SNTABLE_ADDCOL_TEXT


// ==================================================
void formatFloat_TEXT(char *VARNAME, double VAL, char *VALSTRING) {

  // return VALSTRING formatted according to the input value VAL
  // Nov 2026: fix format for TOBS, TREST, and *FLUX*

  char c1[4];
  long long int IVAL8 ;
  double ABSVAL = fabs(VAL) ;

  // -------------- BEGIN ------------

  sprintf(c1, "%c", VARNAME[0]); // 1st char
  IVAL8 = (long long int)VAL ;

  /* xxxx
  if ( strstr(VARNAME,"HOST") != NULL ) {
    printf(" xxx VAL=%le  IVAL8=%lld  diff = %le \n",
	   VAL, IVAL8, ((double)IVAL8-VAL) );
  }
  xxxxx */

  if ( strstr(VARNAME,"MJD") != NULL ) {
    sprintf(VALSTRING, "%.4f", VAL); // some kind of MJD
  }

  else if ( strstr(VARNAME,"RA") != NULL && ABSVAL<400 ) {
    sprintf(VALSTRING, "%.6f", VAL);    
  }
  else if ( strstr(VARNAME,"DEC") != NULL && ABSVAL<400 ) {
    sprintf(VALSTRING, "%.6f", VAL);    
  }
  else if ( strcmp(c1,"z") == 0 ) {
    // probably a redshift
    sprintf(VALSTRING, "%.5f", VAL);    
  }

  else if ( strcmp(VARNAME,"TOBS") == 0  || strcmp(VARNAME,"TREST") == 0  ) {
    sprintf(VALSTRING, "%7.2f", VAL);  
  }

  else if ( strstr(VARNAME,"FLUX") != NULL ) {
    sprintf(VALSTRING, "%11.4le", VAL);
  }

  else if ( strstr(VARNAME,"CHI2") != NULL ) {
    sprintf(VALSTRING, "%6.2f", VAL);
  }

  else if ( (VAL - IVAL8) == 0.0 ) {
    // it's really an integer
    sprintf(VALSTRING, "%lld", IVAL8);  
  }
  else if ( fabs(VAL) > 1.0E10 ) {
    sprintf(VALSTRING, "%.4le", VAL);  // Aug 2019
  }
  else if ( fabs(VAL) > 0.1 ) {
    sprintf(VALSTRING, "%.5f", VAL);  // .4f -> .5f Nov 10 2018
  }
  else {
    // small number -> expon.
    sprintf(VALSTRING, "%.5e", VAL);    
  }

  
  /*
  printf(" xxx '%s' = %f --> '%s' \n",	 VARNAME, VAL, VALSTRING);
  fflush(stdout); // xxxxxx
  */

  return ;

} // end of formatFloat_TEXT

// ==================================================
void SNTABLE_FILL_TEXT(int IDTABLE) {

  // write ROW to text file for this IDTABLE.
  // On NFILL=0, also write header info based on format.
  //
  // Jul 17 2016: write first 20 chars of ptr_C into CVAL
  //              to avoid crazy-long strings.
  //
  // Jun 24 2017: ROW[1000] -> ROW[2000]

  int ITAB, NFILL, NVAR, IVAR, ICAST, OPT_FORMAT ;

  FILE *FP ;
  char ROW[MXCHAR_LINE], CVAL[80], *FORMAT, *VARNAME, sep[4], comment[200] ;
  char fnam[] = "SNTABLE_FILL_TEXT" ;

  // ------------- BEGIN ------------

  // --------------------------------------------
  // find sparse index ITAB for this IDTABLE; abort if no table
  ITAB   = get_ITABLE_SPARSE(IDTABLE, fnam, 1 );
  
  FP         = TABLEINFO_TEXT.FP[ITAB]  ;
  NFILL      = TABLEINFO_TEXT.NFILL[ITAB];
  OPT_FORMAT = TABLEINFO_TEXT.OPT_FORMAT[ITAB];
  FORMAT     = TABLEINFO_TEXT.FORMAT[ITAB];

  if ( OPT_FORMAT == OPT_FORMAT_NONE ) { return ; }

  // write header on first FILL since this is the only way
  // to know that all columns are defined.
  if ( NFILL == 0 ) { SNTABLE_WRITE_HEADER_TEXT(ITAB) ; }
    
  ROW[0] = 0 ;
  CVAL[0] = 0 ;

  sprintf(comment,"called by %s for IDTABLE=%d and FORMAT='%s'",
	  fnam, IDTABLE, FORMAT);
  get_sepchar(OPT_FORMAT, comment, sep) ; // return sep

  long long int VAL_L;
  double VAL_D ;
  float  VAL_F ;
  int    VAL_I ;
  short int VAL_S;

  NVAR = TABLEINFO_TEXT.NVAR[ITAB] ; 

  for ( IVAR=0; IVAR < NVAR ; IVAR++ ) {
    ICAST   = TABLEINFO_TEXT.ICAST[ITAB][IVAR] ;
    VARNAME = TABLEINFO_TEXT.VARNAME[ITAB][IVAR] ;
      
    if (ICAST < 0 ) {
      sprintf(MSGERR1, "Undefined ICAST for IVAR=%d  IDTABLE=%d", 
	      IVAR, IDTABLE);
      sprintf(MSGERR2, "Something is messed up."); 
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);    
    }

    if ( ICAST == ICAST_D ) {
      VAL_D = *TABLEINFO_TEXT.ptr_D[ITAB][IVAR] ;
      formatFloat_TEXT(VARNAME, VAL_D, CVAL); // return CVAL
    }
    else if ( ICAST == ICAST_F ) {
      VAL_F = *TABLEINFO_TEXT.ptr_F[ITAB][IVAR] ;
      formatFloat_TEXT(VARNAME, (double)VAL_F, CVAL); // return CVAL
    }
    else if ( ICAST == ICAST_I ) {
      VAL_I = *TABLEINFO_TEXT.ptr_I[ITAB][IVAR] ;
      sprintf(CVAL, "%d", VAL_I );
    }
    else if ( ICAST == ICAST_S ) {
      VAL_S = *TABLEINFO_TEXT.ptr_S[ITAB][IVAR] ;
      sprintf(CVAL, "%d", VAL_S );
    }
    else if ( ICAST == ICAST_L ) {
      VAL_L = *TABLEINFO_TEXT.ptr_L[ITAB][IVAR] ;
      sprintf(CVAL, "%lld", VAL_L );
    }
    else if ( ICAST == ICAST_C ) {
      // leave extra blank space at the end of CVAL
      // to ensure that the trim function works 
      sprintf(CVAL,"%.*s ", MXCHAR_CCID, TABLEINFO_TEXT.ptr_C[ITAB][IVAR] );
      trim_blank_spaces(CVAL) ;
    }

    strcat(ROW,CVAL);  
    if ( IVAR < NVAR-1 ) { strcat(ROW,sep); }

  } // end of IVAR loop


  if ( OPT_FORMAT == OPT_FORMAT_KEY ) {
    fprintf(FP, "SN: %s\n", ROW);
  }
  else if ( OPT_FORMAT == OPT_FORMAT_CSV ) {
    fprintf(FP, "%s\n", ROW);
  }
  else if ( OPT_FORMAT == OPT_FORMAT_COL ) {
    fprintf(FP, "%s\n", ROW);
  }

  fflush(FP);

  // increment number of FILL calls
  TABLEINFO_TEXT.NFILL[ITAB]++ ;

} // end of SNTABLE_FILL_TEXT

// ===============================================================
int get_OPT_FORMAT(char *FORMAT, char *comment) {

  // get integer index for text *FORMAT.
  // *comment is for abort message.

  char fnam[] = "get_OPT_FORMAT" ;

  if ( strcmp_ignoreCase(FORMAT,(char*)"key") == 0 ) 
    { return OPT_FORMAT_KEY ; }
  else if ( strcmp_ignoreCase(FORMAT,(char*)"csv") == 0 ) 
    { return OPT_FORMAT_CSV ; }
  else if ( strcmp_ignoreCase(FORMAT,(char*)"col") == 0 ) 
    { return OPT_FORMAT_COL ; }
  else if ( strcmp_ignoreCase(FORMAT,(char*)"none") == 0 ) 
    { return OPT_FORMAT_NONE ; }
  else {
    sprintf(MSGERR1, "Invalid TEXT_FORMAT = '%s'", FORMAT);
    sprintf(MSGERR2, "%s", comment);    
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  return(-9); // can never get here

} // end of get_OPT_FORMAT

// ===============================================================
void get_sepchar(int OPT_FORMAT, char *comment, char *sep) {

  // Created Sep 2014
  // for input OPT_FORMAT, return *sep string to write
  // between values: either comma or blank string.
  // *comment is used for error message.

  char fnam[] = "getformat_sepchar" ;
  //  char *sep   = (char*) malloc( sizeof(char) * 4) ;

  if ( OPT_FORMAT == OPT_FORMAT_KEY ) 
    { sprintf(sep," "); }
  else if ( OPT_FORMAT == OPT_FORMAT_CSV ) 
    { sprintf(sep,","); }  
  else if ( OPT_FORMAT == OPT_FORMAT_COL ) 
    { sprintf(sep," "); }
  else {
    sprintf(MSGERR1, "Unknown OPT_FORMAT=%d", OPT_FORMAT);
    sprintf(MSGERR2, "%s", comment);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);    
  }

} // end of get_sepchar


// =============================================
void SNTABLE_WRITE_HEADER_TEXT(int ITAB) {

  // Write optional header info at top of file.
  // See FORMAT string below.
  // Mar 2023: write VERSION_PHOTOMETRY if it is defined
  // Sep 2025: avoid writing VERSION_PHOTOMETRY key twice to top of file.
  // Jun 2026: print program name (PGNAME)

  int   NVAR, IVAR, OPT_FORMAT, IDTABLE, j_item ;
  char *FORMAT, *VARLIST, *TBNAME, *PGNAME, KEY[MXCHAR_VARNAME+4], *VAL ;
  char fnam[] = "SNTABLE_WRITE_HEADER_TEXT" ;
  FILE *FP ;
  int REFAC = 1;
  int LEGACY = !REFAC ;
  // ------------- BEGIN --------------

  OPT_FORMAT = TABLEINFO_TEXT.OPT_FORMAT[ITAB] ;
  FORMAT     = TABLEINFO_TEXT.FORMAT[ITAB] ;
  NVAR       = TABLEINFO_TEXT.NVAR[ITAB] ;
  VARLIST    = TABLEINFO_TEXT.VARLIST[ITAB] ;
  FP         = TABLEINFO_TEXT.FP[ITAB] ; 

  TBNAME     = SNTABLE_CREATE_INFO.TBNAME[ITAB] ;
  PGNAME     = SNTABLE_CREATE_INFO.PGNAME[ITAB] ;
  IDTABLE    = SNTABLE_CREATE_INFO.IDTABLE[ITAB] ;


  if ( NVAR >= MXVAR_TEXT ) {
    sprintf(MSGERR1, "NVAR=%d exceeds bound of MXVAR_TEXT=%d", NVAR, MXVAR_TEXT);
    sprintf(MSGERR2, "for IDTABLE=%d  TableName='%s' ", IDTABLE, TBNAME ) ;
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  if ( REFAC ) {
    char COLON[] = ":" ;
    TABLE_HEADER_DICT_DEF *HEADER_DICT = &SNTABLE_CREATE_INFO.HEADER_DICT[ITAB];

    // Dec 2026: same convention as NPZ header (see npz_build_header_json):
    // item with blank VAL starts a sub-dictionary, and the next blank-VAL item ends it.
    // Section items are indented so that read_table_header_text finds them.
    bool IN_SECTION = false ;

    for(j_item=0; j_item < HEADER_DICT->N_ITEM; j_item++ ) {

      snprintf(KEY, sizeof(KEY), "%s", HEADER_DICT->KEY_STRING[j_item]);

      // append colon unless it's already there
      if ( strstr(KEY,COLON) == NULL ) { strcat(KEY,COLON); }

      VAL = HEADER_DICT->VAL_STRING[j_item] ;
      if ( VAL == NULL ) { VAL = (char*)"" ; }

      bool BLANK_VAL = ( strlen(VAL) == 0 ) ;
      bool BLANK_KEY = ( strlen(KEY) <= 1 ) ;

      if ( BLANK_KEY ) { fprintf(FP,"# \n"); continue; }

      if ( BLANK_VAL ) {
	if ( IN_SECTION ) { fprintf(FP,"#\n");  IN_SECTION = false; }   // end section
	else              { fprintf(FP,"#\n# %s\n", KEY); IN_SECTION = true; }  // start
	continue ;
      }

      if ( IN_SECTION )
	{ fprintf(FP,"#   %-*s %s \n", WIDTH_KEY_SECTION, KEY, VAL); }
      else
	{ fprintf(FP,"# %-20s  %s \n", KEY, VAL); }  // was %-20.20s: truncated long keys (lost the colon)
    }
    if ( IN_SECTION ) { fprintf(FP,"#\n"); }
    fprintf(FP,"\n"); fflush(FP);
  } // end REFAC

  // - - - - - - -
  // for KEY format, write comments at top
  if ( OPT_FORMAT == OPT_FORMAT_KEY ) {
  
    if ( LEGACY ) {
      char *LINE;
      int iline ; bool WROTE_VERSION_PHOTOMETRY = false;
      for(iline=0; iline < NLINE_TABLECOMMENT; iline++ ) {
	LINE = LINE_TABLECOMMENT[iline];
	fprintf(FP, "# %s \n", LINE );
	if ( strstr(LINE,KEYNAME_VERSION_PHOTOMETRY) != NULL ) { WROTE_VERSION_PHOTOMETRY = true; }
	fflush(FP);
      }
      fflush(FP);
      if ( strlen(SNTABLE_VERSION_PHOTOMETRY) > 0 && !WROTE_VERSION_PHOTOMETRY) 
	{ fprintf(FP, "# %s %s \n",  KEYNAME_VERSION_PHOTOMETRY, SNTABLE_VERSION_PHOTOMETRY); }      
      fprintf(FP, "# SNANA_VERSION: %s \n", SNANA_VERSION) ;
      fprintf(FP, "# PROGRAM:       %s \n", PGNAME);
      fprintf(FP, "# TABLE_NAME:    %s \n", TBNAME);
      fprintf(FP, "# \n" );
    }  // end LEGACY

    fprintf(FP, "VARNAMES: %s \n", VARLIST );
    fprintf(FP, "#\n" );
    fflush(FP);	
  }

  else if ( OPT_FORMAT == OPT_FORMAT_CSV ) {

    char CSVLIST[MXCHAR_LINE], *varName;  CSVLIST[0] = 0;  // was uninitialized [1000]
    for(IVAR=0; IVAR < NVAR ; IVAR++ ) {
      varName = TABLEINFO_TEXT.VARNAME[ITAB][IVAR] ;
      catVarList_with_comma(CSVLIST,varName);
    }

    fprintf(FP,"%s\n", CSVLIST); 
  }
  else if ( OPT_FORMAT == OPT_FORMAT_COL ) {
    // do nothing
  }
  else {
    sprintf(MSGERR1, "Unknown OPT_FORMAT=%d (FORMAT='%s')",
	    OPT_FORMAT, FORMAT);
    sprintf(MSGERR2, "writing header for IDTABLE=%d   TBNAME='%s'", 
	    IDTABLE, TBNAME ); 
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);    
  }

  return;

} // end of SNTABLE_WRITE_HEADER_TEXT


void OPEN_TEXTFILE(char *FILENAME, char *mode) {

  // Created Oct 2014
  // e.g., mode = 'rt' or 'wt'

  int OPTMASK_NOFILE = 0 ; // tells open_TEXTgz to return if no file
  char fnam[] = "OPEN_TEXTFILE" ;

  // ---------- BEGIN -----------
  PTRFILE_TEXT = open_TEXTgz(FILENAME, mode, OPTMASK_NOFILE, &GZIPFLAG_TEXT, fnam);

  sprintf(FILENAME_TEXT, "%s", FILENAME);  // Dec 2 2017

  if ( !PTRFILE_TEXT ) {
    sprintf(MSGERR1, "Could not open text-file in mode='%s' : ", mode);
    sprintf(MSGERR2, "%.*s", MXCHAR_MSGERR, FILENAME);    
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  char msg[MXCHAR_FILENAME+20];
  sprintf(msg,"%s: %s", fnam, FILENAME);
  printf("\n   %s \n", msg);

  return;

} // end of OPEN_TEXTFILE


void CLOSE_TEXTFILE(void) {

  // Created Apr 2015
  // Close open TEXT file(s) that were created as output.
  // Beware: does not close TEXT files opened for reading.
  
  int itab;
  FILE *FP;
  char fnam[] = "CLOSE_TEXTFILE" ;  (void)fnam;

  // ------------- BEGIN -------------

  for(itab=0; itab < SNTABLE_CREATE_INFO.NTABLE; itab++ ) {
      FP   = TABLEINFO_TEXT.FP[itab] ;
      if ( FP != NULL ) {  
	fclose(FP);  TABLEINFO_TEXT.FP[itab] = NULL ;
	// Dec 2026: header values updated after the header was written
	update_header_text(SNTABLE_CREATE_INFO.IDTABLE[itab]);
      }
  }

} // end of CLOSE_TEXTFILE


void update_header_text(int IDTABLE) {

  // Created Dec 2026
  // Rewrite header lines of a closed TEXT table for keys whose value was changed
  // with UPDATE_TABLEFILE_HEADER (the header is written at the first FILL,
  // before such values are known). The table is copied to a temporary file
  // and then moved onto the original; only header lines before VARNAMES change.
  // Section items keep their indentation.
  //
  // Input: IDTABLE = table ID. File name and updated values are taken from
  //        TABLEINFO_TEXT and SNTABLE_CREATE_INFO.HEADER_DICT.
  // Call only after the TEXT file is closed (see CLOSE_TEXTFILE).

  int  ITAB, j, n, nbytes, NMATCH=0 ;
  size_t nbuf = 0 ;
  char *line = NULL, *FILENAME, TMPFILE[MXCHAR_FILENAME+20], KEYC[MXCHAR_VARNAME+4] ;
  char fnam[] = "update_header_text" ;
  FILE *finp, *fout ;
  TABLE_HEADER_DICT_DEF *HEADER_DICT ;
  int  MATCHED[MXKEY_TABLE_HEADER] ;
  char buf[65536];

  // ------------- BEGIN --------------
  ITAB        = get_ITABLE_SPARSE(IDTABLE, fnam, 1 );
  HEADER_DICT = &SNTABLE_CREATE_INFO.HEADER_DICT[ITAB];
  if ( HEADER_DICT->N_UPDATED == 0 ) { return; }
  if ( TABLEINFO_TEXT.OPT_FORMAT[ITAB] != OPT_FORMAT_KEY ) { return; }  // no header

  FILENAME = TABLEINFO_TEXT.FILENAME[ITAB] ;
  n        = strlen(FILENAME);
  if ( n > 3 && strcmp(&FILENAME[n-3],".gz") == 0 ) {
    printf(" WARNING: cannot update header of gzipped file %s\n", FILENAME);
    return ;
  }

  finp = fopen(FILENAME,"rt");
  if ( finp == NULL ) {
    sprintf(MSGERR1, "Could not open %.150s", FILENAME);
    sprintf(MSGERR2, "to update header values.");
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }
  snprintf(TMPFILE, sizeof(TMPFILE), "%s.TMP_UPDATE_HEADER", FILENAME);
  fout = fopen(TMPFILE,"wt");
  if ( fout == NULL ) {
    sprintf(MSGERR1, "Could not open temp file %.150s", TMPFILE);
    sprintf(MSGERR2, "to update header values.");
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  for(j=0; j < MXKEY_TABLE_HEADER; j++ ) { MATCHED[j] = 0; }

  // header: all lines up to (not including) VARNAMES
  while ( getline(&line, &nbuf, finp) > 0 ) {
    if ( strncmp(line,"VARNAMES:",9) == 0 ) { 
      fputs(line, fout);  break ; 
    }

    // find '# KEY:' lines and replace the value if the key was updated
    bool DONE = false ;
    if ( line[0] == '#' ) {
      char *p = line + 1 ;
      int   nsp = 0 ;
      while ( *p == ' ' ) { p++; nsp++; }
      char *colon = strchr(p,':');
      if ( colon != NULL && colon > p && (colon-p) < (int)sizeof(KEYC) ) {
	int lenkey = colon - p ;
	for(j=0; j < HEADER_DICT->N_ITEM; j++ ) {
	  if ( !HEADER_DICT->UPDATED[j] || MATCHED[j] ) { continue; }
	  char *kd  = HEADER_DICT->KEY_STRING[j] ;
	  int   lkd = strlen(kd);
	  if ( lkd > 0 && kd[lkd-1] == ':' ) { lkd--; }
	  if ( lkd != lenkey || strncmp(kd,p,lenkey) != 0 ) { continue; }
	  snprintf(KEYC,sizeof(KEYC),"%.*s:", lenkey, p);
	  if ( nsp > 1 ) { fprintf(fout,"#%*s%-*s %s \n", nsp, "", WIDTH_KEY_SECTION, KEYC, HEADER_DICT->VAL_STRING[j]); }  // section item
	  else           { fprintf(fout,"# %-20s  %s \n", KEYC, HEADER_DICT->VAL_STRING[j]); }
	  MATCHED[j] = 1;  NMATCH++ ;  DONE = true;
	  break ;
	}
      }
    }
    if ( !DONE ) { fputs(line, fout); }
  }

  // copy the rest of the file (table rows) unchanged
  while ( (nbytes = fread(buf,1,sizeof(buf),finp)) > 0 ) { fwrite(buf,1,nbytes,fout); }

  free(line);  fclose(finp);  fclose(fout);

  if ( NMATCH != HEADER_DICT->N_UPDATED ) {
    sprintf(MSGERR1, "Updated %d header values, but found %d in %.100s",
	    HEADER_DICT->N_UPDATED, NMATCH, FILENAME);
    sprintf(MSGERR2, "Original file is unchanged; see %.150s", TMPFILE);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  if ( rename(TMPFILE, FILENAME) != 0 ) {
    sprintf(MSGERR1, "Could not rename %.150s", TMPFILE);
    sprintf(MSGERR2, "to %.150s", FILENAME);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  HEADER_DICT->N_UPDATED = 0 ;  // all done
  return ;

} // end update_header_text




// ===========================================
int SNTABLE_NEVT_TEXT(char *FILENAME) {

  // Created Oct 13 2014
  // return number of table rows in ascii file.
  // Note that the table name is not required as an argument
  // because there can only be 1 table per file.
  // If FILENAME is blank, then assume file has already been opened.
  //
  // Dec 20 2017: huge speed-up reading lines instead of words.
  //
  // Apr 17 2019: rewind -> snana_rewind

  int NROW, LENF, GZIPFLAG ;
  FILE *fp ;
  char  LINE[MXCHAR_LINE], *ptrtok ;
  char fnam[] = "SNTABLE_NEVT_TEXT" ;

  // ------------ BEGIN --------------

  NROW = 0 ;
  LENF = strlen(FILENAME) ;

  if ( LENF > 0 ) 
    { fp = open_TEXTgz(FILENAME,TEXTMODE_rt, 0, &GZIPFLAG, fnam ); }
  else
    { fp = PTRFILE_TEXT ; } // already opened


  if ( !fp ) {
    sprintf(MSGERR1, "Could not open ascii table file: ");
    sprintf(MSGERR2, "'%s' ", FILENAME);    
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }

  while ( fgets(LINE,MXCHAR_LINE, fp) != NULL ) {
    ptrtok = strtok(LINE, " ");
    if ( validRowKey_TEXT(ptrtok) ) { NROW++ ; }
  }


  //  printf(" xxx %s: LENF=%d FILENAME=%s \n", fnam, LENF, FILENAME);

  if ( LENF > 0 )  { 
    snana_close(fp, FILENAME_TEXT, GZIPFLAG_TEXT);    
  }
  else {
    fp = PTRFILE_TEXT = snana_rewind(fp, FILENAME_TEXT, GZIPFLAG_TEXT);
    //    rewind(fp); 
  } 

  return NROW ;

} // end of SNTABLE_NEVT_TEXT

// ========================================================
int SNTABLE_NEVT_APPROX_TEXT(char *FILENAME, int NVAR) {

  // Dec 1 2017
  // [code moved from combine_fitres.c]
  // estimate number of rows in text file based on its size;
  // avoids reading entire file.

  int istat, isize, NEVT_APPROX, gzFlag=0;
  char gzFile[MXCHAR_FILENAME];
  struct stat statbuf ;

  // ----------- BEGIN ---------

  if ( strstr(FILENAME,".gz") != NULL ) { gzFlag=1; }
  istat = stat(FILENAME, &statbuf );

  // check for gz file
  if ( istat != 0 ) {
    sprintf(gzFile,"%s.gz", FILENAME);
    istat = stat(gzFile, &statbuf );
    gzFlag=1;
  }
  

  isize = statbuf.st_size ;
  NEVT_APPROX = isize / (4*NVAR) ; // approx number of rows

  if ( gzFlag ) { NEVT_APPROX *= 2.5 ; }

  /* 
  printf(" xxx NEVT_APPROX=%d for file='%s' (isize=%d)\n", 
	 NEVT_APPROX, FILENAME, isize );
  */

  return(NEVT_APPROX);

}  // end SNTABLE_NEVT_APPROX_TEXT


// ==========================================
void SNTABLE_VARNAMES_TEXT(char *FILENAME, char *VARNAMES) {

  // Created Oct 2023
  // read FILENAME, find VARNAMES key, and return argument after
  // skipping CID key. Use SEP to separate each varname.
  // 
  // E..g, if FILENAME contains
  //    VARNAMES: GALID ZTRUE RA_GAL DEC_GAL
  // and SEP = ','
  // then this function returns
  //    VARNAMES = "ZTRUE,RA_GAL,DEC_GAL"
  //
  // Jul 3 2026: replcae fclose(fp) with snana_close(...) to properly handle GZIPFLAG

  FILE *fp;
  int  GZIPFLAG, NWD=0, NWD_ABORT=1000, fs;  (void)fs;
  int  MXCHAR_LINE_VARNAMES = 400;
  char c_get[200], *fg;
  char KEY_VARNAMES[] = "VARNAMES:" ;
  char fnam[]         = "SNTABLE_VARLIST_TEXT" ;

  // ---------- BEGIN ----------

  VARNAMES[0] = 0 ;
  print_banner(fnam);

  fp = open_TEXTgz(FILENAME, "rt", 0, &GZIPFLAG, fnam ) ;

  while( (fscanf(fp, "%s", c_get)) != EOF) {
    NWD++ ;
    if ( NWD > NWD_ABORT ) {
      sprintf(MSGERR1,"Could not find required '%s' key", KEY_VARNAMES);
      sprintf(MSGERR2,"After reading NWD=%d words", NWD);
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2 );
    }

    if (strcmp(c_get,KEY_VARNAMES) == 0 ) {
      fs = fscanf(fp, "%s", c_get); // skip key that identifies CID or GALID
      fg = fgets(VARNAMES, MXCHAR_LINE_VARNAMES, fp );  
      (void)fg;
      int len = strlen(VARNAMES); VARNAMES[len-1] = 0; // remove <CR>
      goto DONE;
    }
  }

 DONE:
  snana_close(fp, FILENAME, GZIPFLAG);

  return;

} // end SNTABLE_VARLIST_TEXT

// ==========================================
int  SNTABLE_READPREP_TEXT(void) {

  int NVAR, ivar, ISTAT, FOUNDKEY, NRD, iwd, MSKOPT ; 
  int LENV_TOT = 0;
  bool MATCH;
  FILE *FP ;
  char ctmp[MXCHAR_FILENAME], *VARNAME, *VARLIST, vtmp[MXCHAR_FILENAME*2], *fg ;
  char fnam[]=  "SNTABLE_READPREP_TEXT" ;

  // ---------- BEGIN -------------

  FP    = PTRFILE_TEXT ;
  sprintf(ctmp,"BLANK"); 
  ISTAT = 999;
  NVAR = FOUNDKEY = NRD = 0 ;
  VARLIST = (char*)malloc( MXCHAR_LINE * sizeof(char) );

  while ( validRowKey_TEXT(ctmp) == 0 && ISTAT != EOF ) {

    NRD++ ;
    
    ISTAT = fscanf(FP, "%s", ctmp) ;
    if ( ISTAT == EOF && FOUNDKEY == 0 ) { 
      sprintf(MSGERR1,"%s", 
	      "End of file reached without finding any HEADER keys.");
      sprintf(MSGERR2,"%s", "Check text file.");
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2 );
    }

    // Mar 2023: check for '# VERSION_PHOTOMETRY: <string>'
    if (ctmp[0] == '#' ) {
      fg = fgets(VARLIST, MXCHAR_LINE, FP );
      MATCH = ( strstr(VARLIST,KEYNAME_VERSION_PHOTOMETRY) != NULL ) ;
      if ( MATCH ) {
	MSKOPT = MSKOPT_PARSE_WORDS_STRING + MSKOPT_PARSE_WORDS_IGNORECOMMA;
	NVAR   = store_PARSE_WORDS(MSKOPT,VARLIST, fnam);
	iwd=1;   get_PARSE_WORD(0, iwd, vtmp, fnam) ; 
	LENV_TOT = strlen(SNTABLE_VERSION_PHOTOMETRY) + strlen(vtmp);
	if ( LENV_TOT >= MXCHAR_VERSION_PHOTOMETRY ) {
	  sprintf(MSGERR1,"len(SNTABLE_VERSION_PHOTOMETRY) = %d exceeds bound of %d",
		  LENV_TOT, MXCHAR_VERSION_PHOTOMETRY );
	  sprintf(MSGERR2,"%s", "Check MXCHAR_VERSION_PHOTOMETRY");
	  errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2 );
	}
	catVarList_with_comma(SNTABLE_VERSION_PHOTOMETRY,vtmp);
      } // end MATCH
      continue ;
    }
   

    // no NVAR key, so read entire VARNAMES line and parse VARLIST
    if ( strcmp(ctmp,"VARNAMES:") == 0 ) {
      FOUNDKEY = 1;
      fg = fgets(VARLIST, MXCHAR_LINE, FP );
      NVAR = store_PARSE_WORDS(MSKOPT_PARSE_WORDS_STRING,VARLIST, fnam );
      for ( ivar=0; ivar < NVAR; ivar++ ) {
	VARNAME = READTABLE_POINTERS.VARNAME[ivar] ;
	get_PARSE_WORD(0,ivar,VARNAME, fnam );
	READTABLE_POINTERS.ICAST_STORE[ivar] = ICAST_for_textVar(VARNAME);
	READTABLE_POINTERS.ICAST_READ[ivar]  = ICAST_for_textVar(VARNAME);
      }
    }

    // abort if a valid KEY cannot be found
    if ( FOUNDKEY == 0 && NRD >= 10000 ) {
      sprintf(MSGERR1,"Cannot find valid HEADER key after NRD=%d items.",NRD);
      sprintf(MSGERR2,"%s", "Check text file.");
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2 );
    }

  } // end while

  (void)fg;

  // reset NVARTOT_FITRES to exclude CID
  READTABLE_POINTERS.NVAR_TOT = NVAR ;

  // close file and re-open because rewind does not work on gzipped files 
  snana_close(PTRFILE_TEXT, FILENAME_TEXT, GZIPFLAG_TEXT);
  PTRFILE_TEXT = open_TEXTgz(FILENAME_TEXT, TEXTMODE_rt, 0, &GZIPFLAG_TEXT, fnam);

  free(VARLIST);
  return NVAR ;

} // end of SNTABLE_READPREP_TEXT

// ==============================================
int SNTABLE_READ_EXEC_TEXT(int OPTMASK) {

  // Oct 2014:  
  // Execute ascii read over all rows and fill
  // pointers passed previously to SNTABLE_READPREP_VARDEF.
  // Functions returns number of rows read. 
  //
  // Input OPTMASK:
  //    += 1 -> read and store header comments
  //
  // July 29 2016: abort on NVAR key with different value.
  // Dec  20 2017: use fgets to reduce read-time 
  // Jun  29 2021; check GZIPFLAG_TEXT for using pclose or fclose
  // Sep  07 2021: abort if ivar < NVAR_TOT 
  //    (e.g., if split jobs with different NVAR are merged)
  //
  // Jul  3 2026: print Close file comment
  // Oct 30 2026: add OPTMASK arg.

  bool STORE_TABLECOMMENT = (OPTMASK & 1) > 0 ;
  int NROW = 0 ;
  int i, ivar, isn, ICAST, nptr ;

  char ctmp[MXCHAR_FILENAME], LINE[MXCHAR_LINE], tmpLINE[MXCHAR_LINE], *ptrtok, cvar[300];
  char KEYNAME_ID[80];
  long double DVAR[MXVAR_TABLE];
  char        CVAR[MXVAR_TABLE][60];
  
  int  NVAR_TOT  = READTABLE_POINTERS.NVAR_TOT ;  // all variables
  int  NVAR_READ = READTABLE_POINTERS.NVAR_READ ; // subset to read
  FILE *FP       = PTRFILE_TEXT ; 
  char fnam[]    = "SNTABLE_READ_EXEC_TEXT" ;

  // ------------ BEGIN -----------    

  // get key name of ID varname such as CID, GALID, etc.
  sprintf(KEYNAME_ID,"%s", READTABLE_POINTERS.VARNAME[0] ); 

  if ( STORE_TABLECOMMENT ) 
    { READTABLE_POINTERS.NLINE_TABLECOMMENT = 0 ; }

  while ( fgets(LINE, MXCHAR_LINE, FP ) != NULL ) {

    // check first word in the line
    sprintf(tmpLINE, "%s", LINE);
    ptrtok = strtok(tmpLINE, " ");
    sprintf(ctmp, "%s", ptrtok);

    if ( ctmp[0] == '#' ) { 
      if ( NROW == 0 && STORE_TABLECOMMENT ) { store_read_comment_TEXT(LINE); }
      continue ;   // skip comment lines
    }  

    if ( !validRowKey_TEXT(ctmp)  ) { continue ; }

    // if we get here, we have a valid ROW key so read rest of row.

    NROW++ ;   

    ptrtok = strtok(NULL," " ); ivar=0 ;
    while ( ptrtok != NULL && ivar < NVAR_TOT) { 
      // Dec 20 2017: extract only variables on READ-list
      if ( READTABLE_POINTERS.NPTR[ivar] > 0 ) {      
	sprintf(cvar,"%s",   ptrtok );      
	sscanf(cvar, "%Lf",  &DVAR[ivar] );
	sscanf(cvar, "%s",   CVAR[ivar] );
      }
      ptrtok = strtok(NULL," " );
      ivar++ ;
    }

    // - - - - -

    if ( NROW>1 && ivar < NVAR_TOT ) {
      sprintf(MSGERR1,"Exepcted %d values, but found %d", NVAR_TOT, ivar);
      sprintf(MSGERR2,"Check CID = %s", CVAR[0]);
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2 );
    }

    if ( fmodf( (float)(NROW), 100000. ) == 0 && NROW > 0 )  { 
      printf("\t Reading table row %d  (%s=%s) \n", 
	     NROW, KEYNAME_ID, CVAR[0] );  fflush(stdout);
    }


    // set user arrays via pointer
    for ( i = 0; i < NVAR_READ; i++ ) {
      
      ivar  = READTABLE_POINTERS.PTRINDEX[i] ; // starts at 1
      ICAST = READTABLE_POINTERS.ICAST_STORE[ivar] ;     
      
	if ( ivar < 0 || ivar >= MXVAR_TABLE ) {
	  sprintf(MSGERR1,"Invalid PTRINDEX[%d] = %d", i, ivar );
	  sprintf(MSGERR2,"PTRINDEX must be %d to %d", 0, MXVAR_TABLE-1 );
	  errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2 );
	}
    
	isn = NROW - 1;  // isn is a C-like index

	for(nptr=0; nptr<READTABLE_POINTERS.NPTR[ivar]; nptr++ ) {

	  if ( ICAST == ICAST_D )  { 
	    READTABLE_POINTERS.PTRVAL_D[nptr][ivar][isn] = 
	      (double)DVAR[ivar] ; 
	  }	  
	  else if ( ICAST == ICAST_F )  { 
	    READTABLE_POINTERS.PTRVAL_F[nptr][ivar][isn] = 
	      (float)DVAR[ivar] ; 
	  }	  
	  else if ( ICAST == ICAST_I )  { 
	    READTABLE_POINTERS.PTRVAL_I[nptr][ivar][isn] = 
	      (int)DVAR[ivar] ; 
	  }	  
	  else if ( ICAST == ICAST_S )  { 
	    READTABLE_POINTERS.PTRVAL_S[nptr][ivar][isn] = 
	      (short int)DVAR[ivar] ; 
	  }	  
	  else if ( ICAST == ICAST_L )  { 
	    READTABLE_POINTERS.PTRVAL_L[nptr][ivar][isn] = 
	      (long long int)DVAR[ivar] ; 
	  }	  
	  else if ( ICAST == ICAST_C )  { 
	    char *PTRVAL_C = READTABLE_POINTERS.PTRVAL_C[nptr][ivar][isn];
	    sprintf(PTRVAL_C, "%s",  CVAR[ivar]); 

	    // May 18 2026: allow astrisk in CID/GALID column to indicate repeat value
	    //              so that text file size can be smaller for faster reading.
	    if ( ivar == 0 && strcmp(CVAR[ivar],"*") == 0 ) {  // .xyz
	      char *PTRVAL_C_PREVIOUS = READTABLE_POINTERS.PTRVAL_C[nptr][ivar][isn-1];
	      sprintf(PTRVAL_C, "%.*s", MXCHAR_CCID, PTRVAL_C_PREVIOUS);
	      //   printf(" xxx %s: replace * with %s \n", fnam, PTRVAL_C_PREVIOUS);
	    }

	  }	  
	  else {
	    sprintf(MSGERR1,"Unknown ICAST=%d  var[%d]=%s  nptr=%d", 
		    ICAST, ivar, READTABLE_POINTERS.VARNAME[ivar], nptr );
	    sprintf(MSGERR2,"See ICAST_  parameters in sntools_table.h");
	    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2 );
	  }
	} // end nptr loop
	
      } // end of i loop      

  } // end fscanf 
  

  char *FILENAME = NAME_TABLEFILE[OPENFLAG_READ][IFILETYPE_TEXT];
  snana_close(FP, FILENAME, GZIPFLAG_TEXT);

  // May 2 2019: reset flags to allow opening another file.
  NAME_TABLEFILE[OPENFLAG_READ][IFILETYPE_TEXT][0] = 0 ;
  USE_TABLEFILE[OPENFLAG_READ][IFILETYPE_TEXT]     = 0;

  return(NROW) ;

} // end of SNTABLE_READ_EXEC_TEXT

void SNTABLE_CLOSE_TEXT(void) {
  // May 2020
  // can call this function after SNTABLE_NEVT
  // so that there is no need to read entire file.

  char fnam[] = "SNTABLE_CLOSE_TEXT";  (void)fnam;
  fclose(PTRFILE_TEXT); // Feb 13 2021
  NAME_TABLEFILE[OPENFLAG_READ][IFILETYPE_TEXT][0] = 0 ;
  USE_TABLEFILE[OPENFLAG_READ][IFILETYPE_TEXT]     = 0;
} 

void store_read_comment_TEXT(char *comment) {

  // Created Oct 30 2026
  // store header comments reading table, and note that *comment incudes hash.
  // in case these comments need be preserved elsewhere such as
  // merged table file.

  int NLINE = READTABLE_POINTERS.NLINE_TABLECOMMENT;
  int MEMC  = (strlen(comment)+1) * sizeof(char);
  char fnam[] = "store_read_comment_TEXT" ;  (void)fnam;
  
  READTABLE_POINTERS.TABLECOMMENT[NLINE] = (char*)malloc(MEMC);
  sprintf(READTABLE_POINTERS.TABLECOMMENT[NLINE],"%s", comment);
  READTABLE_POINTERS.NLINE_TABLECOMMENT++ ;

  return;
} // end store_read_comment_TEXT

// =========================================
int validRowKey_TEXT(char *string) {

  // Aug 28 2013
  //  Returns 1 if string is a valid row key in a 
  //  text-formatted table file.
  //  Return 0 otherwise.

  char fnam[] = "validRowKey_TEXT";  (void)fnam;
  if ( strlen(string) < 2 ) { return 0 ; }
  if ( strcmp(string,"SN:")    == 0 ) { return 1; }
  if ( strcmp(string,"ROW:")   == 0 ) { return 1; }
  if ( strcmp(string,"GAL:")   == 0 ) { return 1; }
  if ( strcmp(string,"OBS:")   == 0 ) { return 1; } // May 30 2020 (SPECTRA)
  //  if ( strcmp(string,"LIBID:") == 0 ) { return 1; }

  return 0 ;
} // validRowKey_TEXT

// ====================================
int ICAST_for_textVar(char *varName) {

  // Oct 2014
  // Since ascii files do not include a cast, this function
  // has hard-coded string values to return ICAST_C for
  // string variables such as CCID and FIELD. All other 
  // variables are returned as float (ICAST_F).
  //
  // Note that users can explicitly cast a string by appending 
  // :C to the variables passed to SNTABLE_READPREP_VARDEF(..)
  // This ICAST function allows sloppy read-usage when the 
  // explicit cast is left out of SNTABLE_READPREP_VARDEF(..).
  //
  // Aug 04 2017: allow for "CCID ROW" using strstr
  // Apr 29 2019: allow PARNAME
  // Apr 16 2023: check partial match for GALID and OBJID
  
  // Jul 26 2024:
  //   + check NAME_IAUC and NAME_TRANSIENT
  //   + refactor to define list of strings to allow.
  //
  // Jan 2025: add BANDLIST
  // Aug 2026: add SIM_TYPE (from PSNID)

#define NVARNAME_STRING_TABLE  18
  char ALLOWED_STRING_COLUMN_LIST[NVARNAME_STRING_TABLE][20] =
    { "CID",            "SNID",         "CCID",        "GALID",
      "ROW",            "STARID",      "FIELD",        "BAND",  "BANDLIST", 
      "NAME_TRANSIENT", "NAME_IAUC",   "IAUC",         "CATALOG",
      "VERSION",        "PARNAME",     "OBJID",         "snid",
      "SIM_TYPE" 
    } ;

  int ivar;
  char *varname_tmp;
  char fnam[] = "ICAST_for_textVar"; (void)fnam;

  // ----------- BEGIN -------------

  for ( ivar=0; ivar < NVARNAME_STRING_TABLE; ivar++ ) {
    varname_tmp = ALLOWED_STRING_COLUMN_LIST[ivar];
    if ( strcmp_ignoreCase(varName,varname_tmp  )  == 0 ) 
	{ return ICAST_C; }
  }
  
  // allow for partial matches; e.g., things like 
  // "CCID ROW" or "HOSTGAL_OBJID" 
  if ( strstr(varName,"CCID"  ) != NULL ) { return ICAST_C; }
  if ( strstr(varName,"ROW"   ) != NULL ) { return ICAST_C; }

  // allow partial match for GALID or OBJID to avoid float truncation
  // when these integer IDs are very large
  if ( strstr(varName,"GALID" ) != NULL ) { return ICAST_C; }
  if ( strstr(varName,"OBJID" ) != NULL ) { return ICAST_C; }

  // if not a string, return float cast which really means
  // that it's not a char.

  return ICAST_F ;

} // end of ICAST_for_textVar














// ==========================================================================
//   Nov 26 2026: TEXT implementation of SNTABLE_APPENDCOL_EXEC
//   (generic part is in sntools_table.cpp)
//
//   Each input row is NOT parsed into numbers: the original text words
//   are copied to the output so that numerical formatting of the input 
//   table is preserved exactly. Only the appended (or replaced) columns are 
//   formatted here. Rows are matched to the stored columns with a hash table, 
//   so processing time is linear in the number of rows.
// ==========================================================================

// format value of stored column icol, row irow, as text word
static void appendcol_text_word(int icol, int irow, char *word) {

  SNTABLE_APPENDCOL_DEF *A = &SNTABLE_APPENDCOL ;
  int   ICAST = A->ICAST[icol] ;
  char  *fmt  = A->TEXTFMT[icol] ;
  bool  USEFMT = ( strlen(fmt) > 0 ) ;
  char  fnam[] = "appendcol_text_word" ;

  if ( ICAST == ICAST_D ) {
    double v = ((double*)A->PTR[icol])[irow] ;
    if ( USEFMT ) { sprintf(word, fmt, v); } else { formatFloat_TEXT(A->VARNAME[icol], v, word); }
  }
  else if ( ICAST == ICAST_F ) {
    double v = (double)((float*)A->PTR[icol])[irow] ;
    if ( USEFMT ) { sprintf(word, fmt, v); } else { formatFloat_TEXT(A->VARNAME[icol], v, word); }
  }
  else if ( ICAST == ICAST_I ) {
    int v = ((int*)A->PTR[icol])[irow] ;
    if ( USEFMT ) { sprintf(word, fmt, v); } else { sprintf(word, "%d", v); }
  }
  else if ( ICAST == ICAST_S ) {
    int v = (int)((short int*)A->PTR[icol])[irow] ;
    if ( USEFMT ) { sprintf(word, fmt, v); } else { sprintf(word, "%d", v); }
  }
  else if ( ICAST == ICAST_L ) {
    long long int v = ((long long int*)A->PTR[icol])[irow] ;
    if ( USEFMT ) { sprintf(word, fmt, v); } else { sprintf(word, "%lld", v); }
  }
  else if ( ICAST == ICAST_C ) {
    int  isize = A->ISIZE[icol] ;
    char *c    = (char*)A->PTR[icol] + (size_t)irow*isize ;
    int  n     = (int)strnlen(c, isize);
    if ( n > 100 ) { n = 100; }
    memcpy(word, c, n);  
    while ( n > 0 && (word[n-1] == ' ') ) { n--; }   // trim trailing blanks
    word[n] = 0 ;
    if ( n == 0 ) { sprintf(word, "NULL"); }  // never write blank word
  }
  else {
    sprintf(MSGERR1, "Unknown ICAST=%d for '%s'", ICAST, A->VARNAME[icol]);
    sprintf(MSGERR2, "Check SNTABLE_APPENDCOL_STORE");
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }
} // end appendcol_text_word

// ----------------------------------------------------
// read header of text table up to VARNAMES key; leave file pointer at first row.
// Returns number of variables, and fills list of malloc'ed names.
static int appendcol_text_readhead(FILE *fp, char *fileName, char ***VARNAMES) {

  int   NVAR = 0 ;
  size_t nbuf = 0;
  char  *line = NULL, *tok, **names ;
  bool  FOUND = false ;
  char  fnam[] = "appendcol_text_readhead" ;

  names = (char**) malloc( MXVAR_TABLE * sizeof(char*) );

  while ( !FOUND && getline(&line, &nbuf, fp) > 0 ) {
    if ( strncmp(line, "VARNAMES:", 9) != 0 ) { continue; }
    tok = strtok(line, " \t\r\n");   // skip key
    while ( (tok = strtok(NULL, " \t\r\n")) != NULL ) {
      if ( NVAR >= MXVAR_TABLE ) {
	sprintf(MSGERR1, "NVAR exceeds bound MXVAR_TABLE=%d", MXVAR_TABLE);
	sprintf(MSGERR2, "in %.200s", fileName);
	errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
      }
      names[NVAR] = (char*) malloc( (strlen(tok)+2) * sizeof(char) );
      sprintf(names[NVAR], "%s", tok);
      NVAR++ ;
    }
    FOUND = true ;
  }
  if ( line ) { free(line); }

  if ( !FOUND || NVAR == 0 ) {
    sprintf(MSGERR1, "Could not find VARNAMES key in header of");
    sprintf(MSGERR2, "%.200s", fileName);
    errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
  }
  *VARNAMES = names ;
  return NVAR;
} // end appendcol_text_readhead

// find column index of row identifier; return -1 if not found
static int appendcol_find_idcol(char *VARNAME_ID, int NVAR, char **VARNAMES) {
  int  ivar, j ;
  const char *idlist[] = VARNAME_TABLE_IDLIST ;
  for(ivar=0; ivar < NVAR; ivar++ ) 
    { if ( strcasecmp(VARNAMES[ivar], VARNAME_ID) == 0 ) { return ivar; } }
  if ( strcmp(VARNAME_ID,"CID")==0 || strcmp(VARNAME_ID,"CCID")==0 ) {
    for(j=0; j < N_VARNAME_TABLE_IDLIST; j++ ) 
      for(ivar=0; ivar < NVAR; ivar++ ) 
	{ if ( strcasecmp(VARNAMES[ivar], idlist[j]) == 0 ) { return ivar; } }
  }
  return -1 ;
}

// ----------------------------------------------------
void SNTABLE_APPENDCOL_EXEC_TEXT(void) {

  SNTABLE_APPENDCOL_DEF *A = &SNTABLE_APPENDCOL ;
  APPENDCOL_HASH_DEF  H ;
  int   NLIST, NFILE = A->NFILE_INP ;
  int   ifile, ivar, icol, j, NVAR_OUT=0, NVAR_FILE, IVAR_ID ;
  int   GZIPFLAG, NROW_INP=0, NROW_OUT=0, NMATCH=0, NUNMATCHED=0 ;
  bool  ALLROWS = ( A->OPTMASK == OPTMASK_APPENDCOL_ALLROWS );
  FILE  *finp, *fout=NULL ;
  char  **VARNAME_OUT=NULL, **VARNAME_FILE ;
  int   *ICOL_REPLACE, *IS_APPENDED, *IVAR_MAP ;
  char  *USED, *line=NULL, **wd ;
  size_t nbuf = 0;
  char  word[400], key[40], ID[80] ;
  char  fnam[] = "SNTABLE_APPENDCOL_EXEC_TEXT" ;

  // -------------- BEGIN --------------

  NLIST = appendcol_check_stored(fnam);
  memset(&H, 0, sizeof(H));
  appendcol_hash_init(&H);

  USED         = (char*) calloc( NLIST+1, sizeof(char) );
  ICOL_REPLACE = (int*)  malloc( MXVAR_TABLE * sizeof(int) );
  IS_APPENDED  = (int*)  malloc( (A->NCOL+1) * sizeof(int) );
  IVAR_MAP     = (int*)  malloc( MXVAR_TABLE * sizeof(int) );
  wd           = (char**)malloc( (MXVAR_TABLE+10) * sizeof(char*) );

  for(ifile=0; ifile < NFILE; ifile++ ) {

    finp = open_TEXTgz(A->INPFILE[ifile], TEXTMODE_rt, 0, &GZIPFLAG, fnam);
    NVAR_FILE = appendcol_text_readhead(finp, A->INPFILE[ifile], &VARNAME_FILE);

    IVAR_ID = appendcol_find_idcol(A->VARNAME_ID, NVAR_FILE, VARNAME_FILE);
    if ( IVAR_ID < 0 ) {
      snprintf(MSGERR1, sizeof(MSGERR1), "Could not find ID column '%.150s' in", A->VARNAME_ID);
      sprintf(MSGERR2, "%.200s", A->INPFILE[ifile]);
      errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
    }

    // - - - - - 
    if ( ifile == 0 ) {
      // define list of carried-over columns: user list, or all columns in first file
      if ( A->NVAR_SELECT > 0 ) {
	NVAR_OUT    = A->NVAR_SELECT ;
	VARNAME_OUT = A->VARNAME_SELECT ;
      }
      else {
	NVAR_OUT    = NVAR_FILE ;
	VARNAME_OUT = VARNAME_FILE ;
      }

      appendcol_replaced_index(NVAR_OUT, VARNAME_OUT, ICOL_REPLACE, IS_APPENDED);

      // ----- open output file and write header -----
      bool  IN_SECTION = false ;
      fout = fopen(A->OUTFILE, "wt");
      if ( fout == NULL ) {
	sprintf(MSGERR1, "Could not open output table file:");
	sprintf(MSGERR2, "%.200s", A->OUTFILE);
	errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
      }
      setvbuf(fout, NULL, _IOFBF, 1<<20);

      // Sub-dictionaries are flagged by key names: SECTION_XXX starts the 
      // dictionary (written to header); END_SECTION_XXX ends it and is NOT written.
      // A blank value alone does NOT flag a sub-dictionary.
      for(j=0; j < A->NHDR; j++ ) {
	char KEYC[220];  snprintf(KEYC, sizeof(KEYC), "%s:", A->HDR_KEY[j]);
	char *VALC      = A->HDR_VAL[j];
	bool IS_START   = ( strncmp(A->HDR_KEY[j], "SECTION_",     8) == 0 );
	bool IS_END     = ( strncmp(A->HDR_KEY[j], "END_SECTION_", 12) == 0 );

	if ( IS_END ) { IN_SECTION = false;  continue; }
	if ( IS_START ) { fprintf(fout,"#\n");  IN_SECTION = true; }

	const char *pad = ( IN_SECTION && !IS_START ) ? "  " : "" ;
	fprintf(fout, "# %s%-28s  %s \n", pad, KEYC, VALC);
      }
      fprintf(fout, "\n");


      // - - - - - - -
      fprintf(fout, "VARNAMES: ");
      for(ivar=0; ivar < NVAR_OUT; ivar++ ) { fprintf(fout, "%s ", VARNAME_OUT[ivar]); }
      for(icol=0; icol < A->NCOL; icol++ ) 
	{ if ( IS_APPENDED[icol] ) { fprintf(fout, "%s ", A->VARNAME[icol]); } }
      fprintf(fout, "\n\n");
    }

    // map each output column to its column in this file (-1 if missing)
    for(ivar=0; ivar < NVAR_OUT; ivar++ ) {
      IVAR_MAP[ivar] = -1 ;
      for(j=0; j < NVAR_FILE; j++ ) {
	if ( strcmp(VARNAME_OUT[ivar], VARNAME_FILE[j]) == 0 ) { IVAR_MAP[ivar] = j; break; }
      }
    }

    // - - - - - - - loop over rows - - - - - - - - 
    while ( getline(&line, &nbuf, finp) > 0 ) {

      // split line into words (blank-separated only; commas are not delimiters)
      int  NWD = 0;
      char *p = line ;
      while ( *p ) {
	while ( *p == ' ' || *p == '\t' || *p == '\r' || *p == '\n' ) { *p = 0; p++; }
	if ( *p == 0 ) { break; }
	if ( NWD < MXVAR_TABLE+10 ) { wd[NWD++] = p; }
	while ( *p && *p != ' ' && *p != '\t' && *p != '\r' && *p != '\n' ) { p++; }
      }
      if ( NWD == 0 || wd[0][0] == '#' ) { continue; }

      // row key must be SN: or ROW: or GAL:
      if ( strcmp(wd[0],"SN:") != 0 && strcmp(wd[0],"ROW:") != 0 && 
	   strcmp(wd[0],"GAL:") != 0 ) { continue; }
      snprintf(key, sizeof(key), "%s", wd[0]);
      NROW_INP++ ;

      if ( NWD < NVAR_FILE+1 ) {
	sprintf(MSGERR1, "Row has %d words, but expected %d (NVAR+1)", NWD, NVAR_FILE+1);
	snprintf(MSGERR2, sizeof(MSGERR2), "in %.150s : row key '%.20s %.20s'", 
		 A->INPFILE[ifile], key,  (NWD>1) ? wd[1] : "");
	errmsg(SEV_FATAL, 0, fnam, MSGERR1, MSGERR2);
      }

      // match to stored list using hash table
      snprintf(ID, sizeof(ID), "%s", wd[IVAR_ID+1]);
      int m = appendcol_hash_find(&H, ID, ifile, NROW_INP-1);

      if ( m < 0 && !ALLROWS ) { continue; }
      if ( m >= 0 ) { NMATCH++ ; USED[m] = 1; }

      // write carried-over columns, using original text words
      fputs(key, fout);
      for(ivar=0; ivar < NVAR_OUT; ivar++ ) {
	icol = ICOL_REPLACE[ivar];
	fputc(' ', fout);
	if ( icol >= 0 && m >= 0 ) 
	  { appendcol_text_word(icol, m, word); fputs(word, fout); }
	else if ( IVAR_MAP[ivar] >= 0 ) 
	  { fputs(wd[IVAR_MAP[ivar]+1], fout); }
	else 
	  { fputs("-9.0", fout); }    // column is not in this file
      }

      // write appended columns
      for(icol=0; icol < A->NCOL; icol++ ) {
	if ( !IS_APPENDED[icol] ) { continue; }
	fputc(' ', fout);
	if ( m >= 0 ) { appendcol_text_word(icol, m, word); fputs(word, fout); }
	else          { fputs("-888", fout); }
      }
      fputc('\n', fout);
      NROW_OUT++ ;

    } // end while getline

    snana_close(finp, A->INPFILE[ifile], GZIPFLAG);

    // free names of this file, unless they are the output list
    if ( VARNAME_FILE != VARNAME_OUT ) {
      for(j=0; j < NVAR_FILE; j++ ) { free(VARNAME_FILE[j]); }
      free(VARNAME_FILE);
    }
  } // end ifile

  if ( VARNAME_OUT != A->VARNAME_SELECT ) {
    // VARNAME_OUT is names from first file; free it
    for(j=0; j < NVAR_OUT; j++ ) { free(VARNAME_OUT[j]); }
    free(VARNAME_OUT);
  }

  fclose(fout);

  for(j=0; j < NLIST; j++ ) { if ( !USED[j] ) { NUNMATCHED++ ; } }
  appendcol_print_stats(NROW_INP, NROW_OUT, NMATCH, NUNMATCHED);

  appendcol_hash_free(&H);
  free(USED);  free(ICOL_REPLACE);  free(IS_APPENDED);  free(IVAR_MAP);  free(wd);
  if ( line ) { free(line); }

  return;

} // end SNTABLE_APPENDCOL_EXEC_TEXT
