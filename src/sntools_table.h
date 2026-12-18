/*******************************************
  Created Feb 2013 by R.Kessler
  Generic functions for filling tables and packing lightcurves.
  
 
 Dec 11 2019: replace lots of [40] with [MXCHAR_VARNAME]

 May 02 2020: add spectra format for MARZ (FITS with particular extensions)
 May 30 2020: MXSPEC_SPECPAK -> MXSPECTRA from sndata.h

 Jan 05 2023: MXCHAR_FILENAME-> 300 (was 240)

 Aug 29 2025: MXVAR_TABLE -> 800 (was 400)

 Oct 19 2026: add _NPZ variables and function 

 Dec 03 2026: remove obsolete SNLCPAK/SPECPAK declarations (HPAK_LEGACY)
              and MARZ output option.

 Nov 26 2026: add SNTABLE_APPENDCOL_[INIT,SELECT,HEADER,STORE,EXEC] tools to append
              entire columns to an existing table file (TEXT or NPZ format).

*******************************************/


// define flags for software packages


#define USE_TEXT  // always leave this on; same logic as for ROOT, ...
#define USE_ROOT      
#define USE_NPZ   // always leave this on (Oct 19 2026)


// define global index for each format; may be useful for internal format tracking
#define IFORMAT_TEXT   1
#define IFORMAT_ROOT   2
#define IFORMAT_NPZ    3

// ---------------------------------------
// flags to identify TABLEFILE_TYPE 

#define IFILETYPE_NULL   0   // undefined file type
#define IFILETYPE_HBOOK  1   // obsolete as of May 15 2025
#define IFILETYPE_ROOT   2
#define IFILETYPE_TEXT   3
#define IFILETYPE_NPZ    4 
#define MXTABLEFILETYPE  5

#define MXCHAR_FILENAME  300
#define MXCHAR_VARLIST   2000  
#define MXCHAR_VARNAME   60
#define MXCHAR_MODELNAME 32  // max length of model name (e.g., SALT2.Guy10)

#define MXVAR_TABLE      800  // max number of variables in 1 table
#define MXLINE_TABLECOMMENT  50   // max number of user-passed comments
#define MXKEY_TABLE_HEADER   40   // 10.29.2026; 20->40 Dec 2026 for OUTLIER sections

#define OPENFLAG_NULL   0
#define OPENFLAG_NEW    1
#define OPENFLAG_READ   2
#define MXOPENFLAG      3

// ------ define standard table name/id used in snana programs ------
#define TABLENAME_FITRES  "FITRES"
#define TABLENAME_SNANA   "SNANA"
#define TABLEID_FITRES     7788
#define TABLEID_SNANA      7100
#define MXTABLE              10  // max number of tables declared

char STRING_TABLEFILE_TYPE[MXTABLEFILETYPE][12] ;
char STRING_TABLEFILE_OPENFLAG[MXOPENFLAG][12] ;
 
char STRING_IDTABLE_SNANA[MXTABLEFILETYPE][12] ;
char STRING_IDTABLE_FITRES[MXTABLEFILETYPE][12] ;
char STRING_IDTABLE_OUTLIER[MXTABLEFILETYPE][12] ; // Mar 2021

int  CALLED_TABLEFILE_INIT ;  // flag to ensure call to TABLEFILE_INIT

// define TABLE-FILE name for each open-flag and file-type.
char NAME_TABLEFILE[MXOPENFLAG][MXTABLEFILETYPE][MXCHAR_FILENAME] ;

// define USE-flag for each open-flag and file-type to make
// sure that we don't open another.
int  USE_TABLEFILE[MXOPENFLAG][MXTABLEFILETYPE]  ; 
int  NOPEN_TABLEFILE ; // number of table files opened (should be >0)

// logical flag for first call to root
int  FIRSTCALL_TABLEFILE_OPEN[MXTABLEFILETYPE];


// xxxxxx heading to become obsolete xxxxxxxxxxxxxxxxxxxx
int  NLINE_TABLECOMMENT ;
char LINE_TABLECOMMENT[MXLINE_TABLECOMMENT][MXCHAR_FILENAME];
// xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx

// Aug 26 2026 define possible column identifiers in table; ROW has first priority, etc...
#define VARNAME_TABLE_IDLIST { "ROW", "CID", "CCID", "SNID", "GALID", "HOSTGAL_OBJID" }
#define N_VARNAME_TABLE_IDLIST 6

// -------------------------------------
// define a few things from sntools.h so that we don't have to
// include all of sntools.h

#define SEV_FATAL  4      // must match value in sntools.h, for errmsg call

#define ICAST_L   16  // long long int (64 bits)
#define ICAST_D    8  // double
#define ICAST_F    4  // float
#define ICAST_S    3  // 2-byte short integer 
#define ICAST_I    2  // 4-byte integer 
#define ICAST_C    1  // char
#define MXCAST    20
char    CCAST_TABLEVAR[MXCAST] ;  // see TABLEVAR_INIT().

char  FILTERSTRING[MXFILTINDX] ;   // list of all filters


typedef struct {
  int N_ITEM;
  char *KEY_STRING[MXKEY_TABLE_HEADER]; // malloc as needed
  char *VAL_STRING[MXKEY_TABLE_HEADER]; // idem
  int   UPDATED[MXKEY_TABLE_HEADER];    // 1 if VAL changed by UPDATE_TABLEFILE_HEADER
  int   N_UPDATED;                      // number of updated values
  // xxx ???  int   PREPEND_READ ; 
} TABLE_HEADER_DICT_DEF ;

struct {
  int    NTABLE ;
  int    IDTABLE[MXTABLE]  ;
  char  *TBNAME[MXTABLE]    ;  // table name
  char  *PGNAME[MXTABLE]    ;   // calling-program name to write into header for provenance

  TABLE_HEADER_DICT_DEF HEADER_DICT[MXTABLE];

} SNTABLE_CREATE_INFO ;

// -------------------
// define ADDCOL struct for creating table
#define MXVAR_ADDCOL 50 // max NVAR per call to SNTABLE_ADDCOL
int  NVAR_ADDCOL_TOT ;         // Mar 2016: sum of NVAR
typedef struct {
  int  NVAR ;
  char VARLIST_ORIG[MXCHAR_VARLIST] ;  // original VARLIST before parsing
  char VARNAME[MXVAR_ADDCOL][MXCHAR_VARNAME] ;   // each VARNAME
  int  ICAST[MXVAR_ADDCOL] ;    // integer cast
  char CCAST[MXVAR_ADDCOL][4] ;    // char cast: 'C', 'I', 'F', 'D'
  int  VECTOR_FLAG[MXVAR_ADDCOL] ; // 0=scaler, 1 = vector size, 2=vector
  int  ISIZE[MXVAR_ADDCOL];        // char size, or vector size
} SNTABLE_ADDCOL_VARDEF ; 

char ADDCOL_VARLIST_LAST[MXCHAR_VARLIST];


// Oct 14 2014: define struct for storing pointers to read table
struct READTABLE_POINTERS {

  int   IFILETYPE ;      // store file type (HBOOK, ROOT, TEXT ...)
  char  TABLENAME[100];  // store name of table to read

  // Oct 30 2026: keep track of comment lines in case they need to be
  //   dumped into a merged or combined table file
  int   NLINE_TABLECOMMENT; // number of comment lines read before VARNAMES key
  char *TABLECOMMENT[MXLINE_TABLECOMMENT];

  // table-header info
  int    NVAR_TOT ; // total number of  variables
  int    NVAR_READ ; // total number to read
  char   VARNAME[MXVAR_TABLE][MXCHAR_VARNAME];   // index is NVARTOT
  int    PTRINDEX[MXVAR_TABLE];     // index is NVAR_READ

  // store pointer for each variable to read so that user can fill any cast
  int     NPTR[MXVAR_TABLE];          // number of pointers per var (9/2016)
  double     *PTRVAL_D[2][MXVAR_TABLE];      // index is NVARTOT
  float      *PTRVAL_F[2][MXVAR_TABLE];      // index is NVARTOT
  int        *PTRVAL_I[2][MXVAR_TABLE];      
  short int  *PTRVAL_S[2][MXVAR_TABLE];      
  long long int *PTRVAL_L[2][MXVAR_TABLE]; 
  char   **PTRVAL_C[2][MXVAR_TABLE];  // Aug 2013
  
  // ... or store file pointer for ascii dump
  FILE *FP_DUMP ;
  char LINEKEY_DUMP[40]; // key for reach dumped row  (e.g., 'SN: ')
  char SEPKEY_DUMP[2];   // var-separator string

  // store cast for each variable
  int    ICAST_READ[MXVAR_TABLE];   // cast read from file 
  int    ICAST_STORE[MXVAR_TABLE];  // cast to store after read

  int    MXLEN ;     // max size of PTRVAL_X arrays (for internal check)
  int    NROW;       // number of rows read from table

} READTABLE_POINTERS ;




// special struct for outlier option (8.03.2014)
#define  INDX_OUTLIER_NPTFIT  0   // sparse index for NPTFIT in FITRES+RESID
#define  INDX_OUTLIER_NOBS    0   // oidem for SNANA+EPOCHS table
#define  INDX_OUTLIER_IFILT   1   // sparse index for IFILTOBS
#define  INDX_OUTLIER_CHI2    2   // sparse index for CHI2FLUX
#define  NVAR_OUTLIER_DECODE  3

#define  OUTLIER_VARNAME_NPTFIT    "NPTFIT"
#define  OUTLIER_VARNAME_NOBS      "NOBS"
#define  OUTLIER_VARNAME_IFILT     "IFILTOBS"  
#define  OUTLIER_VARNAME_CHI2      "CHI2FLUX" 
#define  VARNAME_CUTFLAG_SNANA     "CUTFLAG_SNANA" 

// read-flags
#define OPT_SNTABLE_READ_forARRAY      1   // read to fill array in memory
#define OPT_SNTABLE_READ_forDUMP       2   // read to dump to ascii file
#define OPT_SNTABLE_READ_forOUTLIERS   3   // read to dump outlier to ascii


struct OUTLIER_INFO {
  int   USEFLAG ;
  int   IVAR[NVAR_OUTLIER_DECODE] ;
  char  VARNAME[NVAR_OUTLIER_DECODE][MXCHAR_VARNAME];

  float CUTWIN_NSIGMA[2];
  float CUTWIN_CHI2FLUX[2];

  // define stats vs. filter index; 0--> all
  int   NEP_TOT[MXFILTINDX];    // all epochs
  int   NEP_SELECT[MXFILTINDX]; // selected outliers

} OUTLIER_INFO ;


#define MXFILE_AUTOSTORE 10   // max files to autoStore 
int NFILE_AUTOSTORE ;
int NREAD_AUTOSTORE ;
struct SNTABLE_AUTOSTORE {
  int     NVAR ;
  int     IVARMAP[MXVAR_TABLE]; 
  char    VARNAME[MXVAR_TABLE][MXCHAR_VARNAME];
  int     EXIST[MXVAR_TABLE];
  int     ICAST_READ[MXVAR_TABLE] ; // cast read from file
  int     IFILETYPE ;   // indicates ROOT,,TEXT, etc ...

  int     NROW ;
  char    **CCID ;
  double  **DVAL ;
  char    ***CVAL ;

  int IROW_SEARCH[2]; // optional: IROW range to search for faster lookup

} SNTABLE_AUTOSTORE[MXFILE_AUTOSTORE] ;

// xxx ?? struct hash_table_def *hash_table_autostore[MXFILE_AUTOSTORE];



// define LASTREAD structure to speed AUTOSTORE lookup when CCID is repeated.
struct LASTREAD_AUTOSTORE  {
  int  IFILE, IROW_MATCH[2];
  char CCID[MXCHAR_CCID];
} LASTREAD_AUTOSTORE ;



// ---------------------------------------------------------------
// Nov 2026: define struct for SNTABLE_APPENDCOL tools, which append 
// entire columns to an existing table (TEXT or NPZ format).
// Call sequence:
//   SNTABLE_APPENDCOL_INIT(OPTMASK, VARNAME_ID, INPFILE, OUTFILE)
//   SNTABLE_APPENDCOL_SELECT(NVAR, VARNAME_LIST)      // optional
//   SNTABLE_APPENDCOL_HEADER(KEY, VAL)                // optional, any number
//   SNTABLE_APPENDCOL_STORE_IFILE(NLIST, IFILE_LIST)  // optional, multi-file only
//   SNTABLE_APPENDCOL_STORE_IROW(NLIST, IROW_LIST)    // optional; match on absolute row
//                                                     //   index instead of ID (see below)
//   SNTABLE_APPENDCOL_STORE('CID:C*20', NLIST, CID_LIST)  // ID column, required
//   SNTABLE_APPENDCOL_STORE('MU:D',     NLIST, MU_LIST)   // any number of columns
//   SNTABLE_APPENDCOL_EXEC()
//
#define OPTMASK_APPENDCOL_SUBSET   1  // OUTFILE has only rows in STORE'd ID list
#define OPTMASK_APPENDCOL_ALLROWS  2  // OUTFILE has all INPFILE rows; undefined -> -888
#define VAL_UNDEF_APPENDCOL     -888  

#define MXFILE_APPENDCOL     20   // max number of input files per call
#define MXCOL_APPENDCOL      200  // max number of stored columns
#define MXHDR_APPENDCOL      50   // max number of header items

typedef struct {
  bool   INIT_DONE ;     // set by INIT, cleared by EXEC 
  int    OPTMASK ;
  char   VARNAME_ID[MXCHAR_VARNAME] ; // name of row identifier column
  int    NFILE_INP ;
  char   *INPFILE[MXFILE_APPENDCOL] ; // malloc'ed
  char   OUTFILE[MXCHAR_FILENAME] ;
  int    IFILETYPE ;                  // IFILETYPE_TEXT or IFILETYPE_NPZ (same for all INPFILEs)

  // optional list of input columns to keep (in this order); NVAR_SELECT=0 -> keep all columns.
  // A selected column missing from an input file is filled with -9.
  int    NVAR_SELECT ;
  char   **VARNAME_SELECT ;           // malloc'ed

  // header-dictionary items
  int    NHDR ;
  char   *HDR_KEY[MXHDR_APPENDCOL], *HDR_VAL[MXHDR_APPENDCOL] ;  // malloc'ed

  // stored columns; arrays are NOT copied, so they must remain valid until EXEC.
  int    NLIST ;                      // number of rows in each stored array
  int    NCOL ;
  char   VARNAME[MXCOL_APPENDCOL][MXCHAR_VARNAME] ;
  int    ICAST[MXCOL_APPENDCOL] ;
  int    ISIZE[MXCOL_APPENDCOL] ;     // string length for ICAST_C
  char   TEXTFMT[MXCOL_APPENDCOL][24] ; // optional printf format for TEXT output
  void   *PTR[MXCOL_APPENDCOL] ;
  int    ICOL_ID ;                    // index of ID column in stored arrays 
  int    *IFILE_LIST ;                // optional: IFILE for each stored row (see STORE_IFILE)
  int    *IROW_LIST ;                 // optional: absolute row index of each stored row (see STORE_IROW)

} SNTABLE_APPENDCOL_DEF ;

SNTABLE_APPENDCOL_DEF SNTABLE_APPENDCOL ;

// hash table that maps (ID,IFILE) of stored rows to stored-list index 
typedef struct {
  int   NSLOT ;          // power of 2
  int   *ISLOT ;         // list index in each slot, or -1 
  char  *IDLIST ;        // flat ID array of stored rows (not owned)
  int   ISIZE ;          // length of each ID string
  int   *IFILE_LIST ;    // not owned; can be NULL
  int   *IROWMAP ;       // owned; if not NULL, match on absolute row index: IROWMAP[irow]=stored index or -1
  int   NROWMAP ;        // length of IROWMAP
  int   OWN_IDLIST ;     // 1 -> IDLIST was created here and is freed by appendcol_hash_free
} APPENDCOL_HASH_DEF ;


// generic strings for errmsg 
#define MXCHAR_MSGERR 200
char MSGERR1[MXCHAR_MSGERR+20], MSGERR2[MXCHAR_MSGERR+20] ;
char SNANA_VERSION[100] ;

#define KEYNAME_VERSION_PHOTOMETRY "VERSION_PHOTOMETRY:"
#define MXCHAR_VERSION_PHOTOMETRY MXCHAR_FILENAME*3
char SNTABLE_VERSION_PHOTOMETRY[MXCHAR_VERSION_PHOTOMETRY]; // beware it's a comma-sep list

// -------------------------------------------------
//                   FUNCTIONS
// -------------------------------------------------

#ifdef __cplusplus
extern"C" {
#endif
  void  get_SNANA_VERSION(char *SNANA_VERSION);  // defined in sntools.c
  void  set_FILTERSTRING(char *FILTERSTRING); // defined in sntools.c
  void  errmsg ( int isev, int iprompt, char *fnam, char *msg1, char *msg2 );
  void  print_banner ( const char *banner ) ;
  void  print_preAbort_banner(char *fnam);
  void  trim_blank_spaces(char *string) ;
  int   strcmp_ignoreCase(char *str1, char *str2) ;
  void  debugexit(char *string);
  void catVarList_with_comma(char *varList, char *addVarName);

  void  checkval_I(char *varname,int nval,int   *iptr,  int imin, int imax, char *callFun );
  void  checkval_F(char *varname,int nval,float *fptr,  float fmin,float fmax, char *callFun );
  void  checkval_D(char *varname,int nval,double *dptr, double dmin, double dmax, char *callFun );

  int  IGNOREFILE(char *fileName);

  void concat_callfun_plus_fnam(char *callFun, char *fnam, char *fnam_concat);

  // ------------------------------
  // functions added 4/26/2104 

  void TABLEFILE_INIT(void);
  void tablefile_init__(void);
  void TABLEFILE_INIT_VERIFY(char *FUNNAME, char *MSG) ;

  int  TABLEFILE_OPEN(char *FILENAME, char *STRINGOPT, char *callFun ); // return file type
  int  tablefile_open__(char *FILENAME, char *STRINGOPT, char *callFun);

  void TABLEFILE_CLOSE(char *FILENAME) ;
  void tablefile_close__(char *FILENAME) ;

  // xxxxxxx 10.29.2026  to become obsolete ...
  void STORE_TABLEFILE_COMMENT(char *comment) ;
  void store_tablefile_comment__(char *comment) ;
  // xxxxxxxxxxxxxxxxxxxxxxxxxxxxx

  void APPEND_TABLEFILE_HEADER(int IDTABLE, const char *KEY_STRING, char *VAL_STRING, char *callFun);
  void append_tablefile_header__(int *IDTABLE, char *KEY_STRING, char *VAL_STRING, char *callFun);

  // Dec 2026: change value of existing header key, any time before TABLEFILE_CLOSE.
  void UPDATE_TABLEFILE_HEADER(int IDTABLE, const char *KEY_STRING, char *VAL_STRING, char *callFun);
  void update_tablefile_header__(int *IDTABLE, char *KEY_STRING, char *VAL_STRING, char *callFun);

  void APPEND_READ_TABLECOMMENTS(void); 
  
  int  get_TABLEFILE_TYPE(char *FILENAME) ;

  void TABLEFILE_noFile_ABORT(char *FUNNAME, char *FILENAME) ;
  void TABLEFILE_notOpen_ABORT(char *FUNNAME, char *comment) ;
  void TABLEFILE_notCompiled_ABORT(char *FILENAME, char *FORMAT, char *ENV);

  void SNTABLE_LIST(char *FILENAME);

  void SNTABLE_DUMP_VARNAMES(char *FILENAME, char *TABLENAME); 

  int  SNTABLE_DUMP_VALUES(char *FILENAME, char *TABLENAME, 
			   int NVAR, char **VARLIST, int IVAR_NPT, 
			   FILE *FP_OUTFILE,
			   char *LINEKEY_DUMP, char *SEPKEY_DUMP );


  int  SNTABLE_DUMP_OUTLIERS(char *FILENAME, char *TABLENAME, 
			     int NVAR, char **VARLIST, int IVAR_NPT,
			     float *OUTLIER_NSIGMA, FILE *FP_OUTFILE, 
			     char *LINEKEY_DUMP, char *SEPKEY_DUMP );

  void SNTABLE_SUMMARY_OUTLIERS(void);
  bool ISTABLEVAR_IFILT(char *VARNAME);

  int  SNTABLE_NEVT  (char *FILENAME, char *TABLENAME); 
  int  sntable_nevt__(char *FILENAME, char *TABLENAME);

  void SNTABLE_VARNAMES(char *FILENAME, char *VARNAMES);

  // ---------------------
  // TABLE-write wrappers
  void SNTABLE_CREATE  (int  TableID, char *TableName, char *ProgramName, char *TextFormat) ;
  void sntable_create__(int *TableID, char *TableName, char *ProgramName, char *TextFormat) ;
  void sntable_create_npz_only__(int *TableID, char *TableName, char *ProgramName) ;

  void SNTABLE_FILL  (int  TableID) ;
  void sntable_fill__(int *TableID ) ;


  void SNTABLE_ADDCOL(int  TableID, char *BLOCK, void *PTRVAR, 
		      char *VARLIST, int USE4TEXT );
  void SNTABLE_ADDCOL_int(int  TableID, char *BLOCK, int *I_PTRVAR, 
			  char *VARLIST, int USE4TEXT );
  void SNTABLE_ADDCOL_flt(int  TableID, char *BLOCK, float *F_PTRVAR, 
			  char *VARLIST, int USE4TEXT );
  void SNTABLE_ADDCOL_dbl(int  TableID, char *BLOCK, double *D_PTRVAR, 
			  char *VARLIST, int USE4TEXT );
  void SNTABLE_ADDCOL_str(int  TableID, char *BLOCK, char *S_PTRVAR, 
			  char *VARLIST, int USE4TEXT );

  void sntable_addcol__(int *TableID, char *BLOCK, void* PTRVAR, 
			char *VARLIST, int *USE4TEXT );
  void sntable_addcol_int__(int *TableID, char *BLOCK, int *I_PTRVAR, 
			    char *VARLIST, int *USE4TEXT );
  void sntable_addcol_flt__(int *TableID, char *BLOCK, float *F_PTRVAR, 
			    char *VARLIST, int *USE4TEXT );
  void sntable_addcol_dbl__(int *TableID, char *BLOCK, double *D_PTRVAR, 
			    char *VARLIST, int *USE4TEXT );
  void sntable_addcol_str__(int *TableID, char *BLOCK, char *S_PTRVAR, 
			    char *VARLIST, int *USE4TEXT );


  void parse_ADDCOL_VARLIST(char *VARLIST,
			    SNTABLE_ADDCOL_VARDEF *ADDCOL_VARDEF); 
  void parse_TABLEVAR(char *varName_with_cast, char *varName, 
		      int *ICAST, int *VECFLAG, int *ISIZE) ;

  // prep table for reading
  int  SNTABLE_READPREP(int IFILETYPE, char *TABLENAME) ;

  int SNTABLE_READPREP_VARDEF(char *varList, void *ptr, 
			      int mxlen, int optMask );
    
  int sntable_readprep_vardef1(char *VARNAME_withCast, void *ptr, 
			       int mxlen, int vboseflag, char *varName_noCast);
  int SNTABLE_READ_EXEC(int OPTMASK);

  int  IVAR_READTABLE_POINTER(char *varName) ;
  void load_READTABLE_POINTER(int IROW, int IVAR, double DVAL, char *CVAL) ;
  void load_DUMPLINE(int OPT, char *LINE, double DVAL) ;
  void load_DUMPLINE_STR(char *LINE, char *STRING) ;

  int  get_ICAST_READTBLE_POINTER(char *varName);
  int  ICAST_for_textVar(char *varName) ;

  int get_ITABLE_SPARSE(int IDTABLE, char *FUNNAM, int OPT_ABORT );

  // - - - autoStore utility functions - - - - 
  void SNTABLE_AUTOSTORE_RESET(void);
  void sntable_autostore_reset__(void);

  int SNTABLE_AUTOSTORE_INIT(char *fileName, char *tableName, 
			     char *varList, int optMask);
  int sntable_autostore_init__(char *fileName, char *tableName, 
			       char *varList,int *optMask);

  int SNTABLE_AUTOSTORE_READ(char *CCID, char *varName, int *ISTAT, 
			      double *DVAL, char *CVAL );    // output value
  void sntable_autostore_read__(char *CCID, char *varName, int *ISTAT,
				double *DVAL, char *CVAL);  // output value
  
  void SET_AUTOSTORE_ROWRANGE(char *substring_match, char *varname);
  void set_autostore_rowrange__(char *substring_match, char *varname);

  void get_autostore_irow(int IFILE, char *CCID, bool REQUIRE_FULLMATCH, 
			  int *IROW_SEARCH, int *IROW_MATCH );
  void fetch_autostore_indices(char *varname, int *IFILE, int *IVAR);
  void fetch_autostore_ccid(int ifile, int isn, char *ccid);
  void fetch_autostore_ccid__(int *ifile, int *isn, char *ccid);

  void   SNTABLE_AUTOSTORE_malloc(int OPT, int IFILE, int IVAR);
  float  malloc_strlist(int opt, int LEN1, int LEN2, char ***strlist );

  int IVAR_VARNAME_AUTOSTORE(char *varName, int *ICAST, int *IFILE);
  int EXIST_VARNAME_AUTOSTORE(char *varName);
  int exist_varname_autostore__(char *varName);
  int NVAR_MATCH_AUTOSTORE(char *varString, char *varList);
  int  UNIQUE_AUTOSTORE_VARNAME(int IFILE, char *VARNAME);
  void GET_MINMAX_VARNAME_AUTOSTORE(char *VARNAME, double *VALMIN, double *VALMAX);
  void get_minmax_varname_autostore__(char *VARNAME, double *VALMIN, double *VALMAX);

  // histogram wrappers
  void SNHIST_INIT(int NDIM, int ID, char *TITLE, 
		   int *NBIN, double *XMIN, double *XMAX );
  void snhist_init__(int *NDIM, int *ID, char *TITLE,
		     int *NBIN, double *XMIN, double *XMAX );

  void SNHIST_FILL(int NDIM, int ID, double *VALUE, double WGT);
  void snhist_fill__(int *NDIM, int *ID, double *VALUE, double *WGT);

  // hist-read
  void SNHIST_RDBINS(int NDIM, int ID, char *CTIT, int *NBIN,
		     double *XMIN, double *XMAX);
  void snhist_rdbins__(int *NDIM, int *ID, char *CTIT, int *NBIN,
		       double *XMIN, double *XMAX);

  void SNHIST_RDCONT(int NDIM, int ID, int NRDBIN, double *CONTENTS);
  void snhist_rdcont__(int *NDIM, int *ID, int *NRDBIN, double *CONTENTS);

  // output-directory wrappers
  
  void MAKEDIR_OUTPUT(char *CCID, int CID ) ;
  void makedir_output__(char *CCID, int *CID ) ;
  
  void CDTOPDIR_OUTPUT(int VBOSE) ;
  void cdtopdir_output__ (int *VOBSE) ;


  // generic string utility; used by sntools_table_root.c
  char *replace_str(char *st, const char *orig, const char *repl) ;
  

  // ---- APPENDCOL tools (Nov 2026)
  void SNTABLE_APPENDCOL_INIT(int OPTMASK, char *VARNAME_ID, char *INPFILE, char *OUTFILE);
  void SNTABLE_APPENDCOL_SELECT(int NVAR, char **VARNAME_LIST);
  void SNTABLE_APPENDCOL_HEADER(const char *KEY, const char *VAL);
  void SNTABLE_APPENDCOL_STORE_IFILE(int NLIST, int *IFILE_LIST);
  void SNTABLE_APPENDCOL_STORE_IROW(int NLIST, int *IROW_LIST);
  void SNTABLE_APPENDCOL_STORE(char *VARDEF, int NLIST, void *PTRLIST);
  void SNTABLE_APPENDCOL_STORE_FMT(char *VARDEF, char *TEXTFMT, int NLIST, void *PTRLIST);
  void SNTABLE_APPENDCOL_EXEC(void);

  // utilities used by format-specific EXEC functions
  void appendcol_hash_init(APPENDCOL_HASH_DEF *H);
  int  appendcol_hash_find(APPENDCOL_HASH_DEF *H, char *ID, int IFILE, int IROW_ABS);
  void appendcol_hash_free(APPENDCOL_HASH_DEF *H);
  void appendcol_get_idstring(int ICAST, void *ptr, int isize, int irow, char *ID);
  int  appendcol_check_stored(char *fnam);
  void appendcol_print_stats(int NROW_INP, int NROW_OUT, int NMATCH, int NLIST_UNMATCHED);
  void appendcol_replaced_index(int NVAR, char **VARNAME_LIST, int *ICOL_REPLACE, int *IS_APPENDED);

  void SNTABLE_APPENDCOL_EXEC_TEXT(void);   // in sntools_table_text.c
  void SNTABLE_APPENDCOL_EXEC_NPZ(void);    // in sntools_table_npz.c
  void npz_table_putcol (int h, int icol, void *ptr, size_t nrow); // write full column

  // --- npz functions ---
  int read_npz_covmat(char *npz_file, double *array1d);
  int read_npz_factorized(char *npz_file, double **diag, double **U, int *K);
  int get_npz_filetype(char *npz_file);

  // ---- table writer (buffered, spilled to compressed temp files, zipped at close)
  int  npz_table_create (char *fileName);
  int  npz_table_addcol (int h, char *varName, int icast, int strlen_max);
  void npz_table_append (int h, int icol, void *ptr);
  void npz_table_endrow (int h);     // call once per row; triggers flush every NFLUSH rows
  void npz_table_close  (int h);

  // --- ISFILE_xxx functions
  int ISFILE_ROOT(char *fileName);
  int ISFILE_TEXT(char *fileName);
  int ISFILE_NPZ (char *fileName);
				 
#ifdef __cplusplus
}          
#endif


// END
