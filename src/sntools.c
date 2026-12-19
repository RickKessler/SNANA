// sntools.c
// General tools for snana codes.

#include "sntools.h"
#include "sntools_spectrograph.h" 
#include "sntools_data.h"
#include "sntools_table.h"

#include <sys/types.h>
#include <sys/stat.h>
#include <float.h>   // LDBL_MANT_DIG for strtod_fast

#include <gsl/gsl_sf_gamma.h>
#include <gsl/gsl_sort.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_cblas.h>

#include <gsl/gsl_rng.h>      // for Poisson generator
#include <gsl/gsl_randist.h>  // idem

#include "eispack.h"
#include "eispack.c"

int DEBUG_HOSTGALz ;

/*********************************************************
**********************************************************

               Utilities for SN Analysis
            (see declarations in sntools.h)

**********************************************************
**********************************************************/

void system_pmap(char *code_name, char *call_fun) {
  char cmd[100];
  printf("\n xxx Function %s calling unix pmap :\n", call_fun);
  fflush(stdout);
  sprintf(cmd,"pmap `pidof %s` | tail -1", code_name );
  int istat = system(cmd);
  (void)istat;
  printf("\n");
  fflush(stdout);
}

void  print_cputime(time_t t0, char *key_cputime, char *unit_time, int nevt) {

  // Created July 15 2023
  // utility to print elapsed time since t0, along with comment.

  time_t t = time(NULL);
  double dt = t - t0;
  double scale = 1.0 ;
  char fnam[] = "print_elapsed_time" ;

  // ----------- BEGIN ----------
  
  if ( strcmp(unit_time,UNIT_TIME_SECOND) == 0 ) 
    { scale = 1.0 ; }
  else if ( strcmp(unit_time,UNIT_TIME_MINUTE) == 0 ) 
    { scale = 1.0/60.0 ; }
  else if ( strcmp(unit_time,UNIT_TIME_HOUR) == 0 ) 
    { scale = 1.0/3600.0 ; }
  else {
    sprintf(c1err,"Invalid unit_time = '%s' ", unit_time);
    sprintf(c2err,"Valid units: %s  %s  %s", 
	    UNIT_TIME_SECOND, UNIT_TIME_MINUTE, UNIT_TIME_HOUR);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);    
  }

  dt *= scale;

  // check option to report time per event
  char msg[100];
  double rate = 0.0 ;
  if ( strstr(key_cputime,"RATE") !=NULL ) {
    if ( dt > 0.0 )  { rate = (double)nevt / dt ; }
    sprintf(msg,"%-20s = %.3f %s^-1", key_cputime, rate, unit_time);
  }
  else {
    sprintf(msg,"%-20s = %.3f %s", key_cputime, dt, unit_time);
  }
  printf("\t %s\n", msg);
  fflush(stdout);

  return ;

} // end print_cputime

void print_cputime__(long long int *t0, char *comment, char *unit, int *nevt) {
  print_cputime(*t0, comment, unit, *nevt);
} // end print_cputime__



void print_elapsed_time(time_t t0, char *comment, char *unit_time) {

  // Created July 15 2023
  // utility to print elapsed time since t0, along with comment.

  time_t t = time(NULL);
  double dt = t - t0;
  double scale = 1.0 ;
  char fnam[] = "print_elapsed_time" ;

  // ----------- BEGIN ----------
  
  if ( strcmp(unit_time,UNIT_TIME_SECOND) == 0 ) 
    { scale = 1.0 ; }
  else if ( strcmp(unit_time,UNIT_TIME_MINUTE) == 0 ) 
    { scale = 1.0/60.0 ; }
  else if ( strcmp(unit_time,UNIT_TIME_HOUR) == 0 ) 
    { scale = 1.0/3600.0 ; }
  else {
    sprintf(c1err,"Invalid unit_time = '%s' ", unit_time);
    sprintf(c2err,"Valid units: %s  %s  %s", 
	    UNIT_TIME_SECOND, UNIT_TIME_MINUTE, UNIT_TIME_HOUR);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);    
  }

  dt *= scale;

  char msg[100];
  if ( scale == 1.0 ) 
    { sprintf(msg,"Elapsed time = %8.1f %s for: %s", dt, unit_time, comment); }
  else
    { sprintf(msg,"Elapsed time = %.3f %s for: %s", dt, unit_time, comment); }

  printf("\t %s\n", msg);
  fflush(stdout);

  return ;

} // end print_elapsed_time

double pressure_atmos(double h) {
  // Created Jun 2023 by R.Kessler
  // Return atmos pressu (mm Hg) at height = h (meters).
  // Grab formula from Enginnering toolbox featuring an Etsy ad, 
  // so be careful.
  double P_0 = 760.0; // pressure at sea level, mm Hg
  double P, tmp, EXPON = 5.25588 ;
  tmp = (1 - h*2.25577E-5);
  P = P_0 * pow(tmp,EXPON);
  return P;
}

void load_PySEDMODEL_CHOICE_LIST(void) {
  // May 2023:
  // Moved from genmag_PySEDMODEL.c so that it is available
  // to analysis codes (as well as sim)

  int N=0;
  char fnam[] = "load_PySEDMODEL_CHOICE_LIST" ;

  // generic utility to store all possible PySEDMODEL names.
  // Used by sim, parsing, etc ...
  sprintf(PySEDMODEL_CHOICE_LIST[N], "%s", MODEL_NAME_BYOSED ); N++ ;
  sprintf(PySEDMODEL_CHOICE_LIST[N], "%s", MODEL_NAME_SNEMO  ); N++ ;
  sprintf(PySEDMODEL_CHOICE_LIST[N], "%s", MODEL_NAME_PYBAYESN ); N++ ;
  sprintf(PySEDMODEL_CHOICE_LIST[N], "%s", MODEL_NAME_AGN    ); N++ ;

  if ( N != NCHOICE_PySEDMODEL ) {
    sprintf(c1err,"Expected %d PySEDMODEL choices", NCHOICE_PySEDMODEL);
    sprintf(c2err,"but loaded %d", N);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
  }

  return ;

} // end load_PySEDMODEL_CHOICE_LIST

// ==================================================
double smooth_stepfun(double sep, double sepmax) {

  // Translated from fortran, Nov 2022
  //
  // Define smooth function that goes from 0 to 1 between
  // -SEPMAX and SEPMAX, and returns 0.5 at SEP=0.
  // Return value of function at SEP.
  // Function is atan.
  //
  // Example with sepmax = 1.0:
  //  sep    stepfun
  //  -0.8  0.00839108
  //  -0.3  0.0754808
  //  -0.1  0.233063
  //   0.0  0.5
  //   0.1  0.766937
  //   0.3  0.924519
  //   0.8  0.991609
  //
  double tau, stepfun = 0.5;
  //  char fnam[] = "smooth_stepfun" ;

  // --------------- BEGIN -------------
  
  if ( sep > sepmax ) 
    { stepfun = 1.0 ; }
  else if ( sep < -sepmax ) 
    { stepfun = 0.0; }
  else {
    tau = 0.1 * sepmax;
    stepfun  = 0.5 * (1. + atan(sep/tau)/atan(sepmax/tau) ) ;
  }

  return stepfun ;

} // end smooth_stepfun


// ==================================================
unsigned long long int hash(const char *word) {

  // convert string to hash integer (from AI/web, so beware)

  unsigned long long int hash = 0;
  unsigned int c; // Use unsigned int for character values to avoid undefined behavior
  int prime = 293; // 31;

  for (size_t i = 0; word[i] != '\0'; i++) {
    c = (unsigned char)word[i]; // Cast to unsigned char to avoid potential undefined behavior with signed chars
    // This is a simple hash combining current hash value with character value, multiplied by 31
    hash = prime * hash + c;
  }

  // Optional: If you need to fit the hash into a specific table size,
  // apply the modulo operation here. For example, for a hash table of size SIZE:
  // return hash % SIZE;

  return hash; // Return the calculated hash value
}


// =====================================
int match_cidlist_init(char *fileName, int *OPTMASK, char *varList_store) {

  // Created June 2021
  //
  // if fileName == "", init hash table and return.
  //
  // OPTMASK += 2: use CID_IDSURVEY  for matching, else CID
  // OPTMASK += 3: use _FIELD        for matching, else CID
  //    WARNING: returned OPTMASK value is changed if 
  //             IDSURVEY doesnt exist.
  //
  // Matching string options are :
  //    OPTMASK=1 -> CID                  
  //    OPTMASK=3 -> CID_IDSURVEY    (handles duplicate CIDs in different surveys)
  //    OPTMASK=5 -> CID_FIELD           
  //    OPTMASK=7 -> CID_IDSURVEY_FIELD    <<<=== recommended
  //
  // OPTMASK += 8 -> this is first file, so reset AUTOSTORE
  //
  // varList_store : optional comma-sep list of variables to store,
  //                 to be retreived later for any SNID.
  //
  // If fileName has a dot, read CID list from file;
  // else read comma or space sep list of CIDs from string.
  // File can be FITRES format with VARNAMES key, or a plain list.
  // Use hash table for fast access.
  // After calling this function, do matching with
  //   match = match_cidlist_exec(cid);
  //
  // Function returns number of stored CIDs.
  //
  // Jan 2025: allow double or char strings; see ICAST
  // Feb 24 2025: new OPTMASK += 4 option to match on FIELD.
  //
  // Jun 17 2025: 
  //   + shift OPTMASK bits so that OPTMASK=1 for CID only and not OPTMASK=0.
  //   + for IS_FILE, check presence of '/' in addition to DOT.
  //
  // Nov 2026: if fileName is NPZ format (ISFILE_NPZ), treat as table.
  //
  // Oct 20 2025: 
  //    MXCHAR_LINE -> 2000 (was 400) for SN-unite that uses some filter-dependent entries.
  
  //  int  OPTMASK_CID      = 1;
  int  OPTMASK_IDSURVEY = 2;
  int  OPTMASK_FIELD    = 4;

  bool IS_FILE = ( strstr(fileName,DOT) != NULL || ( strstr(fileName,"/") != NULL ) ) ;
  bool IS_NPZ             = ( IS_FILE && ISFILE_NPZ(fileName) ); // Nov 2026
  bool USE_IDSURVEY       = ( *OPTMASK & OPTMASK_IDSURVEY );
  bool USE_FIELD          = ( *OPTMASK & OPTMASK_FIELD    ); // feb 24 2025
  bool FIRST_FILE         = ( *OPTMASK & 8 );
  //  bool REFAC              = ( *OPTMASK & 64 );
  char VARNAME_IDSURVEY[] = "IDSURVEY";
  char VARNAME_FIELD[]    = "FIELD";

  bool FORMAT_TABLE = false ; // FITRES table format
  bool FORMAT_NONE  = false ; // cid list with no format

  int  colnum_idsurvey, colnum_field;
  int  NCID, NWD, isn, iwd, MSKOPT = -9 ;
  int  langC = LANGFLAG_PARSE_WORDS_C ;
  int  ILIST = 0, OPT_AUTOSTORE ;
  double DVAL;  char *CVAL;
  int  LDMP = 0 ;
  char CCID[MXCHAR_CCID], STRINGID[100], ctmp[60], STRING_MATCH[60] ;
  char fnam[] = "match_cidlist_init";

  // ------------- BEGIN ------------

  if ( LDMP ) {
    printf(" xxx ---------------------------------------------- \n") ;
    printf(" xxx %s: fileName = '%s' \n", fnam, fileName);
    printf(" xxx %s: IS_FILE  =  %d  \n", fnam, IS_FILE);
    printf(" xxx %s: OPTMASK  =  %d  \n", fnam, *OPTMASK);
    fflush(stdout);
  }

  // construct comment STRING_MATCH to print below
  sprintf(STRING_MATCH,"CID");
  if ( USE_IDSURVEY ) { strcat(STRING_MATCH,"_IDSURVEY"); }
  if ( USE_FIELD    ) { strcat(STRING_MATCH,"_FIELD"); }

  // init hash table
  if ( strlen(fileName) == 0 )  { 
    match_cid_hash("",-1,0);  
    HASH_STORAGE.NVAR = 0;
    SNTABLE_AUTOSTORE_RESET();  // May 2022
    return 0; 
  }


  ENVreplace(fileName,fnam,1);

  // for input file, figure out format. If FITRES format,
  // check for IDSURVEY column to match by CID_IDSURVEY.
  if ( IS_FILE && IS_NPZ ) {
    // Nov 2026: NPZ file is always a table; cannot probe it as text.
    // Existence of IDSURVEY & FIELD columns is checked below,
    // after SNTABLE_AUTOSTORE_INIT.
    if ( access(fileName,F_OK) != 0 ) {
      sprintf(c1err,"Requested CID-match table does not exist.");
      sprintf(c2err,"Check file %s", fileName);
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
    }
    colnum_idsurvey = colnum_field = 0 ;
    FORMAT_TABLE = true;
    FORMAT_NONE  = false;
  }
  else if ( IS_FILE ) { 
    // ERROR codes: 
    //   colnum = -1 => file does not exist
    //   colnum = -2 => VARNAMES key does not exist
    //   colnum = -3 => VARNAMES key exists, but *varname not found.

    colnum_idsurvey = colnum_in_table(fileName, VARNAME_IDSURVEY);
    colnum_field    = colnum_in_table(fileName, VARNAME_FIELD); 
    
    // if there is no IDSURVEY column, disable user's request 
    // to use IDSURVEY.
    if ( USE_IDSURVEY && colnum_idsurvey < 0 ) 
      { *OPTMASK -= OPTMASK_IDSURVEY;  USE_IDSURVEY = false; }

    if ( USE_FIELD && colnum_field < 0 ) 
      { *OPTMASK -= OPTMASK_FIELD;  USE_FIELD = false; } 

    if ( colnum_idsurvey == -1 ) { 
      sprintf(c1err,"Requested CID-match table does not exist.");
      sprintf(c2err,"Check file %s", fileName);
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
    } 

    FORMAT_TABLE = ( colnum_idsurvey == -3 || colnum_idsurvey >= 0); 
    FORMAT_NONE  = !FORMAT_TABLE ;

  }
  else {
    // parse string
    MSKOPT  = MSKOPT_PARSE_WORDS_STRING + MSKOPT_PARSE_WORDS_IGNORECOMMA ;
    NCID    = store_PARSE_WORDS(MSKOPT,fileName, fnam);
    for(iwd = 0; iwd < NCID; iwd++ ) {
      get_PARSE_WORD(langC, iwd, CCID, fnam );
      match_cid_hash(CCID, ILIST, iwd);
    }
    goto DONE ;
  }

  if ( LDMP ) {
    printf(" xxx %s: FORMAT_TABLE = %d  COLNUM_[IDSURVEY,FIELD] = %d, %d\n", 
	   fnam, FORMAT_TABLE, colnum_idsurvey, colnum_field ); 
    fflush(stdout);
  }

  // - - - - - - - -
  // if we get here, read file with appropriate format

  int  GZIPFLAG,  IDSURVEY, IFILE=0, istr ;
  FILE *fp;
  NCID = 0;
  MSKOPT  = MSKOPT_PARSE_WORDS_STRING ;

  // Juj 26 2025 : define list of invalid symbols in a CID name
#define N_CID_SUBSTRING_INVALID 3
  char *substr;
  char CID_SUBSTRING_INVALID_LIST[N_CID_SUBSTRING_INVALID][12] = 
    { ":", ",", "=" } ;

  // if unformatted, do brute-force read of each CID
  if ( FORMAT_NONE ) {
    int MXCHAR_LINE = MXCHARLINE_PARSE_WORDS; // expand for SN-unite and filter-dependent entries
    char *tmpLine = (char*) malloc( MXCHAR_LINE * sizeof(char)) ;
    int len_tmp ;

    fp  = open_TEXTgz(fileName, "rt", 0, &GZIPFLAG, fnam);

    while ( fgets(tmpLine,MXCHAR_LINE,fp) ) {
      if ( tmpLine[0] == '#' ) { continue ; }

      len_tmp = strlen(tmpLine);
      if ( len_tmp > MXCHAR_LINE - 5 ) {
	print_preAbort_banner(fnam);
	printf("\n unformatted line triggering abort: \n%s\n", tmpLine);
	sprintf(c1err,"length of line likely exceeds bound of %d", MXCHAR_LINE);
	sprintf(c2err,"Check file %s", fileName);
	errmsg(SEV_FATAL, 0, fnam, c1err, c2err);	
      }

      // parse words on this line  
      NWD = store_PARSE_WORDS(MSKOPT,tmpLine, fnam);
      if ( NWD == 0 ) { continue ; }

      // loop over words on this line     
      for ( iwd = 0; iwd < NWD; iwd++ ) {
	get_PARSE_WORD(langC, iwd, CCID, fnam );
	match_cid_hash(CCID, ILIST, NCID);
	NCID++ ;

	for( istr = 0; istr < N_CID_SUBSTRING_INVALID; istr++ ) {
	  substr = CID_SUBSTRING_INVALID_LIST[istr];
	  if ( strstr(CCID,substr) != NULL ) {
	    sprintf(c1err,"cid string = '%s'  contains invalid substring '%s' ", CCID, substr);
	    sprintf(c2err,"Check cid-select file %s", fileName);
	    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
	  }
	}

      } // end loop over CIDs on line
    } // end loop over lines in file

    fclose(fp);
    free(tmpLine);
  } // end FORMAT_NONE


  // - - - - - - - - - - - 
  if ( FORMAT_TABLE ) {
    OPT_AUTOSTORE = 1+4; // 1=print each var; 4=append next file
    if ( FIRST_FILE ) { SNTABLE_AUTOSTORE_RESET(); }

    NCID = SNTABLE_AUTOSTORE_INIT(fileName,"CIDLIST", "ALL", OPT_AUTOSTORE);
    
    if ( IFILE == 0 ) {
      printf("\n %s: store hash table to match %s list.\n", fnam, STRING_MATCH);
      fflush(stdout);
    }

    int ifile, IVAR_IDSURVEY=-9, IVAR_FIELD=-9, ISNOFF = 0;
    int ivar, NVAR=0, IVAR_TABLE, ICAST, IFILE_IDSURVEY, IFILE_FIELD, IFILE_TABLE;
    char *ptr_varname;

    // get isn offset to allow for multiple cid_select files
    for(ifile=0; ifile < NFILE_AUTOSTORE-1; ifile++ ) 
      { ISNOFF += SNTABLE_AUTOSTORE[ifile].NROW; }
    
    // current IFILE file index
    IFILE = NFILE_AUTOSTORE-1 ;

    // NPZ: disable IDSURVEY/FIELD matching if column is missing
    // (text files were checked above using colnum_in_table)
    if ( IS_NPZ ) {
      int icast_tmp, ifile_tmp;
      if ( USE_IDSURVEY &&
	   IVAR_VARNAME_AUTOSTORE(VARNAME_IDSURVEY,&icast_tmp,&ifile_tmp) < 0 )
	{ *OPTMASK -= OPTMASK_IDSURVEY;  USE_IDSURVEY = false; }
      if ( USE_FIELD &&
	   IVAR_VARNAME_AUTOSTORE(VARNAME_FIELD,&icast_tmp,&ifile_tmp) < 0 )
	{ *OPTMASK -= OPTMASK_FIELD;  USE_FIELD = false; }
    }

    // get column index for IDSURVEY & FIELD
    if ( USE_IDSURVEY ) 
      { IVAR_IDSURVEY = IVAR_VARNAME_AUTOSTORE(VARNAME_IDSURVEY, &ICAST, &IFILE_IDSURVEY); }

    if ( USE_FIELD ) 
      { IVAR_FIELD = IVAR_VARNAME_AUTOSTORE(VARNAME_FIELD, &ICAST, &IFILE_FIELD ); }

    // check for additional columns to store (Apr 29 2022)
    if ( !IGNOREFILE(varList_store) ) {
      if ( IFILE == 0 ) {
	parse_commaSepList(fnam, varList_store, 20,60, 
			   &HASH_STORAGE.NVAR, &HASH_STORAGE.VARNAME_LIST);
	NVAR = HASH_STORAGE.NVAR ;
	malloc_HASH_STORAGE(NVAR);
	
	for(ivar=0; ivar < NVAR; ivar++ ) {
	  ptr_varname = HASH_STORAGE.VARNAME_LIST[ivar] ;
	  IVAR_TABLE  = IVAR_VARNAME_AUTOSTORE(ptr_varname, &ICAST, &IFILE_TABLE);
	  HASH_STORAGE.IVAR_TABLE[ivar] = IVAR_TABLE ;
	  if ( IVAR_TABLE >= 0 ) {
	    malloc_HASH_STORAGE2(ivar, ptr_varname, ICAST, NCID, 0);
	  }
	  else {
	    printf("\t Could not find %12s for CID hash table "
		   " (IVAR_TABLE=%d)\n", ptr_varname, IVAR_TABLE);
	  }
	  fflush(stdout);
	}
      } // end of 1st file init
      else {
	// additional files ...
	NVAR = HASH_STORAGE.NVAR ;
	// beware: realloc is not tested ...
        for(ivar=0; ivar < NVAR; ivar++ ) {
	  ptr_varname = HASH_STORAGE.VARNAME_LIST[ivar] ;  // bug fix May 8 2025
	  IVAR_TABLE  = IVAR_VARNAME_AUTOSTORE(ptr_varname, &ICAST, &IFILE_TABLE);
	  if ( IVAR_TABLE >= 0 ) {
	    malloc_HASH_STORAGE2(ivar, ptr_varname, ICAST, NCID, ISNOFF);
	  }
	}  
      }

    } // end varList_store

    
    for(isn=0; isn < NCID; isn++ ) {

      // construct matching STRINGID based on match options
      sprintf(CCID,"%s", SNTABLE_AUTOSTORE[IFILE].CCID[isn]);
      sprintf(STRINGID,"%s", CCID); 

      if ( USE_IDSURVEY ) {
	DVAL     = SNTABLE_AUTOSTORE[IFILE].DVAL[IVAR_IDSURVEY][isn];
	IDSURVEY = (int)DVAL ;
	sprintf(ctmp, "_%d", IDSURVEY);
	strcat(STRINGID, ctmp);
      }

      if ( USE_FIELD ) {
	CVAL     = SNTABLE_AUTOSTORE[IFILE].CVAL[IVAR_FIELD][isn];
	sprintf(ctmp, "_%s", CVAL);
	strcat(STRINGID, ctmp);
      }
      
      match_cid_hash(STRINGID, ILIST, ISNOFF+isn);
      
      // check option to store extra columns of info
      for(ivar=0; ivar < NVAR; ivar++ ) {
	IVAR_TABLE = HASH_STORAGE.IVAR_TABLE[ivar];
	ICAST      = HASH_STORAGE.ICAST[ivar];
	if ( IVAR_TABLE >= 0 ) { 

	  if ( ICAST == ICAST_C ) {
	    HASH_STORAGE.STR_LIST[ivar][ISNOFF+isn] =
	      SNTABLE_AUTOSTORE[IFILE].CVAL[IVAR_TABLE][isn];
	  }
	  else {
	    DVAL  = SNTABLE_AUTOSTORE[IFILE].DVAL[IVAR_TABLE][isn];
	    HASH_STORAGE.VAL_LIST[ivar][ISNOFF+isn] = DVAL ;
	  }
	}
      }

    } // end isn loop over sn

    //    printf(" xxx %s: NCID = %d \n", fnam, NCID);
    // debugexit(fnam); // xxxxxx

  } // end FORMAT_TABLE

 DONE:
  if ( LDMP ) {
    printf(" xxx %s: done with NCID=%d \n",  fnam, NCID );
    printf(" xxx ------------------------------------------------------ \n");
    fflush(stdout);
  }

  // - - - - -
  SNTABLE_AUTOSTORE_RESET(); // Sep 2026

  return NCID ;

} // end match_cidlist_init

// ==================================
void malloc_HASH_STORAGE(int NVAR) {

  // Created Jan 2025
  // One time malloc for NVAR variables
  
  int MEMD    = NVAR * sizeof(double*) ;
  int MEMI    = NVAR * sizeof(int   *) ;  
  int MEMC    = NVAR * sizeof(char **) ;
  //  int MEMC1   = 40   * sizeof(char  *) ;
  //  char fnam[] = "malloc_HASH_STORAGE" ;
  
  // --------- BEGIN --------

  HASH_STORAGE.VAL_LIST   = (double**)malloc(MEMD);
  HASH_STORAGE.STR_LIST   = (char ***)malloc(MEMC);
  HASH_STORAGE.IVAR_TABLE = (int   * )malloc(MEMI);
  HASH_STORAGE.ICAST      = (int   * )malloc(MEMI);  

  return;
} // end malloc_HASH_STORAGE


void malloc_HASH_STORAGE2(int IVAR, char *VARNAME, int ICAST, int NCID, int ISNOFF) {

  // Created Jan 2025
  // malloc NCID elements for element IVAR of HASH_STORAGE.
  // Use ICAST to determine storing dobule VAL_LIST or char STR_LIST.
  // If ISNOFF > 0, use realloc.
  // VARNAME is for diagnostic print.

  int MEMD  = (NCID+ISNOFF) * sizeof(double);
  int MEMC  = (NCID+ISNOFF) * sizeof(char *);
  int MEMC2 = 40 * sizeof(char);
  int i;
  int LDMP =  0 ;
  char fnam[] = "malloc_HASH_STORAGE2";

  // --------- BEGIN ---------

  if ( LDMP ) {
    printf(" xxx %s: IVAR=%d for %s  ICAST=%d  NCID=%d  ISNOFF=%d \n",
	   fnam, IVAR, VARNAME, ICAST, NCID, ISNOFF); fflush(stdout);
  }
  
  printf("\t store %12s with CID hash table (cast=%c)\n",
	 VARNAME, CCAST_TABLEVAR[ICAST] );

  HASH_STORAGE.ICAST[IVAR] = ICAST;
  
  if ( ISNOFF == 0 ) {
    if ( ICAST == ICAST_C ) {
      HASH_STORAGE.STR_LIST[IVAR] = (char**)malloc(MEMC);
      for(i=0; i < NCID; i++ ) { HASH_STORAGE.STR_LIST[IVAR][i] = (char*)malloc(MEMC2); }
    }
    else {
      HASH_STORAGE.VAL_LIST[IVAR] = (double*)malloc(MEMD);
    }
  }
  else {
    // append array using realloc
    if ( ICAST == ICAST_C ) {
      HASH_STORAGE.STR_LIST[IVAR] =
	(char**)realloc(HASH_STORAGE.STR_LIST[IVAR], MEMC);
      for(i=NCID; i < NCID+ISNOFF; i++ )
	{ HASH_STORAGE.STR_LIST[IVAR][i] = (char*)malloc(MEMC2); }
    }
    else {
      HASH_STORAGE.VAL_LIST[IVAR] = 
	(double*)realloc(HASH_STORAGE.VAL_LIST[IVAR],MEMD);
    }
  }

  fflush(stdout);
  return;
  
} // end malloc_HASH_STORAGE2

int match_cidlist_exec(char *cid) {
  // Created June 2021
  // Return isn0 index if input cid is on ILIST=0 that was
  // read in match_cidlist_init().
  // Apr 03 2022: replace function bool with int to return isn0
  //        instead of returning bool match=(isn0>0);
  
  int  isn0, ILIST = 1;
  int  LDMP   = 0; // ( strstr(cid,"100026") != NULL ) ;
  char fnam[] = "match_cidlist_exec";  (void)fnam;

  // ------------- BEGIN --------------
  isn0  = match_cid_hash(cid, ILIST, -1);

  if ( LDMP ) {
    printf(" xxx %s: cid = '%s' -> isn0 = %d \n", fnam, cid, isn0 );
    debugexit(fnam);
  }

  return isn0 ;
} // end match_cidlist_exec


void match_cidlist_parval(int isn_match, char *varName, int abort_flag,
			  double *DVAL, char *CVAL ) {
  
  // Created Apr 29 2022 
  // return table value corresponding to isn_match (from hash table)
  // and *varName column name.
  //
  // Inputs:
  //   isn_match : sparse SN row in table
  //   varName   : name of column in table
  //   abort_flag = 1 -> abort on missing varName
  //   abort_flag = 0 -> return NULLVAL in missing varName
  //
  // Outputs:
  //   *DVAL:  double precision value (if not a string)
  //   *CVAL:  char value for string
  //
  // Jan 2025: refactor to return DVAL and CVAL args to allow for
  //           double or string valiue. 
  //           User needs to know which output arg to use.
  //
  
  int  IVAR_TABLE, ivar, ICAST, NVAR = HASH_STORAGE.NVAR;
  bool FOUND_VAR = false ;
  char *ptr_varName;
  double DVAL_MISSING = -9999.0 ;
  char fnam[] = "match_cidlist_parval";

  // ---------- BEGIN --------------

  *DVAL = DVAL_MISSING;
  CVAL[0] = 0 ;
  
  for(ivar=0; ivar < NVAR; ivar++ ) {
    IVAR_TABLE  = HASH_STORAGE.IVAR_TABLE[ivar];
    ICAST       = HASH_STORAGE.ICAST[ivar];    
    if ( IVAR_TABLE >= 0 ) {
      ptr_varName = HASH_STORAGE.VARNAME_LIST[ivar];
      if ( strcmp(varName,ptr_varName) == 0 ) {
	FOUND_VAR = true;
	
	if ( ICAST == ICAST_C ) {
	  sprintf(CVAL,"%s", HASH_STORAGE.STR_LIST[ivar][isn_match]);
	}
	else {
	  *DVAL = HASH_STORAGE.VAL_LIST[ivar][isn_match];
	}

	return;
      }
    }
  }

  // check option to abort on missing var
  if ( !FOUND_VAR && abort_flag > 0 ) {
    // if we get here, abort on error.
    print_preAbort_banner(fnam);
    for(ivar=0; ivar<NVAR; ivar++ ) {
      ptr_varName = HASH_STORAGE.VARNAME_LIST[ivar];
      printf("\t Valid HASH_STORAGE varName: %s \n", ptr_varName);
    }
    sprintf(c1err,"Invalid HASH_STORAGE varName = %s", varName);
    sprintf(c2err,"in CID match table.");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
  }

  return ;

} // end match_cidlist_parval


int match_cidlist_init__(char *fileName, int *OPTMASK, char *varList_store) 
{ return match_cidlist_init(fileName, OPTMASK, varList_store); }

int match_cidlist_exec__(char *cid) 
{ return match_cidlist_exec(cid); }

void match_cidlist_parval__(int *isn_match, char *varName, int *abort_flag,
			    double *DVAL, char *CVAL) 
{  match_cidlist_parval(*isn_match, varName, *abort_flag, DVAL, CVAL); }

// ******************************************
#include "uthash.h"
// Jun 2021: define stuff for hash table; used to match CID lists.
typedef struct hash_table_def {
  int id;                      // key 
  char name[2*MXCHAR_CCID];    // array size is max length of CID
  UT_hash_handle hh;           // makes this structure hashable 
} hash_table_def ;
//struct hash_table_def *hash_table_users = NULL; 
hash_table_def *hash_table_users = NULL; 




int match_cid_hash(char *ccid, int ilist, int isn) {

  // Created Jun 2021
  // Use hash table to speed cid matching.             
  // Inputs:           
  //   ilist = 0 for original list;   1,2,3 for additional lists to match
  //   isn   = current SN index                 
  //                                                      
  // Function returns isn index for ilist=0
  // If there is no match, return -9.

  int isn0 = -9;
  struct hash_table_def *s, *tmp;
  char fnam[] = "match_cid_hash" ;  (void)fnam ;

  // ---------------- BEGIN ---------------


  if ( ilist < 0 ) {
    /* free the hash table contents */
    HASH_ITER(hh, hash_table_users, s, tmp) {
      HASH_DEL(hash_table_users, s);
      free(s);
    }
    return(-1);
  }

  if ( ilist == 0 ) {
    // create hash table        
    s     = malloc(sizeof(struct hash_table_def));
    s->id = isn;
    strcpy(s->name, ccid);
    HASH_ADD_STR( hash_table_users, name, s );
    return(isn) ;
  }
  
  // if we get here, match input ccid to ilist=0               
  HASH_FIND_STR( hash_table_users, ccid, s);
  if ( s ) {  isn0 = s->id; }
  
  return isn0;

} // end match_cid_hash

int match_cid_hash__(char *cid, int *ilist, int *isn) {
  int isn0 = match_cid_hash(cid, *ilist, *isn);
  return(isn0);
}

// =================================================
// Feb 2021: functions to mimic python dictionary; func(string) = val
void init_string_dict(STRING_DICT_DEF *DICT, char *NAME, int MAXITEM) {

  // init dictionary with a few things.
  int i;

  sprintf(DICT->NAME, "%s", NAME);
  DICT->N_ITEM     = 0;
  DICT->MAX_ITEM   = MAXITEM ;
  DICT->VALUE_LIST = (double*) malloc( MAXITEM * sizeof(double) );

  DICT->STRING_LIST = (char**) malloc( MAXITEM * sizeof(char*) );
  for(i=0; i < MAXITEM; i++ ) {
    DICT->STRING_LIST[i] = (char*) malloc( 60 * sizeof(char) ); 
    DICT->STRING_LIST[i][0] = 0 ;
  }

  // init "last" values so that get_string_dict is a little faster
  DICT->LAST_STRING[0] = 0;
  DICT->LAST_VALUE     = -999.0 ;

  return ;
} // end init_string_dict

void  load_string_dict(STRING_DICT_DEF *DICT, char *string, double val) {

  // Load string and value for a dictionary element.
  char *NAME    = DICT->NAME ;
  int  MAX_ITEM = DICT->MAX_ITEM;
  int  N_ITEM   = DICT->N_ITEM ;
  int  i;
  bool LDMP = false ;
  char fnam[]   = "load_string_dict" ;

  //-------- BEGIN ---------
  
  if ( MAX_ITEM <=0 || MAX_ITEM > 1000 ) {
    sprintf(c1err,"Invalid MAX_ITEM = %d \n", MAX_ITEM);
    sprintf(c2err,"Probably forgot to call init_string_dict");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
  }

  sprintf(DICT->STRING_LIST[N_ITEM], "%s", string );
  DICT->VALUE_LIST[N_ITEM] = val ;

  if ( LDMP ) {
    printf(" xxx %s %s[%s] = %f \n", fnam, NAME, string, val);
    fflush(stdout);
  }

  N_ITEM++ ;
  DICT->N_ITEM = N_ITEM ;

  if ( N_ITEM >= MAX_ITEM ) {
    print_preAbort_banner(fnam);
    for(i=0; i < N_ITEM-1; i++ ) {
      printf("\t DICT[%s] = %f \n", 
	     DICT->STRING_LIST[i], DICT->VALUE_LIST[i] );
    }
    sprintf(c1err,"N_ITEM=%d exceeds MAX_ITEM for DICT=%s",
	    N_ITEM, NAME );
    sprintf(c2err,"Increase MAX_ITEM or reduce number of load calls");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
  }

  return;
} // end load_string_dict

void  dump_string_dict(STRING_DICT_DEF *DICT) {

  int   N_ITEM      = DICT->N_ITEM ;
  char *NAME        = DICT->NAME ;
  char *STRING_ORIG = DICT->STRING_LIST[N_ITEM] ;
  int  i;
  char fnam[]   = "dump_string_dict" ;

  //-------- BEGIN ---------
  
  sprintf(BANNER,"%s: dump %s Dictionary", fnam, NAME);
  print_banner(BANNER);
  printf("\t Original Parsed string: %s \n", STRING_ORIG);
  fflush(stdout);

  for (i=0; i < N_ITEM; i++ ) {
    printf("\t %s: %f \n", DICT->STRING_LIST[i], DICT->VALUE_LIST[i]); 
  }

  fflush(stdout);

} // end dump_string_dict

double get_string_dict(int OPT, char *string, STRING_DICT_DEF *DICT) {

  // Inputs
  //   OPT  = 0  -> return -999 if no string element
  //   OPT += 1  -> partial match with strstr instead of full match wit strcmp
  //   OPT += 16 -> abort if no string element
  //
  //  *string = item to return DICT[string] value
  
  int OPTMASK_PARTIAL_MATCH = 1;
  int OPTMASK_ABORT         = 16;

  double VAL  = -999.0 ;
  int i;
  int N_ITEM  = DICT->N_ITEM ;

  bool DO_PARTIAL_MATCH = (OPT & OPTMASK_PARTIAL_MATCH);
  bool MATCH ;
  char *NAME  = DICT->NAME ;
  char *STR ;
  char fnam[] = "get_string_dict" ;

  // ---------- BEGIN ------------

  // quick check if string is same as last call
  if ( strcmp(string,DICT->LAST_STRING) == 0 ) 
    { VAL = DICT->LAST_VALUE; return(VAL); }

  // brute force check over all strings
  for(i=0; i < N_ITEM; i++ ) {
    STR = DICT->STRING_LIST[i] ;
    if ( DO_PARTIAL_MATCH ) 
      { MATCH = ( strstr(string,STR) != NULL ) ; }
    else
      { MATCH = ( strcmp(string,STR) == 0 ) ; }

    if ( MATCH ) {
      VAL = DICT->VALUE_LIST[i];
      sprintf(DICT->LAST_STRING, "%s", string);
      DICT->LAST_VALUE = VAL ;

      return(VAL);
    }
  }

  // if we get here, no string match was found.
  // Check OPT for instructions to abort or return -999

  if ( OPT & OPTMASK_ABORT ) {
    print_preAbort_banner(fnam);
    for(i=0; i < N_ITEM; i++ ) {
      STR = DICT->STRING_LIST[i] ;
      VAL = DICT->VALUE_LIST[i];
      printf("\t DICT %s[%s] = %f \n", NAME, STR, VAL);
    }

    sprintf(c1err,"Invalid string = %s for DICTIONARY=%s",
	    string, NAME );
    sprintf(c2err,"Check valid string items above.");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
  }

  return(VAL);

} // end get_string_dict


void parse_string_prescales(char *STRING, STRING_DICT_DEF *DICT) {

  // parse input STRING and return dictionary *DICT.
  // E.g., STRING = RALPH/4.3+SARAH/2.2+PEGGY/9.9
  // --> return pyhton-like dictionary of names and pre-scales;
  //       RALPH: 4.3
  //       SARAH: 2.2
  //       PEGGY: 9.9
  // Both plus and comma are valid separators.

  int  MAXITEM = DICT->MAX_ITEM;
  int    i, NLIST;
  char **ptr_ITEMLIST;
  char sepKey[] = "+" ; // default FIELD separator
  char fnam[] = "parse_string_prescales" ;

  // -------------- BEGIN -------------

  sprintf(DICT->STRING,"%s", STRING);

  // although '+' is default separator, allow commas.
  if ( strstr(STRING,COMMA) != NULL ) 
    { sprintf(sepKey, "%s", COMMA); }

  // allocate memory for each item in FIELDLIST
  malloc_strlist(+1, MAXITEM, 40, &ptr_ITEMLIST );

  splitString(STRING, sepKey, fnam, MAXITEM,         // inputs               
	      &NLIST, ptr_ITEMLIST );         // outputs             

  // load dictionary
  int jslash;
  char *tmp, *tmp_ITEM, ITEM[40];
  double dval ;
  for(i=0; i < NLIST; i++ ) {
    tmp_ITEM = ptr_ITEMLIST[i] ; // may include slash
    dval = 1.0;  // default preScale
    sprintf(ITEM, "%s", tmp_ITEM); 
    if ( strchr(tmp_ITEM,'/') != NULL ) {
      tmp    = strchr(tmp_ITEM, '/');
      jslash = (int)(tmp - tmp_ITEM);
      sscanf( &tmp_ITEM[jslash+1] , "%le", &dval );
      // xxx mark delete 12.19.2026   strncmp(ITEM, tmp_ITEM, jslash-1);
      ITEM[jslash] = '\0' ;
    }

    load_string_dict(DICT, ITEM, dval );
		     
  }

  return;

} // end parse_string_prescales 


// =================================================
int store_glob_file_list(char *wildcard) {

  // Created Mar 8 2022
  // Utility to store files based on wildcard;
  // use fetch_glob_file_list to retreive 1 at a time.
  // Includes fortran interface.

  //  char fnam[] = "store_glob_file_list";
  // --------- BEGIN -----------
  GLOB_LIST.NFILE = glob_file_list(wildcard, &GLOB_LIST.FILE_NAMES);
  return GLOB_LIST.NFILE;

} // end store_glob_file_list

int  store_glob_file_list__(char *wildcard) 
{ return store_glob_file_list(wildcard); }

void get_glob_file(int langFlag, int ifile, char *file_name) {

  // Created Mar 2022
  // Inputs:
  //   langFlag=0 ==> called by C code  ==> do NOT leave pad space
  //   langFlag=1 ==> called by fortran ==> leave pad space
  //   ifile      ==> file index to retrieve
  // Output:
  //   file_name 

  int NFILE = GLOB_LIST.NFILE;
  char fnam[] = "get_glob_file";

  // ----------- BEGIN -------------

  if ( ifile >= NFILE ) { 
    sprintf(c1err,"ifile=%d too large; NFILE=%d", ifile, NFILE);
    sprintf(c2err,"ifile must be < %d", NFILE);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
  }

  sprintf(file_name, "%s", GLOB_LIST.FILE_NAMES[ifile]);
  if ( langFlag==0 ) 
    {     ; }
  else
    { strcat(file_name," "); }     // extra space for fortran
  return;
} // end get_glob_file

void get_glob_file__(int *langFlag, int *ifile, char *file_name) 
{ get_glob_file(*langFlag, *ifile,file_name); }

void reset_glob_file_list(void) {
  int ifile;
  for(ifile=0; ifile < GLOB_LIST.NFILE; ifile++ ) 
    { free(GLOB_LIST.FILE_NAMES[ifile]) ; }
  free(GLOB_LIST.FILE_NAMES);

  GLOB_LIST.NFILE = 0 ;

} // reset_glob_file_list

void reset_glob_file_list__(void) 
{ reset_glob_file_list(); }

// =================================================
int glob_file_list(char *wildcard, char ***file_list) {

  // Created by P.Armstrong and R.Kessler, 2020
  //  + abort if n_file > MXFILE_LIST

  int    i, n_file = 0; 
  glob_t glob_temp;
  //  char   fnam[] = "glob_file_list";
  // ----------- BEGIN --------------

  // run the glob
  glob(wildcard, 0, NULL, &glob_temp);
  n_file = glob_temp.gl_pathc;

  // allocate memory for each file name
  *file_list = (char**) malloc(n_file * sizeof(char*));
  for (i=0; i<n_file; i++) {
    (*file_list)[i] = (char*) malloc(MXPATHLEN * sizeof(char));
  }

  // load file names into return arg
  for (i=0; i<n_file; i++) {
    sprintf((*file_list)[i], "%s", glob_temp.gl_pathv[i]);
  }
  return n_file; 
}   // end glob_file_list


// ===============================================
void write_epoch_list_init(char *outFile) {

  // July 11 2020
  // Init utility to write epochs that pass (or fail) cuts
  // defined by calls to write_epoch_list_addvar
  //
  // Initial use is to make epoch-ignore list from snana.exe,
  // then pass this list to classifiers.

  int ivar;
  FILE *FP_OUT;
  char fnam[] = "write_epoch_list_init" ;

  // ------------- BEGIN -----------------
  WRITE_EPOCH_LIST.NVAR = 0;
  WRITE_EPOCH_LIST.NEPOCH_ALL   = 0 ;
  WRITE_EPOCH_LIST.NEPOCH_WRITE = 0 ;
  WRITE_EPOCH_LIST.CUTMASK_ALL  = 0 ;

  for(ivar=0; ivar < MXVAR_WRITE_EPOCH_LIST; ivar++ ) {
    WRITE_EPOCH_LIST.VARNAME[ivar][0]     = 0 ; 
    WRITE_EPOCH_LIST.CUTMODE[ivar]        = 0 ; 
    WRITE_EPOCH_LIST.NEPOCH_CUTFAIL[ivar]      = 0 ;
    WRITE_EPOCH_LIST.NEPOCH_CUTFAIL_ONLY[ivar] = 0 ;
  }

  WRITE_EPOCH_LIST.FP_OUT = fopen(outFile,"wt");
  check_file_pointer(WRITE_EPOCH_LIST.FP_OUT, outFile, "wt", fnam);

  sprintf(WRITE_EPOCH_LIST.VARNAMES_LIST,"CID MJD BAND ");
  print_banner(fnam);
  printf("    Open outFile: %s\n", outFile);

  FP_OUT = WRITE_EPOCH_LIST.FP_OUT;
  fprintf(FP_OUT,"#  CUTVAR     CUTMASK    COMMENT \n");
  fflush(FP_OUT);

  return;

} // end write_epoch_list_init


// ==========================================================
void write_epoch_list_addvar(char *VARNAME, double *CUTWIN, 
			     char *CUTMODE_STRING) {

  // July 2020
  // Store info about this epoch-cut variable
  int  NVAR        = WRITE_EPOCH_LIST.NVAR ;
  int  CUTMASK_ADD = (1 << NVAR);
  int  CUTTYPE, CUTMODE ;
  char CUTTYPE_STRING[3][8] = { "NULL", "BITMASK", "WINDOW" };
  char *ptrCUTTYPE;
  //  char fnam[] = "write_epoch_list_addvar" ;

  // ------------- BEGIN -----------------

  sprintf(WRITE_EPOCH_LIST.VARNAME[NVAR], "%s", VARNAME);
  WRITE_EPOCH_LIST.CUTWIN[NVAR][0] = CUTWIN[0];
  WRITE_EPOCH_LIST.CUTWIN[NVAR][1] = CUTWIN[1];
  WRITE_EPOCH_LIST.CUTMASK_ALL |= CUTMASK_ADD ;



  //  if ( strstr(VARNAME,"PHOTFLAG") != NULL ) 
  if ( CUTWIN[1] < 0.0 && CUTWIN[0] >= 0.0 ) 
    { CUTTYPE = CUTTYPE_BITMASK; }
  else
    { CUTTYPE = CUTTYPE_WINDOW; }
  ptrCUTTYPE = CUTTYPE_STRING[CUTTYPE] ;

  if ( strcmp(CUTMODE_STRING,"REJECT") == 0 ) {
    CUTMODE = CUTMODE_REJECT;
  }
  else if ( strcmp(CUTMODE_STRING,"IGNORE") == 0 ) {
    CUTMODE = CUTMODE_REJECT;
  }
  else if ( strcmp(CUTMODE_STRING,"ACCEPT") == 0 ) {
    CUTMODE = CUTMODE_ACCEPT ;
  }

  printf("   Add CUTVAR %s (CUTMODE=%s, CUTTYPE=%s) \n",
	 VARNAME, CUTMODE_STRING, ptrCUTTYPE ) ;
  fflush(stdout);

  // update comments in outFile
  FILE *FP_OUT = WRITE_EPOCH_LIST.FP_OUT;
  char COMMENT[80];
  if ( CUTTYPE == CUTTYPE_BITMASK ) {
    sprintf(COMMENT,"%s %s %d", 
	    CUTMODE_STRING, ptrCUTTYPE, (int)CUTWIN[0] );
  }
  else {
    sprintf(COMMENT,"%s %s %.2f to %.2f", 
	    CUTMODE_STRING, ptrCUTTYPE, CUTWIN[0], CUTWIN[1] );
  }

  fprintf(FP_OUT,"# %-12.12s   %3d  %s\n", VARNAME, CUTMASK_ADD, COMMENT);
  fflush(FP_OUT);

  // update globals
  strcat(WRITE_EPOCH_LIST.VARNAMES_LIST,VARNAME);
  strcat(WRITE_EPOCH_LIST.VARNAMES_LIST," ");
  WRITE_EPOCH_LIST.CUTTYPE[NVAR] = CUTTYPE ;
  WRITE_EPOCH_LIST.CUTMODE[NVAR] = CUTMODE ;
  sprintf(WRITE_EPOCH_LIST.ROWKEY,"%s", CUTMODE_STRING);
  WRITE_EPOCH_LIST.NVAR++ ;

  return;

} // end write_epoch_list_addvar

// ==========================================================
void write_epoch_list_exec(char *CID,double MJD, char *BAND,double *VALUES) {

  bool DO_WRITE = false ;
  FILE *FP_OUT     = WRITE_EPOCH_LIST.FP_OUT;
  int  NVAR        = WRITE_EPOCH_LIST.NVAR ;

  int  ivar, MASK, CUTTYPE, CUTMODE=0, MASK_SELECT, CUTMASK_EPOCH ;
  double VAL, *CUTWIN ;
  bool PASSCUT;
  int  LDMP = 0; // (VALUES[0] > 1.01 );
  char STRING_LINE[200], STRING_VAL[20], *VARNAME ;
  char fnam[] = "write_epoch_list_exec" ;

  // ------------- BEGIN -----------------

  // on 1st event, write VARNAMES list (set in addvar)
  if ( WRITE_EPOCH_LIST.NEPOCH_ALL == 0 ) {
    fprintf(FP_OUT,"#\n");
    fprintf(FP_OUT,"VARNAMES: %s CUTMASK\n", WRITE_EPOCH_LIST.VARNAMES_LIST);
    fflush(FP_OUT);
  }

  WRITE_EPOCH_LIST.NEPOCH_ALL++ ;

  if ( LDMP )
    { printf(" xxx %s -------- CID=%s --------------- \n", fnam,CID); }

  // apply cut to each variable
  CUTMASK_EPOCH = 0 ;
  for(ivar=0; ivar < NVAR; ivar++ ) {

    VAL     = VALUES[ivar] ;
    CUTTYPE = WRITE_EPOCH_LIST.CUTTYPE[ivar];
    CUTWIN  = WRITE_EPOCH_LIST.CUTWIN[ivar];
    CUTMODE = WRITE_EPOCH_LIST.CUTMODE[ivar];
    VARNAME = WRITE_EPOCH_LIST.VARNAME[ivar];

    if ( CUTTYPE == CUTTYPE_WINDOW ) {
      PASSCUT  = (VAL >= CUTWIN[0] && VAL <= CUTWIN[1] );
    }
    else {
      MASK_SELECT = (int)CUTWIN[0];
      MASK        = (int)VALUES[ivar] ;
      PASSCUT     = (MASK_SELECT & MASK) == 0 ;
    }
    
    // increment CUTMASK for this epoch
    if ( PASSCUT ) { 
      //      CUTMASK_EPOCH |= (1 << ivar) ; 
    }
    else {
      CUTMASK_EPOCH |= (1 << ivar) ;  // failed cuts
      WRITE_EPOCH_LIST.NEPOCH_CUTFAIL[ivar]++ ;
    }

    if ( LDMP ) {
      printf(" xxx %s   %s = %.2f  PASSCUT=%d \n",
	     fnam, VARNAME, VAL, PASSCUT); fflush(stdout);
    }
      
  } // end ivar loop


  if ( CUTMODE == CUTMODE_ACCEPT ) // all cuts must pass
    { DO_WRITE = ( CUTMASK_EPOCH == 0 ) ; }
  else 
    { DO_WRITE = ( CUTMASK_EPOCH > 0  ) ; } // any cut fails

  
  if ( LDMP ) {
    printf(" xxx %s: CUTMASK_EPOCH = %d, DO_WRITE=%d \n", 
	   fnam, CUTMASK_EPOCH, DO_WRITE); fflush(stdout);
  }

  // write to file of DO_WRITE = true
  if ( DO_WRITE ) {
    sprintf(STRING_LINE,"%s:  %10s %10.4f %s ", 
	    WRITE_EPOCH_LIST.ROWKEY, CID, MJD, BAND );

    // tack on variables
    for(ivar=0; ivar < NVAR; ivar++ ) {
      CUTTYPE = WRITE_EPOCH_LIST.CUTTYPE[ivar];
      if ( CUTTYPE == CUTTYPE_BITMASK ) 
	{ sprintf(STRING_VAL, "%6d ", (int)VALUES[ivar]) ; }
      else
	{ sprintf(STRING_VAL, "%.3f ", VALUES[ivar]) ; }
      strcat(STRING_LINE,STRING_VAL);
    }

    // finally, tack on CUTMASK 
    sprintf(STRING_VAL, "%3d ", CUTMASK_EPOCH );
    strcat(STRING_LINE,STRING_VAL);

    // print LINE to outFile
    fprintf(FP_OUT,"%s\n", STRING_LINE);
    fflush(FP_OUT);

    WRITE_EPOCH_LIST.NEPOCH_WRITE++ ;
  }


  return ;

} // end  write_epoch_list_exec

// ==========================================================
void write_epoch_list_summary(void) {

  // Write stat summary of epochs ACCEPTED or REJECTED.

  FILE *FP_OUT       = WRITE_EPOCH_LIST.FP_OUT;
  int  NVAR          = WRITE_EPOCH_LIST.NVAR ;
  int  NEPOCH_WRITE  = WRITE_EPOCH_LIST.NEPOCH_WRITE ;
  int  NEPOCH_ALL    = WRITE_EPOCH_LIST.NEPOCH_ALL ;
  char *ROWKEY       = WRITE_EPOCH_LIST.ROWKEY ; 
  int  ivar, NCUTFAIL;
  double frac;
  char *VARNAME ;
  //  char fnam[] = "write_epoch_list_summary" ;

  // ------------- BEGIN -----------------

  fprintf(FP_OUT,"\n");
  fprintf(FP_OUT,"# Wrote %d %s epochs out of %d total epochs\n",
	  NEPOCH_WRITE,  ROWKEY, NEPOCH_ALL );

  frac = (double)NEPOCH_WRITE / (double)NEPOCH_ALL ;
  fprintf(FP_OUT,"# %s fraction: %8.5f \n", ROWKEY, frac);
  fflush(FP_OUT); 

  // write cut stats per variable
  for(ivar=0 ; ivar < NVAR; ivar++ ) {
    NCUTFAIL    = WRITE_EPOCH_LIST.NEPOCH_CUTFAIL[ivar];
    VARNAME     = WRITE_EPOCH_LIST.VARNAME[ivar];
    frac        = (double)NCUTFAIL / (double)NEPOCH_ALL ;
    fprintf(FP_OUT,"#    NEPOCH_CUTFAIL[%10s] =  %6d  (frac = %7.5f)\n", 
	    VARNAME, NCUTFAIL, frac);
  }

  fprintf(FP_OUT, "#\n# Done.\n\n");

  fflush(FP_OUT); fclose(FP_OUT);
  return ;  

} // end write_epoch_list_summary


// mangled functions for fortran (snana.car)
void write_epoch_list_init__(char *outFile)
{ write_epoch_list_init(outFile); }
void write_epoch_list_addvar__(char *varName, double *CUTWIN, char *CUTMODE)
{write_epoch_list_addvar(varName,CUTWIN,CUTMODE); }
void write_epoch_list_exec__(char *CID,double *MJD,char *BAND,double *VALUES)
{ write_epoch_list_exec(CID,*MJD,BAND,VALUES); }
void write_epoch_list_summary__(void)
{ write_epoch_list_summary(); }


// ==========================================================
void catVarList_with_comma(char *varList, char *addVarName) {
  catVarList_with_sep(varList,addVarName,COMMA);
} 


// ==========================================================
void catVarList_with_sep(char *varList, char *addVarName, char *sep) {
  if ( strlen(varList) > 0 ) { strcat(varList,sep); }
  strcat(varList,addVarName);
} 

// ==========================================================
int ivar_matchList(char *varName, int NVAR, char **varList) {

  // Created May 2020
  // return ivar such that varList[ivar] that matches varName; 
  // else return -9
  int ivar;
  for(ivar=0; ivar < NVAR; ivar++ ) {
    if ( strcmp(varName,varList[ivar]) == 0 ) { return(ivar); }
  }

  return(-9);
} //

// =========================================================
void init_Cholesky(int OPT, CHOLESKY_DECOMP_DEF *DECOMP) {

  // Feb 2020
  // Inputs are 
  //   + OPT > 0 -> malloc COVMAT2D and load it
  //   + OPT < 0 -> free COVMAT2D and return
  //   + DECOMP->MATSIZE
  //   + DECOMP->COVMAT1D
  //
  // Outputs are
  //  + DECOMP->CHOLESKY2D

  int MATSIZE = DECOMP->MATSIZE ;
  int MEMD0   = MATSIZE * sizeof(double ) ;
  int MEMD1   = MATSIZE * sizeof(double*) ;
  int irow0, irow1;
  gsl_matrix_view chk; 

  // ------------ BEGIN -----------

  if ( OPT < 0 ) {
    for(irow0 = 0; irow0 < MATSIZE; irow0++ )
      { free(DECOMP->CHOLESKY2D[irow0]); }
    free(DECOMP->CHOLESKY2D);
    return ;
  }

  
  DECOMP->CHOLESKY2D = (double**) malloc ( MEMD1 );
  for(irow0 = 0; irow0 < MATSIZE; irow0++ )
    { DECOMP->CHOLESKY2D[irow0] = (double*) malloc ( MEMD0 ); }

  chk = gsl_matrix_view_array ( DECOMP->COVMAT1D, MATSIZE, MATSIZE);
  gsl_linalg_cholesky_decomp ( &chk.matrix)  ;    
  for (irow0=0; irow0 < MATSIZE ; irow0++){
    for (irow1 = 0; irow1 < MATSIZE ; irow1++) {    
      if ( irow0 <= irow1 ) {
	DECOMP->CHOLESKY2D[irow0][irow1] = 
	  gsl_matrix_get(&chk.matrix,irow0,irow1) ;
      }
      else
	{ DECOMP->CHOLESKY2D[irow0][irow1] = 0.0; }
    }    
  }

  return ;

} // end init_Cholesky


void getRan_GaussCorr(CHOLESKY_DECOMP_DEF *DECOMP,
		      double *RanList_noCorr, double *RanList_Corr) {

  // Feb 2020
  // For input list of MATSIZE Gaussian randoms in RanList_noCorr,  
  // return correlated randoms in RanList_Corr

  int MATSIZE   = DECOMP->MATSIZE;
  double GAURAN, tmpMat, tmpRan ;
  int irow0, irow1;
  //  char fnam[] = "getRan_GaussCorr" ;

  // ------------- BEGIN ------------

  for(irow0=0; irow0 < MATSIZE; irow0++ ) {
    GAURAN = 0.0 ;
    for(irow1 = 0; irow1 < MATSIZE ; irow1++ ) {
      tmpMat = DECOMP->CHOLESKY2D[irow1][irow0] ;
      tmpRan = RanList_noCorr[irow1];
      GAURAN += ( tmpMat * tmpRan) ;
    }
    RanList_Corr[irow0] = GAURAN;
  }

  return ;

} // end getRan_GaussCorr

// ==========================================================
void init_obs_atFLUXMAX(int OPTMASK, double *PARLIST, int VBOSE) {

  // May 24 2019
  // Initialize inputs to estimate PEAKMJD for each event,
  // using only flux and fluxerr.
  //

  char cmethod[100], cwgt[20] ;
  char fnam[] = "init_obs_atFLUXMAX" ;
  bool DO_FMAX       = ( (OPTMASK & OPTMASK_SETPKMJD_FLUXMAX)  > 0 );
  bool DO_FMAXCLUMP2 = ( (OPTMASK & OPTMASK_SETPKMJD_FLUXMAX2) > 0 );
  bool DO_FMAXCLUMP3 = ( (OPTMASK & OPTMASK_SETPKMJD_FLUXMAX3) > 0 );
  // ------------- BEGIN ------------

  if ( OPTMASK == 0 ) { return ; }

  INPUTS_OBS_atFLUXMAX.OPTMASK        = OPTMASK ;
  INPUTS_OBS_atFLUXMAX.MJDWIN         = PARLIST[0];
  INPUTS_OBS_atFLUXMAX.SNRCUT         = PARLIST[1];
  INPUTS_OBS_atFLUXMAX.SNRCUT_BACKUP  = PARLIST[2];

  cmethod[0] = 0;

  if ( VBOSE ) {
    if ( DO_FMAX )  { 
      sprintf(cmethod,"max-flux");  
    }
    else if ( DO_FMAXCLUMP2 || DO_FMAXCLUMP3 ) {
      if ( DO_FMAXCLUMP2 ) { sprintf(cwgt,"wgt=1"); }
      else                 { sprintf(cwgt,"wgt=log(SNR)"); }

      sprintf(cmethod, "Fmax-clump [SNRCUT=%.1f(%.1f), MJDWIN=%.1f, %s]"
	      ,INPUTS_OBS_atFLUXMAX.SNRCUT        
	      ,INPUTS_OBS_atFLUXMAX.SNRCUT_BACKUP
	      ,INPUTS_OBS_atFLUXMAX.MJDWIN, cwgt   );    
    }
    else if ( (OPTMASK & OPTMASK_SETPKMJD_TRIGGER) > 0 )  { 

    }

    printf("\n %s: %s \n", fnam, cmethod);    fflush(stdout);

  } // end VBOSE

  return ;

} // end init_obs_atFLUXMAX


void get_obs_atFLUXMAX(char *CCID, int NOBS, 
		       float *FLUX_LIST, float *FLUXERR_LIST,
		       double *MJD_LIST, int *IFILTOBS_LIST, 
		       int *OBS_atFLUXMAX) {


  // Created May 2019
  // Find observation index (o) at max flux.
  // Must call init_obs_atFLUXMAX first.
  // Always do brute-force search on first iteration.
  // If FLUXMAX2 option is set in OPTMASK (Fmax in clump),
  // do 2nd iteration  over a restricted MJDWIN region 
  // that has the most observations with SNR > SNRCUT_USER. 
  // The goal here is to reject crazy-outler observations that can
  // introduce false PEAKMJDs. If there are no obs passing
  // SNR > SNRCUT_USER, then the process is repeated with
  // an SNR-cut of SNRCUT_BACJUP ... this is to ensure that we 
  // always get a PEAKMJD estimate.
  //
  // Be careful with two different MJD windows:
  // 1) Local MJDSTEP_SNRCUT=10:
  //    NSNRCUT (number of SNR detection) is evaluated in each
  //    10 day window
  // 2) User input MJDWIN_USER (several x 10 days)
  //    This larger window is used to find max number of SNR-detections
  //    from which Fmax is evaluated. SNRCUT_SUM is the sum over
  //    NWIN_COMBINE 10-day windows.
  //
  //  While only the 2nd window (MJDWIN_USER) is used in the end, 
  //  the smaller 10-day window is to improve speed of calculation.
  //
  //  OPTMASK = 8  --> return naive Fmax over all observatins
  //  OPTMASK = 16 --> use Fmax-clump method, wgt=1
  //  OPTMASK = 32 --> use Fmax-clump method, wgt=log10(SNR)
  //
  // Inputs:
  //   CCID         : SN id, for error message
  //   NOBS         : number of observations
  //   FLUX_LIST    : list of NOBS fluxes
  //   FLUXERR_LIST : list of NOBS flux-uncertainties
  //   MJD_LIST     : list of NOBS MJDs
  //   IFILTOBS_LIST: list of NOBS absolute filter indices
  //
  // OUTPUT:
  //   OBS_atFLUXMAX:  obs-index for max flux in each filter band
  //
  // Jul 2 2019: fix bug computing MJDMIN/MAX to work with unsorted MJD_LIST.
  // Jun 7 2020: sort by MJD to handle unsorted data files (e.g., LSST DC2)
  //
  // Sep 15 2020: 
  //  + replace int NSNRCUT with double WGT_SNRCUT to allow playing
  //    with different weights per event. 
  //  + Replace equal wieght per point with log10(SNR) to fix 
  //    problems near season boundary
  //
  // Mar 23 2021: bail if NOBS < 3
  // Apr 10 2024: init OBS_atFLUXMAX[0] before returning
  //

  OBS_atFLUXMAX[0] = -9;  // Apr 2024
  int  OPTMASK         = INPUTS_OBS_atFLUXMAX.OPTMASK ;
  if ( OPTMASK == 0 ) { return ; }
  if ( NOBS    <  3 ) { return ; }

  double MJDWIN_USER     = INPUTS_OBS_atFLUXMAX.MJDWIN ;
  double SNRCUT_USER     = INPUTS_OBS_atFLUXMAX.SNRCUT ;
  double SNRCUT_BACKUP   = INPUTS_OBS_atFLUXMAX.SNRCUT_BACKUP;
  double MJDSTEP_SNRCUT  = 10.0 ; // hard wired param

  // naive max flux
  int USE_MJDatFLUXMAX  = (OPTMASK & OPTMASK_SETPKMJD_FLUXMAX ); 
  // fmax-clump method with wgt=1 per obs
  int USE_MJDatFLUXMAX2 = (OPTMASK & OPTMASK_SETPKMJD_FLUXMAX2); 
  // fmax-clump method with wgt=log(SNR) per obs
  int USE_MJDatFLUXMAX3 = (OPTMASK & OPTMASK_SETPKMJD_FLUXMAX3); 

  int USE_MJDatFMAXCLUMP = (USE_MJDatFLUXMAX2 || USE_MJDatFLUXMAX3) ;

  int USE_BACKUP_SNRCUT, ITER, NITER, IMJD, IMJDMAX=0 ;
  int     NOBS_SNRCUT=0, NSNRCUT_MAXSUM=0, *NSNRCUT=NULL;
  double  WGT_SNRCUT_MAXSUM, WGT_SNRCUT_SUM, *WGT_SNRCUT=NULL ; 
  int IFILTOBS, o, omin, omax, omin2, omax2, o_sort, NOTHING ;
  int MALLOC=0 ;
  double SNR, SNRCUT=0.0, SNRMAX=0.0, FLUXMAX[MXFILTINDX] ;
  double MJD, MJDMIN, MJDMAX, FLUX, FLUXERR;

  int   *oMIN_SNRCUT=NULL, *oMAX_SNRCUT=NULL ;
  int    NWIN_COMBINE, MXWIN_SNRCUT, MEMI, MEMD ;
  int    LDMP = 0 ; // t(strcmp(CCID,"3530")==0 ) ;
  char fnam[] = "get_obs_atFLUXMAX" ;

  // ------------ BEGIN -------------

  NITER  = 1 ;         // always do max flux on 1st iter
  omin2  = omax2    = -9 ;
  NSNRCUT_MAXSUM    = 0 ; // ??
  WGT_SNRCUT_MAXSUM = 0.0;
  USE_BACKUP_SNRCUT = 0 ;

  // sort by MJD (needed for FmaxClump method)
  MEMI = NOBS*sizeof(int) ;
  int  ORDER_SORT = +1;
  int *INDEX_SORT   = (int*) malloc(MEMI) ;
  sortDouble(NOBS, MJD_LIST, ORDER_SORT, INDEX_SORT );

  // find MJDMIN,MAX (obs may not be time-ordered)
  MJDMIN = +999999.0 ;
  MJDMAX = -999999.0 ;
  for(o=0; o < NOBS; o++ ) {
    MJD = MJD_LIST[o];
    if ( MJD < MJDMIN ) { MJDMIN = MJD; }
    if ( MJD > MJDMAX ) { MJDMAX = MJD; }
  }
  
  NWIN_COMBINE = (int)(MJDWIN_USER/MJDSTEP_SNRCUT + 0.01) ;
  MXWIN_SNRCUT = (int)((MJDMAX-MJDMIN)/MJDSTEP_SNRCUT)+1 ;


  if ( MXWIN_SNRCUT < 0 ) {
    sprintf(c1err,"Crazy MXWIN_SNRCUT = %d",  MXWIN_SNRCUT);
    sprintf(c2err,"MJDMIN/MAX=%.2f/%.2f  MJDSTEP_SNRCUT=%.2f  NOBS=%d",
	    MJDMIN, MJDMAX, MJDSTEP_SNRCUT, NOBS);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
  }

  MEMI  = sizeof(int)    * MXWIN_SNRCUT ;
  MEMD  = sizeof(double) * MXWIN_SNRCUT ;

 START:

  if ( LDMP ) {
    printf(" xxx ---------  START CID=%s -------------- \n",
	   CCID ); fflush(stdout);
  }


  if ( USE_MJDatFLUXMAX ) {
    // for naive fluxmax, start with lower SNRCUT_BACKUP
    SNRCUT  = SNRCUT_BACKUP;
    USE_BACKUP_SNRCUT = 1;
  }
  else if ( USE_MJDatFMAXCLUMP ) {
    // fmax-clump method
    NITER   = 2 ;
    IMJDMAX = 0;
    SNRCUT  = SNRCUT_USER;
    if ( USE_BACKUP_SNRCUT ) { SNRCUT = SNRCUT_BACKUP; }

    if ( MALLOC == 0 ) {
      NSNRCUT       = (int*)malloc(MEMI);
      WGT_SNRCUT    = (double*)malloc(MEMD);
      oMIN_SNRCUT   = (int*)malloc(MEMI);
      oMAX_SNRCUT   = (int*)malloc(MEMI);     
      MALLOC        = 1 ; 
    }
    // initialize quantities in each 10-day bin
    for(o=0; o < MXWIN_SNRCUT; o++ ) {
      NSNRCUT[o]       =  0 ;
      WGT_SNRCUT[o]    = 0.0 ;
      oMIN_SNRCUT[o]   = oMAX_SNRCUT[o] = -9 ;
    }

  } // end if-block over USE_MJDatFMAXCLUMP


  //  - - - - - - - - - - - - -- - - - - 
  
  for(ITER=1; ITER <= NITER; ITER++ ) {

    for(IFILTOBS=0; IFILTOBS < MXFILTINDX; IFILTOBS++ ) {
      FLUXMAX[IFILTOBS]       = -9.0 ;
      OBS_atFLUXMAX[IFILTOBS] = -9 ;
    }

    if ( ITER == 1 )
      { omin = 0;  omax = NOBS-1; }
    else 
      { omin = omin2; omax=omax2; }


    if ( omin<0 || omax<0 || omin>= NOBS || omax>= NOBS ) {
      print_preAbort_banner(fnam);

      printf("\t WGT_SNRCUT_MAXSUM = %le \n", WGT_SNRCUT_MAXSUM);
      printf("\t WGT_SNRCUT[]  = %.2f, %.2f, %.2f, %.2f, %.2f ... \n",
	     WGT_SNRCUT[0], WGT_SNRCUT[1], WGT_SNRCUT[2],
	     WGT_SNRCUT[3], WGT_SNRCUT[4]);

      printf("\t NSNRCUT_MAXSUM    = %d \n", NSNRCUT_MAXSUM);
      printf("\t NSNRCUT[]  = %d, %d, %d, %d, %d ... \n",
	     NSNRCUT[0],NSNRCUT[1],NSNRCUT[2],NSNRCUT[3],NSNRCUT[4]);

      printf("\t NOBS_SNRCUT    = %d \n", NOBS_SNRCUT );
      printf("\t SNRMAX         = %.2f \n", SNRMAX );
      printf("\t IMJDMAX        = %d  \n",  IMJDMAX);      
      sprintf(c1err,"omin, omax = %d,%d   ITER=%d", omin, omax, ITER);
      sprintf(c2err,"CID=%s  NOBS=%d", CCID, NOBS);
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
    }

    if ( LDMP ) {
      printf(" xxx ITER=%d : omin,omax=%3d-%3d   MJDWIN=%.1f-%.1f"
	     " SNRCUT=%.1f \n", 
	     ITER,omin,omax, MJD_LIST[omin], MJD_LIST[omax], SNRCUT ); 
      fflush(stdout);
    }

    NOBS_SNRCUT=0;   SNRMAX = 0.0 ;
    for(o = omin; o <= omax; o++ ) {   // sorted index

      o_sort = INDEX_SORT[o];
      if ( o_sort < 0 || o_sort >= NOBS ) {
	sprintf(c1err,"Invalid o_sort=%d for o=%d \n", o_sort, o);
	sprintf(c2err,"problem sorting my MJD");
	errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
      }

      MJD      = MJD_LIST[o_sort];
      FLUX     = (double)FLUX_LIST[o_sort];
      FLUXERR  = (double)FLUXERR_LIST[o_sort];
      IFILTOBS = IFILTOBS_LIST[o_sort];

      if ( IFILTOBS < 1 || IFILTOBS >= MXFILTINDX ) {
	sprintf(c1err,"Invalid IFILTOBS=%d for FLUX[%d]=%f", 
		IFILTOBS, o, FLUX );
	sprintf(c2err,"NOBS=%d", NOBS);
	errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
      }

      IMJD = (int)MJD;    
      if ( IMJD    < 40000   ) { continue; }
      if ( FLUXERR < 1.0E-9  ) { continue ; }
      SNR = FLUX/FLUXERR ;
      
      if ( SNR > SNRMAX ) { SNRMAX = SNR; } // diagnostic 
      if ( SNR < SNRCUT ) { continue ; }

      if ( FLUX > FLUXMAX[IFILTOBS] ) { // max flux in each filter
	FLUXMAX[IFILTOBS] = FLUX ;
	OBS_atFLUXMAX[IFILTOBS] = o_sort;
      }

      if ( FLUX > FLUXMAX[0] ) {  // global FLUXMAX
	FLUXMAX[0] = FLUX ;
	OBS_atFLUXMAX[0] = o_sort;
      }


      // count number of SNR>cut epochs in sliding 10-day windows
      if ( USE_MJDatFMAXCLUMP && ITER==1 ) {
      
	IMJD = (int)((MJD - MJDMIN)/MJDSTEP_SNRCUT) ;
	IMJDMAX = IMJD ;
	   
	if ( IMJD < 0 || IMJD >= MXWIN_SNRCUT ) {
	  sprintf(c1err,"Invalid IMJD=%d (must be 0 to %d)", 
		  IMJD, MXWIN_SNRCUT-1);
	  sprintf(c2err,"Something is really messed up.");
	  errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
	}							  
	NSNRCUT[IMJD]++ ;
	WGT_SNRCUT[IMJD] += 1.0; // original from May 2019
	if(USE_MJDatFLUXMAX3) {WGT_SNRCUT[IMJD] += log10(SNR);} // Sep 2020

	if ( oMIN_SNRCUT[IMJD] < 0 ) { oMIN_SNRCUT[IMJD] = o; }
	if ( oMAX_SNRCUT[IMJD] < o ) { oMAX_SNRCUT[IMJD] = o; }
      } // end FmaxClump 

      NOBS_SNRCUT++ ;
      
    } // end o-loop over observations

    // =======================

    if ( LDMP ) {
      printf(" xxx ITER=%d : SNRMAX=%.2f NOBS_SNRCUT=%d \n",
	     ITER, SNRMAX, NOBS_SNRCUT ); fflush(stdout);
    }

    // if no obs pass SNRCUT on ITER=1, try again with SNRCUT_BACKUP         
    NOTHING = ( ITER==1 && NOBS_SNRCUT==0 ) ;
    if ( NOTHING ) {
      if ( USE_BACKUP_SNRCUT ) 
	{ goto FREE; }
      else
	{ USE_BACKUP_SNRCUT = 1; goto START; }
    }


    int iwin, iwin_shift, iwin_max, iwin_start;
    int oMIN_TMP, oMAX_TMP, NSNRCUT_SUM ;

    if ( USE_MJDatFMAXCLUMP && ITER==1 ) {
      //   check sliding combined windows for max NSNRCUT
      NSNRCUT_MAXSUM = 0 ; // ??
      WGT_SNRCUT_MAXSUM = 0.0;
      iwin_max = IMJDMAX - (NWIN_COMBINE-1) ;
      if ( iwin_max < 0 ) { iwin_max = 0 ; }
    
      for( iwin_start = 0; iwin_start <= iwin_max; iwin_start++ ) {

	// combine multiple 10-day windows to get a MJDWIN-day window
	NSNRCUT_SUM = 0; oMIN_TMP = oMAX_TMP = -9;
	WGT_SNRCUT_SUM = 0.0 ;

	for(iwin_shift = 0; iwin_shift<NWIN_COMBINE; iwin_shift++ ) {
	  iwin = iwin_start + iwin_shift ;
	  if ( iwin >= MXWIN_SNRCUT ) { continue; }
	  if ( NSNRCUT[iwin] > 0 ) {
	    NSNRCUT_SUM += NSNRCUT[iwin] ;
	    WGT_SNRCUT_SUM += WGT_SNRCUT[iwin];
	    if ( oMIN_TMP < 0 ) { oMIN_TMP = oMIN_SNRCUT[iwin]; }
	    oMAX_TMP = oMAX_SNRCUT[iwin];
	  }
	}

	//	if ( NSNRCUT_SUM > NSNRCUT_MAXSUM ) {
	if ( WGT_SNRCUT_SUM > WGT_SNRCUT_MAXSUM ) {
	  WGT_SNRCUT_MAXSUM = WGT_SNRCUT_SUM ;
	  NSNRCUT_MAXSUM = NSNRCUT_SUM ; // ??
	  omin2 = oMIN_TMP ;
	  omax2 = oMAX_TMP ;

	  if ( LDMP ) {
	    printf("\t xxx NSNRCUT_SUM=%3d for MJDWIN= %.1f to %.1f \n",
		   NSNRCUT_SUM, MJD_LIST[oMIN_TMP], MJD_LIST[oMAX_TMP] );
	    fflush(stdout);
	  }
	}

      } // end loop over iwin_start
    } 

  } // end ITER loop

 FREE:
  if ( MALLOC ) { 
    free(NSNRCUT);     free(WGT_SNRCUT);
    free(oMIN_SNRCUT); free(oMAX_SNRCUT);  
  }
  free(INDEX_SORT);  
  
  return;

} // end get_obs_atFLUXMAX


void init_obs_atfluxmax__(int *OPTMASK, double *PARLIST, int *VBOSE)
{ init_obs_atFLUXMAX(*OPTMASK, PARLIST, *VBOSE); }

void get_obs_atfluxmax__(char *CCID, int *NOBS, float *FLUX, float *FLUXERR,
			 double *MJD, int *IFILTOBS, int *EP_atFLUXMAX) 
{
  get_obs_atFLUXMAX(CCID,*NOBS,FLUX,FLUXERR,MJD,IFILTOBS,EP_atFLUXMAX);
}



// =============================================
int init_SNCUT_NOBS_TREST(char *string_sncut) {

  // Created Nov 24 2025
  // implement snana's SNCUT_NOBS_TREST cut using C code instead of fortran
  // Input string_cut is the &SNLCINP argument for SNCUT_NOBS_TREST:
  // '1 -10 0   2 0 30' -> 
  //    require 1 or more obs with -10 < Trest < 0 &&
  //    require 2 or more obs with   0 < Trest < 30 days
  //

  int NWD, iwd, nobs, n_range=0;
  float tmin, tmax ;
  int MSKOPT = MSKOPT_PARSE_WORDS_STRING; 
  int langC  = LANGFLAG_PARSE_WORDS_C;
  char fnam[] = "init_SNCUT_NOBS_TREST";

  // --------------- BEGIN --------------

  SNCUT_NOBS_TREST.MASK_SNCUT_REQUIRE = 0;
  SNCUT_NOBS_TREST.N_TREST_RANGE = 0;

  int len = strlen(string_sncut);
  if ( len < 2 ) { return SNCUT_NOBS_TREST.MASK_SNCUT_REQUIRE ; }

  printf("  %s: prepare SNCUT_NOBS_TREST  \n", 	 fnam );

  NWD = store_PARSE_WORDS(MSKOPT, string_sncut, fnam);

  for(iwd=0; iwd < NWD; iwd+=3 ) {
    get_PARSE_WORD_INT(langC, iwd+0, &nobs, fnam );
    get_PARSE_WORD_FLT(langC, iwd+1, &tmin, fnam );
    get_PARSE_WORD_FLT(langC, iwd+2, &tmax, fnam );

    SNCUT_NOBS_TREST.NOBS_LIST[n_range]     = nobs ;
    SNCUT_NOBS_TREST.TREST_LIST[0][n_range] = tmin;
    SNCUT_NOBS_TREST.TREST_LIST[1][n_range] = tmax;
    SNCUT_NOBS_TREST.MASK_SNCUT_REQUIRE += (1 << n_range);

    n_range++ ;
    SNCUT_NOBS_TREST.N_TREST_RANGE = n_range;


    printf("\t Require Nobs >= %2d for %6.1f < Trest < %6.1f \n",
	   nobs, tmin, tmax);  fflush(stdout);
  }

  printf("\t\t MASK_SNCUT_REQUIRE = %d \n", SNCUT_NOBS_TREST.MASK_SNCUT_REQUIRE);
  fflush(stdout);

  return SNCUT_NOBS_TREST.MASK_SNCUT_REQUIRE ;

} // end init_SNCUT_NOBS_TREST



int eval_SNCUT_NOBS_TREST(int n_list, float *Trest_list, int verbose) {

  // Created Nov 24 2025
  // Return mask of which trest ranges pass cuts.


  int N_RANGE = SNCUT_NOBS_TREST.N_TREST_RANGE;
  int  mask_sncut = 0 ;  
  int  o, r, nobs_range[10];
  float tmin, tmax, trest;
  //  char fnam[] = "eval_SNCUT_NOBS_TREST" ;

  // ----------- BEGIN -------------

  if ( SNCUT_NOBS_TREST.MASK_SNCUT_REQUIRE == 0 ) { return mask_sncut; }

  for( r=0; r < N_RANGE; r++ ) { nobs_range[r] = 0; }

  for(o=0; o < n_list; o++ ) {

    trest = Trest_list[o];
    for(r=0; r < N_RANGE; r++ ) {
      tmin = SNCUT_NOBS_TREST.TREST_LIST[0][r];
      tmax = SNCUT_NOBS_TREST.TREST_LIST[1][r];
      if ( trest >= tmin   &&   trest <= tmax ) { nobs_range[r] += 1;  }
    }

  } // end loop over observations


  for( r=0; r < N_RANGE; r++ ) { 
    if ( nobs_range[r] >= SNCUT_NOBS_TREST.NOBS_LIST[r] ) {
      mask_sncut += (1 << r);
    }
  }

  return mask_sncut ;

} // end eval_SNCUT_NOBS_TREST


int init_sncut_nobs_trest__(char *string_sncut) {
  return init_SNCUT_NOBS_TREST(string_sncut);
}

int eval_sncut_nobs_trest__(int *n_list, float *trest_list, int *verbose ) {
  return eval_SNCUT_NOBS_TREST(*n_list, trest_list, *verbose);
}

// ==============================================
int keyMatch(char *string,char *key, char *keySuffix_optional ) {
  if ( strcmp(string,key)==0 )   
    { return(1); }

  else if ( strlen(keySuffix_optional) > 0 ) {
    // e.g. of keySuffix_optional == ':' then check for key:
    int ISTAT = 0;
    int MEMC  = (strlen(key)+10) * sizeof(char);
    char *KEY = (char*) malloc (MEMC);
    sprintf(KEY,"%s%s", key, keySuffix_optional ) ;
    if ( strcmp(string,KEY) == 0 ) { ISTAT = 1; }
    free(KEY); return(ISTAT);
  }

  // if we get here, there is no match.
  return(0);

} // end keyMatch

// ==============================================
bool keyMatchSim(int MXKEY, char *KEY, char *WORD, int keySource) {

  // Jul 20 2020                                     
  // special key-match for sim-inputs based on keySource:    
  //  FILE -> match with colon, and only MXKEY keys allowed                    
  //  ARG  -> match with or without colon, no limit to repeat keys 
  //    
  // if KEY has multiple space separated values, test them all.  
  // E.g., KEY = "GENSMEAR GEN_SMEAR" is equivalent to two
  // calls with KEY = GENSMEAR, and again with KEY = GEN_SMEAR

  bool IS_FILE = (keySource == KEYSOURCE_FILE);
  //  bool IS_ARG  = (keySource == KEYSOURCE_ARG );
  bool match = false ;
  int  MSKOPT = MSKOPT_PARSE_WORDS_STRING + MSKOPT_PARSE_WORDS_IGNORECOMMA;
  int  NKEY, ikey;
  char KEY_PLUS_COLON[MXPATHLEN], tmpKey[60];
  char fnam[] = "keyMatchSim";

  // ------------ BEGIN --------------                                          
  NKEY = store_PARSE_WORDS(MSKOPT,KEY, fnam);
  for(ikey=0; ikey < NKEY; ikey++ ) {
    get_PARSE_WORD(0, ikey, tmpKey, fnam );
    if ( IS_FILE ) {
      // read from file; key must have colon
      sprintf(KEY_PLUS_COLON, "%s%s", tmpKey, COLON);
      if ( NstringMatch( MXKEY, KEY_PLUS_COLON, WORD ) )
        { return(true); }
    }
    else {
      // read from command line arg, colon is optional              
      if ( keyMatch(WORD, tmpKey, COLON ) )  // COLON is optional suffix
        { return(true); }
    }
  }

  return(match);
} // end keyMatchSim                                                                                       

bool NstringMatch(int MAX, char *string, char *key) {

  // Created July 18 2020
  // Check for *string match to input *key, 
  // allowing up to MAX matches. MAX=1 -> uniqueMatch.
  //
  // Examples:
  // Initialize with
  //    NstringMatch(0, "INIT", "sim input file")
  //   
  // allow 1 and only 1 GENVERSION: key with
  //    NstringMatch(1, string, "GENVERSION:"); 
  //
  // allow up to 20 NON1A keys with
  //    NstringMatch(20, string, "NONIA:") ; 
  //
  // abort on OBSOLETE: key with
  //    NstringMatch(0, string, "OBSOLETE:") ; 
  //

  char *msgSource = STRING_UNIQUE.SOURCE_of_STRING ;
  char fnam[] = "NstringMatch";

  // ------------ BEGIN -------------

  if ( strcmp(string,STRINGMATCH_INIT) == 0 ) {
    // interpet *key  as "source of string" to store
    printf("  Initialize %s for %s\n", fnam, key); fflush(stdout);
    sprintf(STRING_UNIQUE.SOURCE_of_STRING, "%s", key);

    // init stuff for optional key dump
    STRING_UNIQUE.NLIST = STRING_UNIQUE.NKEY = 0 ;
    STRING_UNIQUE.DUMPKEY_FLAG = false ;
    if ( MAX < 0 ) { STRING_UNIQUE.DUMPKEY_FLAG = true; } 
        return(0);
  }

  // check option to print EVERY key
  if (  STRING_UNIQUE.DUMPKEY_FLAG ) { dumpUniqueKey(key);  }

  if ( strcmp(string,key) == 0 )
    { checkStringUnique(MAX,string,msgSource,fnam);  return(true); }
  else
    { return(false); }

} // end NstringMatch


int uniqueOverlap (char *string,char *key ) {

  // check Overlap string match up to length of key.
  // Example: 
  //   *key    = 'file='
  //   *string = 'file=anything' will return true.
  // 
  //  The overlap match must start at beginning of *string.
  //  Note that this function uses uniqueMatch util.

  int lenkey = strlen(key);
  int match ;
  char tmpString[1000];
  //  char fnam[] = "uniqueOverlap" ;
  // ---------- BEGIN -----------

  if ( strcmp(string,STRINGMATCH_INIT) == 0 )  
    {  NstringMatch( 0, STRINGMATCH_INIT, key); return(0); }

  if ( strcmp(string,STRINGMATCH_KEY_DUMP) == 0 )  
    {  NstringMatch(-1, STRINGMATCH_INIT, key); return(0); }

  strncpy(tmpString,string,lenkey); tmpString[lenkey]='\0';
  match = NstringMatch(1,tmpString,key);
  return(match);

} // end uniqueOverlap
 
void  checkStringUnique(int MAX, char *string, char *msgSource, char *callFun) {

  // Apr 2019
  // Utility to store strings and check if input *string is unique. 
  // If *string used more than MAX times,  abort with error message.
  //
  // Inputs:
  //   MAX       : max number of times string allowed to repeat
  //  *string    : string to check
  //  *msgSrouce : message about source; e.g., "sim-input file"
  //  *callFun   : name of calling function
  //
  // The latter two args are used only for error message.
  //
  // string = "INIT" -> initialize arrays.
  // 
  // Jul 17 2020: pass MAX arg.

  int i, NLIST, NFOUND=0 ;
  char *tmpString;
  bool LDMP ;
  char dumpString[] = "XXXZZZQQQ" ;  // "CLEAR" ;

  
  char fnam[200];
  concat_callfun_plus_fnam(callFun, "checkStringUnique", fnam);

  // --------------- BEGIN ------------

  if ( strcmp(string,STRINGMATCH_INIT) == 0 ) { 
    printf("  Initialize %s for %s\n", fnam, msgSource); fflush(stdout);
    STRING_UNIQUE.NLIST = 0;
    return ; 
  }

  NLIST = STRING_UNIQUE.NLIST ;

  if ( NLIST >= MXLIST_STRING_UNIQUE ) {
    sprintf(c1err,"NLIST=%d exceeds bound for dump", NLIST);
    sprintf(c2err,"Try increasing MXLIST_STRING_UNIQUE in sntools.h");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
  }


  for(i=0; i < NLIST; i++ ) {
    NFOUND = 0 ;
    tmpString = STRING_UNIQUE.STRING[i];
    if ( strcmp(tmpString,string) == 0 ) { 
      STRING_UNIQUE.NFOUND_STRING[i]++ ; 
      NFOUND = STRING_UNIQUE.NFOUND_STRING[i] ;
    }

    LDMP = ( strstr(string,dumpString) != NULL );
    if ( LDMP ) {
      printf(" xxx %s: string='%s'  tmpString[%d]=%s  NFOUND=%d  MAX=%d \n", 
	     fnam, string, i, tmpString, NFOUND, MAX); 
    }

    if ( NFOUND > MAX ) {
      sprintf(c1err,"%d  '%s' keys exceeds limit=%d in %s.", 
	      NFOUND, string, MAX, msgSource);
      sprintf(c2err," ");
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
    }

    // even if NFOUND > 0 , return to avoid storing same string 
    // more than onece.
    if ( NFOUND > 0 ) { return ; }
  }

  // - - - - - 
  // if we get here, NFOUND = 0, so add to list

  /*
  printf(" xxx %s: load UNIQUE.STRING[%d] = '%s' \n",
	 fnam, NLIST, string); fflush(stdout);
  */

  if ( MAX == 0 ) {
    sprintf(c1err,"Must remove obsolete '%s' key in %s", 
	    string, msgSource);
    sprintf(c2err,"  ");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
  }

  sprintf(STRING_UNIQUE.STRING[NLIST],"%s", string);
  STRING_UNIQUE.NFOUND_STRING[NLIST] = 1; // 7.17.2020
  STRING_UNIQUE.NLIST++ ;

  if ( STRING_UNIQUE.NLIST >= MXLIST_STRING_UNIQUE ) {
    sprintf(c1err,"%d unique %s strings exceeds bound.", 
	    STRING_UNIQUE.NLIST, msgSource );
    sprintf(c2err,"Check MXLIST_STRING_UNIQUE=%d", MXLIST_STRING_UNIQUE);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
  }

  return;

} // end checkStringUnique

void  dumpUniqueKey(char *key) {
  int i, NKEY = STRING_UNIQUE.NKEY ;
  bool EXIST = false ;
  char fnam[] = "dumpUniqueKey";

  // ----------- BEGIN -------------

  //  printf(" xxx %s: key = '%s' \n", fnam, key );

  if ( NKEY >= MXLIST_KEY_UNIQUE ) {
    sprintf(c1err,"NKEY=%d exceeds bound for dump", NKEY);
    sprintf(c2err,"Try increasing MXLIST_KEY_UNIQUE in sntools.h");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
  }

  //printf("\n# DUMP UNIQUE KEYS for %s\n", STRING_UNIQUE.SOURCE_of_STRING );
  for(i=0; i < NKEY; i++ ) {    
    if ( strcmp(key,STRING_UNIQUE.KEY[i]) == 0 ) { EXIST = true; }
  }
  
  if ( !EXIST ) {
    printf(" VALID_KEYNAME:  %4d   %s  \n", NKEY, key ); fflush(stdout);    
    STRING_UNIQUE.KEY[NKEY] = (char*) malloc( 60*sizeof(char) );
    sprintf(STRING_UNIQUE.KEY[NKEY], "%s", key);   
    STRING_UNIQUE.NKEY++ ;
  }

} // end void  dumpStringUniqueList


// ==========================================
void init_lightCurveWidth(void) {
  // ------------ BEGIN ---------------
  // mallac arrays so that they can be realloc later as NOBS increases
  LCWIDTH.LAST_NOBS = 10 ;
  int NTMP = LCWIDTH.LAST_NOBS ;
  LCWIDTH.TLIST_SORTED    = (double*)malloc( NTMP*sizeof(double) );
  LCWIDTH.MAGLIST_SORTED  = (double*)malloc( NTMP*sizeof(double) );
  LCWIDTH.FLUXLIST_SORTED = (double*)malloc( NTMP*sizeof(double) );
  LCWIDTH.INDEX_SORT      = (int   *)malloc( NTMP*sizeof(int)    );
  return ;

} // end init_lightCurveWidth

void   init_lightcurvewidth__(void) { init_lightCurveWidth(); }

double get_lightcurvewidth__(int *OPTMASK, int *NOBS, double *TLIST,
			     double *MAGLIST, int *ERRFLAG, char *FUNCALL ) {
  double width;
  width = get_lightCurveWidth(*OPTMASK,*NOBS,TLIST,MAGLIST,
			      ERRFLAG, FUNCALL);
  return(width);
}


double get_lightCurveWidth(int OPTMASK_LCWIDTH, int NOBS, 
			   double *TLIST, double *MAGLIST,
			   int *ERRFLAG, char *FUNCALL ) {

  // Created Aug 2017
  // For input light curve, return width (days) based on OPTMASK.
  // Inputs:
  //   OPTMASK_LCWIDTH  : bit-mask of options
  //   NOBS     : number of observations
  //   TLIST    : time (days) for each Obs
  //   MAGLIST  : mag for each Obs
  //   FUNCALL  : name of calling function (for error msg only)
  //
  //   Output
  //      ERRFLAG  : user warnings, error, etc.  ERRFLAG=0 for success.
  //      Function returns width in days. 
  //             If ERRFLAG != 0, Width -> -9.
  //
  // Feb 1 2019: add OPT_RISE (4-bit)
  //

  int  OPT_FWHM     = ( (OPTMASK_LCWIDTH & 1) > 0 ) ; // FWHM 
  int  OPT_MINMAX   = ( (OPTMASK_LCWIDTH & 2) > 0 ) ; // TMAX-TMIN
  int  OPT_RISE     = ( (OPTMASK_LCWIDTH & 4) > 0 ) ; // 10-100% rise time

  int  ERRFLAG_LOCAL = 0 ;
  int  obs, isort, obsFmax, FOUND ;
  int  LDUMP_DEBUG =  0 ; // brute-force prints for debug, then abort
  int  ORDER_SORT  = +1 ; // sort with increasing epochs.

  double Width = -9.0, MAG, FLUX, ARG, TMAX, FLUXMAX, T, F, T0,T1, F0,F1; 
  double THALF_lo, THALF_hi, T_FWHM, FHALF, FMIN  ;
  char fnam[] = "get_lightCurveWidth" ;

  // ------------------- BEGIN -------------------

  // error checks
  if ( OPTMASK_LCWIDTH == 0 ) {
    sprintf(c1err,"Invalid OPTMASK=%d passed by %s", 
	    OPTMASK_LCWIDTH, FUNCALL);
    sprintf(c2err,"Check valid options in function %s", fnam);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
  }


  // extend local 'sort' arrays with realloc when NOBS increases
  if ( NOBS > LCWIDTH.LAST_NOBS  ) {
    int MEMD = NOBS * sizeof(double);
    int MEMI = NOBS * sizeof(int);
    LCWIDTH.TLIST_SORTED    = (double*)realloc(LCWIDTH.TLIST_SORTED,   MEMD );
    LCWIDTH.MAGLIST_SORTED  = (double*)realloc(LCWIDTH.MAGLIST_SORTED, MEMD );
    LCWIDTH.FLUXLIST_SORTED = (double*)realloc(LCWIDTH.FLUXLIST_SORTED,MEMD );
    LCWIDTH.INDEX_SORT      = (int   *)realloc(LCWIDTH.INDEX_SORT,     MEMI );
  }

  // sort TLIST (since T=0 is usually at the end of the list)
  sortDouble(NOBS, TLIST, ORDER_SORT, LCWIDTH.INDEX_SORT );

  if ( LDUMP_DEBUG ) { printf("\n DEBUG DUMP of SORTED Tobs,mag: \n");  }

  // create local time-ordered lists for easier computation,
  // and store fluxes and epoch of peak flux
  TMAX=-999.0; FLUXMAX = 0.0 ; obsFmax=-9;
  for(obs=0; obs<NOBS; obs++ ) {
      isort = LCWIDTH.INDEX_SORT[obs];      
      T     = TLIST[isort];
      MAG   = MAGLIST[isort] ;
      LCWIDTH.TLIST_SORTED[obs]   = T; 
      LCWIDTH.MAGLIST_SORTED[obs] = MAG ;

      ARG = 0.4*(ZEROPOINT_FLUXCAL_nJy - MAG); // any ZP works here since only flux-vs-MJD shape matters
      FLUX = pow(TEN,ARG);
      LCWIDTH.FLUXLIST_SORTED[obs] = FLUX ;
      if ( FLUX > FLUXMAX ) { TMAX=T; FLUXMAX=FLUX; obsFmax=obs; }

      if ( LDUMP_DEBUG && MAG < 40.0 ) {
	printf("\t obs=%3d isort=%3d  T=%7.2f  MAG=%.2f  F=%10.6f\n",
	       obs, isort, T, MAG, FLUX ) ;
	fflush(stdout);
      }
  }


  // ----------- start -----------

  if ( OPT_MINMAX ) {
    // Tmin - Tmax option is for illustration only
    if ( NOBS > 1 ) 
      { Width = LCWIDTH.TLIST_SORTED[NOBS-1] - LCWIDTH.TLIST_SORTED[0]; }

  }
  else if ( OPT_FWHM ) {
     
    THALF_lo=THALF_hi = -9999.0; T_FWHM = -9.0 ;  
    FHALF=FLUXMAX/2.0 ; FMIN=0.1*FLUXMAX ;

    // find half max before peak
    FOUND=0;
    for (obs=obsFmax; obs>=0; obs-- ) {
      T=LCWIDTH.TLIST_SORTED[obs] ; F=LCWIDTH.FLUXLIST_SORTED[obs] ; 
      if ( F > FHALF ) { FOUND=0; THALF_lo=-9999.0 ; }
      if ( F < FHALF && F>FMIN && FOUND==0 ) {
	FOUND=1;
	T0 = T; T1=LCWIDTH.TLIST_SORTED[obs+1] ; 
	F0 = F; F1=LCWIDTH.FLUXLIST_SORTED[obs+1] ; 
	if ( LDUMP_DEBUG ) {
	  printf("\t xxx BEFORE PEAK T0=%.2f T1=%.2f  F0=%.3f F1=%.3f \n",
		 T0, T1, F0, F1 ); 
	}
	if ( F1 != F0 ) { THALF_lo = T0 + (T1-T0)*(FHALF-F0)/(F1-F0); }
      }
    }
    // next find half max after peak ... in case of 2nd bump,
    // identify last half-max epoch.
    FOUND=0;
    for (obs=obsFmax; obs<NOBS; obs++ ) {
      T=LCWIDTH.TLIST_SORTED[obs] ; F=LCWIDTH.FLUXLIST_SORTED[obs] ;
      if ( F > FHALF ) { FOUND=0; THALF_hi=-9.0 ; }
      if ( F < FHALF && F>FMIN && FOUND==0 ) {
	FOUND=1;
	T1 = T; T0=LCWIDTH.TLIST_SORTED[obs-1] ; 
	F1 = F; F0=LCWIDTH.FLUXLIST_SORTED[obs-1] ;
	if ( LDUMP_DEBUG ) {
	  printf("\t xxx AFTER PEAK T0=%.2f T1=%.2f  F0=%.3f F1=%.3f \n",
		 T0, T1, F0, F1 ); 
	}
	if ( F1 != F0 ) { THALF_hi = T0 + (T1-T0)*(FHALF-F0)/(F1-F0); }
      }
    }

    if ( THALF_lo > -9998. && THALF_hi > 0.0 ) 
      { T_FWHM = THALF_hi - THALF_lo; }

    Width = T_FWHM ;
    
  } // end OPT_FWHM
  
  else if ( OPT_RISE ) {
    
    // use existing 'HALF' variables, even though it's 10% of maxFlux.
    THALF_lo = -9999.0 ;  
    FHALF = 0.10*FLUXMAX ; FMIN=0.02*FLUXMAX ;

    FOUND=0;
    for (obs=obsFmax; obs>=0; obs-- ) {
      T=LCWIDTH.TLIST_SORTED[obs] ; F=LCWIDTH.FLUXLIST_SORTED[obs] ; 
      if ( F > FHALF ) { FOUND=0; THALF_lo=-9999.0 ; }
      if ( F < FHALF && F>FMIN && FOUND==0 ) {
	FOUND=1;
	T0 = T; T1=LCWIDTH.TLIST_SORTED[obs+1] ; 
	F0 = F; F1=LCWIDTH.FLUXLIST_SORTED[obs+1] ; 
	if ( LDUMP_DEBUG ) {
	  printf("\t xxx BEFORE PEAK T0=%.2f T1=%.2f  F0=%.3f F1=%.3f \n",
		 T0, T1, F0, F1 ); 
	}
	if ( F1 != F0 ) { THALF_lo = T0 + (T1-T0)*(FHALF-F0)/(F1-F0); }
      }
    }

    // Width = TMAX - T(10% of peakFlux)
    if ( THALF_lo > -9998. ) { Width = (TMAX - THALF_lo); }

  } // end OPT_RISE


  *ERRFLAG = ERRFLAG_LOCAL ; // load output arg
  LCWIDTH.LAST_NOBS = NOBS ;   // update last NOBS

  if ( LDUMP_DEBUG ) {
    printf("  Inputs:  OPTMASK=%d  FUNCALL=%s \n", OPTMASK_LCWIDTH, FUNCALL);
    printf("  Output:  WIDTH=%f  ERRFLAG=%d \n", Width, ERRFLAG_LOCAL);
    if ( OPT_FWHM ) {
      printf(" TMAX=%.3f : THALF(lo,hi,sum) = %.3f, %.3f, %.3f \n",
	     TMAX, THALF_lo, THALF_hi, T_FWHM );
    }

    debugexit(fnam); // friendly abort
  }

  return(Width);

} // end get_lightCurveWidth




// ==================================================
void  update_covMatrix(char *name, int OPTMASK, int MATSIZE,
		       double (*covMat)[MATSIZE], double EIGMIN, 
		       int *istat_cov ) {


  // May 2016
  // Part of re-factor to move code out of read_data so that
  // it can be used when reading simdata_biasCor also.
  // 
  // If covMat is not invertible, fix it.
  // Note that input covMat can change !!! 

  // Inputs:
  //  *name = name of SN, used for error msg only.
  //   OPTMASK: 
  //        += 1 -> abort on bad matrix
  //        += 2 -> allow some diag cov entries to be zero
  //        += 4 -> dump info for bad cov           
  //  
  //   MATSIZE = matrix size
  //   covMat  = matrix, MATSIZE x MATSIZE
  //
  // Outputs
  // *covMat    = fixed covMatrix 
  // *istat_cov =  0 if no change; 
  //            = -1 if covMat has changed.
  //            = -9 if any covMat element is -9 ==> undefined 
  //
  // Nov 9 2018:  
  //  + replace fortran rs_ with C version of rs using eispack.c[h] 
  //  + move function from SALT2mu.c into sntools.c
  //


  int nm = MATSIZE ;
  bool matz  ;
  int l, k, m, ierr, ipar, NBAD_EIGVAL ;
  int LDMP = 0; // (strcmp(name,"4249392") == 0);
  int ABORT_ON_BADCOV, ALLOW_ZERODIAG ;


  double eigval[MATSIZE];
  double eigvec[MATSIZE][MATSIZE];
  double eigvalOrig[MATSIZE], covOrig[MATSIZE][MATSIZE];
  double EIGEN_MIN ;

  char fnam[] = "update_covMatrix" ;

  // ----------------- BEGIN -----------------

  *istat_cov = 0;

  // check for -9 entries --> undefined.
  // If found, reset cov=0 and return istat_cov=-9
  for (l=0; l<MATSIZE ; ++l)  {         
    for (k=0; k<MATSIZE; ++k)  { 
      if ( fabs(covMat[l][k]+9.0) < 1.0E-6 ) {
	*istat_cov = -9 ;
	covMat[l][k] = 0.0 ;
      }
    }
  }
  if ( *istat_cov == -9 ) { return ; }

  // ------------------------
  // check OPTMASK bits
  
  ABORT_ON_BADCOV = ( (OPTMASK & 1) > 0 ) ;
  ALLOW_ZERODIAG  = ( (OPTMASK & 2) > 0 ) ;
  LDMP            = ( (OPTMASK & 4) > 0 ) ;

  // Find eigenvalues and eigenvectors, convention below
  // err[j][i]*eigvec[0][j] = eigval[0]*eigvec[0][i]

  if(LDMP) { printf("\t 1. xxx %s \n", fnam); fflush(stdout); }

  matz = true;
  ierr = rs(nm, &covMat[0][0], eigval, matz, &eigvec[0][0] );

  if(LDMP){ printf("\t 2. xxx %s \n", fnam); fflush(stdout); }

  EIGEN_MIN = 0.0 ;
  if ( ALLOW_ZERODIAG ) { EIGEN_MIN = -1.0E-6 ; }

  NBAD_EIGVAL = 0 ;
  for(ipar=0; ipar < MATSIZE; ipar++ )  { 
    if (eigval[ipar] <= EIGEN_MIN ) { NBAD_EIGVAL += 1; }  
  }

  // Check for illegal error matrix
  if (ierr == 0 && NBAD_EIGVAL == 0 ) { return ; }

  // check option to abort
  if ( ABORT_ON_BADCOV ) {
    print_preAbort_banner(fnam);
    for(l=0; l < MATSIZE; l++ ) {
      printf("\t par%d: Eigval=%f  EigVec=%f\n", 
	     l, eigval[l], eigvec[l][l] );
    }
    sprintf(c1err,"%s matrix not positive", name);
    sprintf(c2err,"ierr(rs)=%d  NBAD_EIGVAL=%d", ierr, NBAD_EIGVAL);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err); 
  }
  

  // ------------ FIX BAD COV -------------

  *istat_cov = -1 ;
        
  for (k=0; k < MATSIZE; k++)  { 
    eigvalOrig[k] = eigval[k] ;
    if ( eigval[k] < EIGMIN ) { eigval[k] = EIGMIN; }  
  }
 
  for (l=0;l<MATSIZE;++l)  {
    for (m=0;m<MATSIZE;++m)  {
      covOrig[l][m] = covMat[l][m] ;
      covMat[l][m] = 0.0;
      for (k=0;k<MATSIZE;++k) {
	covMat[l][m] += eigvec[k][l]*eigval[k]*eigvec[k][m];
      }
    }
  }

  // --------------------------------------
  // check option to dump info for cov fix
  if ( LDMP ) {
    printf("xxx -------- %s DUMP for SN=%s ------------- \n",  fnam, name);
    printf("xxx rsError=%i \n",	ierr);

    for(l=0; l < MATSIZE; l++ ) {
      printf(" xxx Eigenval_orig[%d] = %f -> %f \n", l, eigvalOrig[l], eigval[l] ); 
    }
    fflush(stdout);

    printf("xxx  COV_ORIG(mB,x1,c)       -->      COV_FIXED(mB,x1,c) \n");
    for(l=0; l < MATSIZE; l++ ) {
      printf("xxx  ");
      for (m=0;m<MATSIZE;++m) { printf("%8.5f ", covOrig[l][m] ); }
      printf("       ");
      for (m=0;m<MATSIZE;++m) { printf("%8.5f ", covMat[l][m] ); }
      printf("\n");
    }

    printf("\n"); fflush(stdout);

  } // end LDMP


  return ;

} // end update_covMat

void update_covmatrix__(char *name, int *OPTMASK, int *MATSIZE,
			 double (*covMat)[*MATSIZE], double *EIGMIN, 
			 int *istat_cov ) {  
  update_covMatrix(name, *OPTMASK, *MATSIZE, covMat,
		   *EIGMIN, istat_cov); 
} 



// *******************************************************
int store_PARSE_WORDS(int OPT, char *FILENAME, char *callFun ) {

  // Read FILENAME (ascii) and store each word to be fetched later
  // with next_PARSE_WORDS.
  // 
  // OPT  = -1 --> one-time init
  // OPT +=  1 --> parse file FILE
  // OPT +=  2 --> FILENAME is a string to parse, parse by space or comma
  // OPT +=  4 --> ignore comma in parsing string: space-sep only
  // OPT +=  8 --> ignore after comment char
  //                
  // Function returns number of stored words separated by either
  // space or comma.
  //
  // Jun 26 2018: free(tmpLine) --> fix awful memory leak
  // May 09 2019: refactor to allow option for ignoring comma in strings.
  // Jul 20 2020: new option to ignore comment char and anything after
  // Jul 31 2020: add abort trap on too-long string length
  // Aug 26 2020: new FIRSTLINE option to read only 1st line of file.
  // Feb 26 2021: for FIRSTLINE, read 5 lines for safety.
  // Feb 18 2022: read 2 lines for FIRSTLINE
  // Aug 31 2023: minor refactor to handle strlen > 10k (see NWD_APPROX)
  // Nov 16 2023: pass callFun arg for abort message
  // Apr 03 2026: require NWD>0 as part of logic to immediately return

  bool DO_STRING       = ( (OPT & MSKOPT_PARSE_WORDS_STRING) > 0 );
  bool DO_FILE         = ( (OPT & MSKOPT_PARSE_WORDS_FILE)   > 0 );
  bool CHECK_COMMA     = ( (OPT & MSKOPT_PARSE_WORDS_IGNORECOMMA) == 0 );
  bool IGNORE_COMMENTS = ( (OPT & MSKOPT_PARSE_WORDS_IGNORECOMMENT) > 0 );
  bool FIRSTLINE       = ( (OPT & MSKOPT_PARSE_WORDS_FIRSTLINE) > 0 );
  int LENF = strlen(FILENAME);
  int NWD, MXWD, iwdStart=0, GZIPFLAG, iwd, nline ;
  int NWD_APPROX, i;
  char LINE[MXCHARLINE_PARSE_WORDS], *pos, sepKey[4] = " ";
  FILE *fp;
  PARSE_WORDS.DEBUG_FLAG = 0; // (LENF > 6665000);
  int LDMP =  PARSE_WORDS.DEBUG_FLAG ;

  char fnam[200];
  concat_callfun_plus_fnam(callFun, "store_PARSE_WORDS", fnam);
  // ------------- BEGIN --------------------

  if ( LENF == 0  ) { PARSE_WORDS.NWD = 0 ; return(0); }

  // if input file (or string) is the same as before,
  // just return since everything is still stored.

  //  printf(" xxx %s: compare '%s' against '%s'  NWD=%d\n", 
  //	 fnam, PARSE_WORDS.FILENAME, FILENAME, PARSE_WORDS.NWD);

  bool MATCH = ( strcmp(PARSE_WORDS.FILENAME,FILENAME)==0 ); 
  if ( LENF > 0 && PARSE_WORDS.NWD>0 && MATCH ) 
    { return(PARSE_WORDS.NWD); }

  if ( LDMP ) {
    printf("\n");
    printf(" xxx %s: -----------------------------------------------\n",
	   fnam );
    printf(" xxx %s: OPT=%2d  BUFSIZE=%d  LEN(FILENAME)=%d  \n", 
	   fnam, OPT, PARSE_WORDS.BUFSIZE, LENF ); 
    printf(" xxx %s: FILENAME='%200.200s'\n", 	
	   fnam, FILENAME ); 

    printf(" xxx %s: DO[STRING,FILE]=%d,%d  CHECK_COMMA=%d \n",
	   fnam, DO_STRING, DO_FILE, CHECK_COMMA);
    printf(" xxx %s: IGNORE_COMMENTS=%d  FIRSTLINE=%d \n",
	   fnam, IGNORE_COMMENTS, FIRSTLINE);

    fflush(stdout);
  }

  if ( OPT < 0 ) {
    PARSE_WORDS.BUFSIZE = PARSE_WORDS.NWD = 0 ;
    PARSE_WORDS.FILENAME[0] = 0 ;
    NWD = 0 ;
    return(NWD);
  }
  else if ( DO_STRING ) {
    // FILENAME is a string to parse
   
    char *tmpLine = (char*) malloc( (LENF+10)*sizeof(char) );
    sprintf(tmpLine, "%s", FILENAME); // Mar 13 2019
    if ( CHECK_COMMA && strchr(tmpLine,COMMA[0]) != NULL ) 
      { sprintf(sepKey,"%s", COMMA); }

    // check number of anticipated words (Aug 31 2023).
    // For sepKey=' ', NWD_APPROX could be an over-estimate if some
    // words are separated by multiple spaces.
    // For sepKey=',', NWD_APPROX is exact NWD.
    NWD_APPROX= 1; // even with no keySep there is first word
    for (i=0; tmpLine[i]; i++)  { NWD_APPROX += (tmpLine[i] == sepKey[0] ); }

    malloc_PARSE_WORDS(NWD_APPROX) ;    MXWD = PARSE_WORDS.BUFSIZE ;

    splitString2(tmpLine, sepKey, MXWD,
		 &NWD, &PARSE_WORDS.WDLIST[0] ); // <== returned

    PARSE_WORDS.NWD = NWD ;

    if ( NWD >= MXWD ) {
      sprintf(c1err,"NWD=%d exceeds bound of  MXWD=%d", NWD, MXWD);
      sprintf(c2err,"NWD_APPROX=%d ", NWD_APPROX);
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
    }
  
    if ( LDMP ) 
      { printf(" xxx %s NWD=%d  MXWD=%d  LENF=%d\n", 
	       fnam, NWD, MXWD, LENF);     fflush(stdout);
      }

    // check that string lengths don't overwrite bounds (July 2020)
    for(iwd=0; iwd < NWD; iwd++ ) {
      int lwd = strlen(PARSE_WORDS.WDLIST[iwd]);
      if ( lwd >= MXCHARWORD_PARSE_WORDS ) {
	print_preAbort_banner(fnam); 
	printf("  split tmpLine = \n '%s' \n", tmpLine);
	sprintf(c1err,"split string len = %d for iwd=%d " 
		"(see tmpLine above)",	 lwd, iwd);
	sprintf(c2err,"Check MXCHARWORD_PARSE_WORDS=%d ", 
		MXCHARWORD_PARSE_WORDS);
	errmsg(SEV_FATAL, 0, fnam, c1err, c2err); 
      }
    }
    
    free(tmpLine);
  }
  else if ( DO_FILE ) {
    // read text file
    fp = open_TEXTgz(FILENAME,"rt", 0, &GZIPFLAG, fnam );
    if ( !fp ) {
      sprintf(c1err,"Could not open text file ");
      sprintf(c2err,"%s", FILENAME);
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err); 
    }
    NWD = PARSE_WORDS.NWD = nline = LINE[0] = 0 ;
    while( fgets(LINE, MXCHARLINE_PARSE_WORDS, fp)  != NULL ) {
      if ( strlen(LINE) == 0 ) { continue; }
      nline++ ;
      malloc_PARSE_WORDS(PARSE_WORDS.NWD);

      if ( (pos=strchr(LINE,'\n') ) != NULL )  { *pos = '\0' ; }

      if ( PARSE_WORDS.NWD < MXWORDFILE_PARSE_WORDS ) 
	{ iwdStart = PARSE_WORDS.NWD; }

      splitString2(LINE, sepKey, MXWORDLINE_PARSE_WORDS, 
		   &NWD, &PARSE_WORDS.WDLIST[iwdStart] ); // <== returned

      if ( IGNORE_COMMENTS ) { // 7.2020
	int NWD_TMP = 0 ; bool FOUND_COMMENT=false;  char *ptrWD ;
	for(iwd = iwdStart; iwd < (iwdStart + NWD); iwd++ ) {
	  ptrWD = PARSE_WORDS.WDLIST[iwd] ; 
	  if ( commentchar(ptrWD) ) { FOUND_COMMENT = true ; }
	  if ( !FOUND_COMMENT ) { NWD_TMP++; }
	}
	NWD = NWD_TMP; // reset NWD to ignore comments
      }
      PARSE_WORDS.NWD += NWD;
      if ( FIRSTLINE && nline > 2 ) { break; }
    } // end while
    NWD = PARSE_WORDS.NWD ;

    check_EOF(fp, FILENAME, fnam, nline); 

    fclose(fp);
  }
  else {
    sprintf(c1err,"Invalid OPT=%d with FILENAME='%s'", OPT, FILENAME);
    sprintf(c2err,"grep MSKOPT_PARSE $SNANA_DIR/src/sntools.c ");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err); 
  }


  if ( NWD >= MXWORDFILE_PARSE_WORDS ) {
    sprintf(c1err,"NWD=%d exceeds bound, MXWORDFILE_PARSE_WORDS=%d ",
	    NWD, MXWORDFILE_PARSE_WORDS);
    sprintf(c2err,"Check '%s' ", FILENAME);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err); 
  }

  // abort on tabs
  int NTAB=0;
  for(iwd=0; iwd < NWD; iwd++ ) 
    {  if ( PARSE_WORDS.WDLIST[iwd][0] == '\t' ) { NTAB++ ; }   }
  if ( NTAB > 0 ) {
    sprintf(c1err,"Found %d invalid tabs.", NTAB);
    sprintf(c2err,"Check '%s' ", FILENAME);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);    
  }


  if ( LENF < MXPATHLEN ) 
    { sprintf(PARSE_WORDS.FILENAME, "%s", FILENAME); }
  else
    { PARSE_WORDS.FILENAME[0] = 0 ; }


  if ( LDMP ) {
    printf(" xxx %s: NWD_STORE = %d \n", fnam, NWD);
    printf("\n");
    fflush(stdout);
  }

  return(NWD);;

} // end store_PARSE_WORDS

int store_parse_words__(int *OPT, char *FILENAME, char *callFun) 
{ return store_PARSE_WORDS(*OPT, FILENAME, callFun); }


void malloc_PARSE_WORDS(int NWD) {
  int ADDBUF    = ADDBUF_PARSE_WORDS ;  // number of words to store or add
  int MXCHARWD  = MXCHARWORD_PARSE_WORDS ;
  int iwd, WD0, WD1, BUFSIZE, IFLAG=0 ;
  char fnam[] = "malloc_PARSE_WORDS" ;

  // ------------- BEGIN ----------------

  /*
  printf(" xxx %s: BUFSIZE = %d  (NWD=%d) \n", 
  fnam, PARSE_WORDS.BUFSIZE, NWD ); */

  if ( PARSE_WORDS.DEBUG_FLAG ) {
    printf(" xxx %s: NWD=%d  BUFFSIZE=%d MXWORDLINE_PARSE_WORDS=%d \n",
	   fnam, NWD, PARSE_WORDS.BUFSIZE, MXWORDLINE_PARSE_WORDS);
    fflush(stdout);
  }

  if ( PARSE_WORDS.BUFSIZE == 0 ) {
    PARSE_WORDS.WDLIST    = (char**) malloc( ADDBUF*sizeof(char*) );
    PARSE_WORDS.BUFSIZE  += ADDBUF ;
    WD0 = 0;  WD1 = PARSE_WORDS.BUFSIZE ;
    IFLAG=1;
  }
  else if ( NWD > PARSE_WORDS.BUFSIZE - MXWORDLINE_PARSE_WORDS ) {
    WD0                   = PARSE_WORDS.BUFSIZE ;
    PARSE_WORDS.BUFSIZE  += ADDBUF ;
    WD1                   = PARSE_WORDS.BUFSIZE ;

    BUFSIZE               = PARSE_WORDS.BUFSIZE ;

    if ( PARSE_WORDS.DEBUG_FLAG ) {
      printf(" xxx %s: realloc WDLIST with BUFFSIZE=%d \n",
	     fnam, BUFSIZE); fflush(stdout);
    }

    PARSE_WORDS.WDLIST    = 
      (char**) realloc(PARSE_WORDS.WDLIST, BUFSIZE*sizeof(char*) );
    IFLAG=2;    
  }

  else {
    IFLAG=3;
    return ;
  }

  
  for(iwd=WD0; iwd < WD1; iwd++ ) {
    PARSE_WORDS.WDLIST[iwd]  = (char*) malloc( MXCHARWD*sizeof(char) );
    PARSE_WORDS.WDLIST[iwd][0] = 0 ;
  }

  (void)IFLAG;

  return ;

} // end malloc_PARSE_WORDS


void get_PARSE_WORD(int langFlag, int iwd, char *word, char *callFun) {

  // Code-language flag:
  // langFlag=0 ==> called by C code  ==> do NOT leave pad space
  // langFlag=1 ==> called by fortran ==> leave pad space
  //
  // Jun 12 2025: long overdue addition of *callFun arg to use in abort message

  int NWD = PARSE_WORDS.NWD ;
  char fnam[200] = "get_PARSE_WORD" ;
  concat_callfun_plus_fnam(callFun, "get_PARSE_WORDS", fnam);

  // ----------- BEGIN ---------

  if ( iwd >= NWD ) {
    print_preAbort_banner(fnam);
    int i;

    printf("  PARSE_WORDS.FILENAME = '%s'\n", PARSE_WORDS.FILENAME);
    for(i=0; i < NWD; i++ ) 
      { printf("\t word(%d) = '%s' \n", i, PARSE_WORDS.WDLIST[i]) ;}

    sprintf(c1err,"iwd=%d exceeds NWD_STORE=%d", iwd, NWD);
    sprintf(c2err,"Check FILENAME ");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err); 
  }
  
  sprintf(word, "%s", PARSE_WORDS.WDLIST[iwd] );
  if ( langFlag==0 ) 
    { trim_blank_spaces(word); }  // remove <CR>
  else
    { strcat(word," "); }     // extra space for fortran
  
  return ;
} // end get_PARSE_WORD

void get_PARSE_WORD_INT(int langFlag, int iwd, int *i_val, char *callFun) {
  char word[100];   get_PARSE_WORD(langFlag, iwd, word, callFun);
  sscanf(word, "%d", i_val);
}
void get_PARSE_WORD_FLT(int langFlag, int iwd, float *f_val, char *callFun) {
  char word[100];   get_PARSE_WORD(langFlag, iwd, word, callFun);
  sscanf(word, "%f", f_val);
}
void get_PARSE_WORD_NFLT(int langFlag, int NFLT, int iwd, float *f_val, char *callFun) {
  // Created Dec 10 2021
  // return NFLT floats from store_PARSE_WORDS starting at iwd
  int i;
  for(i=0; i < NFLT; i++ ) { 
    get_PARSE_WORD_FLT(langFlag, iwd+i, &f_val[i], callFun);
  }
}  // end get_PARSE_WORD_NFLT

void get_PARSE_WORD_NFILTDEF(int langFlag, int iwd, float *f_val, char *callFun) {
  // Created Dec 10 2021
  // load NFILT words and store into f_val[ifilt_obs]
  int ifilt, ifilt_obs, NFILT = SNDATA_FILTER.NDEF;
  for ( ifilt=0; ifilt < NFILT; ifilt++ ) {
    ifilt_obs  = SNDATA_FILTER.MAP[ifilt];
    get_PARSE_WORD_FLT(langFlag, iwd+ifilt, &f_val[ifilt_obs], callFun ); 
  }

} // end get_PARSE_WORD_NFILTDEF

void get_PARSE_WORD_DBL(int langFlag, int iwd, double *d_val, char *callFun) {
  char word[100];   get_PARSE_WORD(langFlag, iwd, word, callFun );
  sscanf(word, "%le", d_val);
}

void get_parse_word__(int *langFlag, int *iwd, char *word, char *callFun) 
{ get_PARSE_WORD(*langFlag, *iwd, word, callFun ); }

void get_parse_word_int__(int *langFlag, int *iwd, int *i_val, char *callFun) 
{ get_PARSE_WORD_INT(*langFlag, *iwd, i_val, callFun); }

void get_parse_word_flt__(int *langFlag, int *iwd, float *f_val, char *callFun) 
{ get_PARSE_WORD_FLT(*langFlag, *iwd, f_val, callFun); }

void get_parse_word_dbl__(int *langFlag, int *iwd, double *d_val, char *callFun) 
{ get_PARSE_WORD_DBL(*langFlag, *iwd, d_val, callFun); }


// ******************************************
void parse_multiplier(char *inString, char *key, double *multiplier) {

  // Mar 2019
  //
  // Examples:
  //  inString(I)   key(I)   multiplier(O)
  // ----------------------------------------------
  //   CC_S15        CC_S15       1.0
  //   .3*CC_S15     CC_S15       0.3
  //   CC_S15*.3     CC_S15       0.3
  //   BLABLA        CC_S15       0.0

  int    MEMC  = 40*sizeof(char);
  int    LDMP = 0;
  int    NSPLIT ;
  char  *splitValues[2], *cnum = NULL ;
  char star[] = "*" ;
  char fnam[] = "parse_multiplier" ;

  // ----------------- BEGIN ----------------

  if ( strstr(inString,key) == NULL ) { 
    *multiplier = 0.0;
  }
  else if ( strcmp(inString,key) == 0 ) {
    *multiplier = 1.0;
  }
  else {
    // do the parsing; start by splitting string around *
    splitValues[0] = (char*)malloc(MEMC);  
    splitValues[1] = (char*)malloc(MEMC);
    splitString(inString, star, fnam, 3,      // inputs
		&NSPLIT, splitValues );      // outputs         
    
    if ( strcmp(splitValues[0],key) == 0 ) 
      { cnum = splitValues[1]; }
    else if ( strcmp(splitValues[1],key) == 0 ) 
      { cnum = splitValues[0]; }
    else {
      sprintf(c1err,"Cannot find key='%s' after splitting string='%s'",
	      key, inString);
      sprintf(c2err,"Something is messed up.");
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err); 
    }
    sscanf(cnum, "%le", multiplier ); // load output arg

    free(splitValues[0]);  free(splitValues[1]);
  }

  if ( LDMP ) {
    printf(" xxx ----------------------------- \n");
    printf(" xxx %s DUMP: \n", fnam);
    printf(" xxx inString = '%s'  key='%s' \n", inString, key);
    printf(" xxx multiplier = %le \n", *multiplier );
    debugexit(fnam);
  }

  return ;

} // end parse_multiplier

// ===========================================
void init_GENPOLY(GENPOLY_DEF *GENPOLY) {
  int o;
  GENPOLY->ORDER = -9;
  for(o=0; o < MXORDER_GENPOLY; o++ ) {
    GENPOLY->COEFF_RANGE[o][0] = 0.0 ;
    GENPOLY->COEFF_RANGE[o][1] = 0.0 ;
  }
} // end init_GENPOLY

void parse_GENPOLY(char *stringPoly, char *varName, 
		   GENPOLY_DEF *GENPOLY, char *callFun) {

  // Mar 23 2019  
  // parse input stringPoly and load GENPOLY structure with 
  // polynomial of arbitrary order (up to 20).
  //
  // Examples:
  //  stringPoly = "1.0,.034,1.0E-4" 
  //     --> load 2nd order polynominal
  //  stringPoly = "0.9:1.1,.034,1.0E-4,2.2E-8" 
  //     --> load 3rd order polynominal, and a0 coefficient
  //         range is 0.9 to 1.1 for random selection.
  //
  // Input *callFun is for error or debug msg only.
  //
  // Be carefull to parse both commas and colons
  //
  // Mar 22 2020: pass varName and load it.
  //

  int MEMC    = sizeof(char);
  int MXSPLIT = MXORDER_GENPOLY;
  int LDMP    = 0 ;

  int o, NSPLIT, NRANGE, ORDER ;
  double DVAL0, DVAL1 ;
  char *splitValue[MXORDER_GENPOLY], *splitRange[2];
  char *tmpVal, colon[] = ":", comma[] = "," ;

  char fnam[200] ; 
  concat_callfun_plus_fnam(callFun, "parse_GENPOLY", fnam);

  // ----------- BEGIN ------------

  sprintf(GENPOLY->STRING, "%s", stringPoly );
  sprintf(GENPOLY->VARNAME,"%s", varName ); // Mar 22 2020

  for(o=0; o < MXSPLIT; o++ ) 
    { splitValue[o] = (char*)malloc( 40*MEMC); }

  splitRange[0] = (char*)malloc( 40*MEMC);
  splitRange[1] = (char*)malloc( 40*MEMC);

  splitString(stringPoly, comma, fnam, MXSPLIT,      // inputs
              &NSPLIT, splitValue );      // outputs         

  ORDER = NSPLIT-1;
  GENPOLY->ORDER = ORDER ;

  // loop over each poly coeff and check for colon separating range
  for(o=0; o <= ORDER ; o++ ) {
    tmpVal = splitValue[o] ;
    if ( strstr(tmpVal,colon) == NULL ) {
      sscanf(tmpVal, "%le", &DVAL0 ); DVAL1=DVAL0;
    }
    else {
      splitString(tmpVal, colon, fnam, 4,
		  &NRANGE, splitRange );  // outputs
      if ( NRANGE != 2 ) {
	sprintf(c1err,"NRANGE=%d for order=%d. Expect 2 args"
		" around one colon.", 	NRANGE, o);
	sprintf(c2err,"Check %s element of %s", 
		tmpVal, stringPoly );
	errmsg(SEV_FATAL, 0, fnam, c1err, c2err); 
      }
      sscanf(splitRange[0], "%le", &DVAL0 ); 
      sscanf(splitRange[1], "%le", &DVAL1 ); 
    }
    
    if ( DVAL1 < DVAL0 ) {
      sprintf(c1err,"Invalid range for poly-order %d ",  o);
      sprintf(c2err,"%s has 2nd value smaller than 1st.", tmpVal);
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err); 
    }

    GENPOLY->COEFF_RANGE[o][0] = DVAL0;
    GENPOLY->COEFF_RANGE[o][1] = DVAL1;

  } // end loop over poly terms

  for(o=0; o < MXSPLIT; o++ )  { free(splitValue[o]); }
  free(splitRange[0]);
  free(splitRange[1]);

  if ( LDMP ) {
    printf("\n xxx ======== %s DUMP =========== \n", fnam );
    printf(" xxx calling function: %s \n", callFun);
    printf(" xxx input stringPoly = '%s' \n", stringPoly);
    printf(" xxx NORDER = %d \n", ORDER );
    for(o=0; o <= ORDER; o++ ) {
      DVAL0 = GENPOLY->COEFF_RANGE[o][0];
      DVAL1 = GENPOLY->COEFF_RANGE[o][1];
      if ( DVAL1 > DVAL0 ) 
	{ printf(" xxx A%d : %le to %le \n", o, DVAL0, DVAL1); }
      else
	{ printf(" xxx A%d : %le \n", o, DVAL0 ); }
      fflush(stdout);
    }
    
    //    debugexit(fnam);
  } // end LDMP

  return ;

} // end parse_GENPOLY

void print_GENPOLY(GENPOLY_DEF *GENPOLY) {

  int ORDER = GENPOLY->ORDER;
  char fnam[] = "print_GENPOLY" ;

  // -------- BEGIN --------

  printf(" %s: %s is ORDER=%d polyFun (input string=%s) \n",
	 fnam, GENPOLY->VARNAME, ORDER, GENPOLY->STRING);
  fflush(stdout);

  /* xxxx  
  printf("\t NORDER = %d \n", ORDER );
  int o;
  for(o=0; o <= ORDER; o++ ) {
      DVAL0 = GENPOLY->COEFF_RANGE[o][0];
      DVAL1 = GENPOLY->COEFF_RANGE[o][1];
      fflush(stdout);
      }
  xxxxxxx */

} // end print_GENPOLY

void copy_GENPOLY(GENPOLY_DEF *GENPOLY_IN, GENPOLY_DEF *GENPOLY_OUT) {

  // Created April 5 2021
  // For input GENPOLY_IN, copy it to GENPOLY_OUT.

  int ORDER = GENPOLY_IN->ORDER ;
  int o;
  // ------- BEGIN ---------

  sprintf(GENPOLY_OUT->STRING,  "%s", GENPOLY_IN->STRING);
  sprintf(GENPOLY_OUT->VARNAME, "%s", GENPOLY_IN->VARNAME);
  GENPOLY_OUT->ORDER = GENPOLY_IN->ORDER ;

  for(o=0; o <= ORDER; o++ ) {
    GENPOLY_OUT->COEFF_RANGE[o][0] = GENPOLY_IN->COEFF_RANGE[o][0];
    GENPOLY_OUT->COEFF_RANGE[o][1] = GENPOLY_IN->COEFF_RANGE[o][1];
  }

  return;
} // end copy_GENPOLY


double eval_GENPOLY(double VAL, GENPOLY_DEF *GENPOLY, char *callFun) {

  // Mar 2019
  // evaluate polynominal for input value 'val'.
  // Note that random numbers are used for ranges.
  // here we avoid using slow 'pow' function.

  int o, ORDER = GENPOLY->ORDER;
  double VALPOLY = 0.0 ;
  double VALPOW  = 1.0 ;
  double COEFF_RANGE[2], RANCOEFF;
  int LDMP = 0 ;

  char fnam[200];
  concat_callfun_plus_fnam(callFun, "eval_GENPOLY", fnam);

  // ---------- begin ------------

  for(o=0; o <= ORDER; o++ ) {
    COEFF_RANGE[0] = GENPOLY->COEFF_RANGE[o][0];
    COEFF_RANGE[1] = GENPOLY->COEFF_RANGE[o][1];

    if ( COEFF_RANGE[0] < COEFF_RANGE[1] ) 
      { RANCOEFF = getRan_Flat ( 2, COEFF_RANGE ) ; }
    else
      { RANCOEFF = COEFF_RANGE[0]; }

    VALPOLY += RANCOEFF * VALPOW ;
    VALPOW = VALPOW * VAL;
  }

  if ( ORDER < 0 ) {
    sprintf(c1err,"Undefined POLYNOMIAL " );
    sprintf(c2err,"VAL=%le  POLYSTRING='%s' ", VAL, GENPOLY->STRING);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err); 
  }

  if ( LDMP ) {
    printf(" xxx --------------------------------------------- \n");
    printf(" xxx %s DUMP for VAL=%le  and POLY='%s\n", 
	   fnam, VAL, GENPOLY->STRING );
    printf(" xxx ORDER=%d   VALPOLY = %le \n", ORDER, VALPOLY );
  }

  return(VALPOLY);

} // end eval_GENPOLY

// ====================================
const gsl_rng_type *T_Poisson ;
gsl_rng *r_Poisson ;

int getRan_Poisson(double mean){

  // Created DEc 27 2017
  // Return random Poisson integer from input mean.


  unsigned int k=0 ;

  // change random seed with gsl_rgn_set ??

  if ( mean < 1.0E-12 ) {
    gsl_rng_env_setup();
    T_Poisson = gsl_rng_default;
    r_Poisson = gsl_rng_alloc(T_Poisson);   
    return(0);
  }

  k = gsl_ran_poisson (r_Poisson,mean);
  
  //  gsl_rng_free(r);

  return( (int)k );

} // end getRan_Poisson

void get_SNANA_VERSION(char *snana_version) { 

  if ( strlen(SNANA_VERSION_CURRENT) > 0 ) 
    { sprintf(snana_version, "%s", SNANA_VERSION_CURRENT);  }
  else
    { sprintf(snana_version,"NOT_FROM_GITHUB"); }
} 

void get_snana_version__(char *snana_version) 
{  get_SNANA_VERSION(snana_version); }


float get_SNANA_VERSION_FLOAT(char *snana_version) {
  // Oct 26 2020
  // Convert *snana_version string to float.
  // e.g. *snana_version = v10_78c -> return 10.78
  // e.g. *snana_version = v11_04b-3-dstewtf -> return 11.04
  //
  // Dec 2022: remove commit part of string: dash and anything after
  // Feb 2023: use more explicit found_dash logic for strings that 
  //            don't have dash (e.g., new tag)

  char snana_version_local[60];
  char *e          = strchr(snana_version, '-');
  bool found_dash  = ( e != NULL ) ;

  sprintf(snana_version_local, "%s", snana_version);

  if ( found_dash ) {
    int index_dash = (int)(e - snana_version);
    snana_version_local[index_dash] = 0 ;
  }

  double dval0 = atof(&snana_version_local[1]) ;
  double dval1 = atof(&snana_version_local[4]) ;
  float  fval = (float)(dval0 + dval1/100.0) ;

  return(fval);
} // end get_SNANA_VERSION_FLOAT

float get_snana_version_float__(char *snana_version)
{ return get_SNANA_VERSION_FLOAT(snana_version); }


bool correct_sign_vpec_data(char *snana_version_data) {

  // Jan 2021: if SNANA_VERSION key is not known, assume vpec sign is correct
  // Dec 2022: return True on blank string

  if ( strcmp(snana_version_data,"UNKNOWN") == 0 ) { return true; }
  if ( strlen(snana_version_data)           == 0 ) { return true; }

  float version_f = get_SNANA_VERSION_FLOAT(snana_version_data);
  if ( version_f < 11.02 )
    { return false; } // VPEC in FITS data has wrong sign convention
  else
    { return true; }  // has correct convention

} // end correct_sign_vpec_data

bool correct_sign_vpec_data__(char *snana_version_data) 
{ return correct_sign_vpec_data(snana_version_data); }


void INIT_SNANA_DUMP(char *STRING) {

  // Created Sep 21 2017
  // Parse input *STRING and load DUMP_STRING_INFO structure.
  // This string can be set in the analysis programs via 
  // &SNLCINP input  DUMP_STRING = 'BLA BLA'. For simulation ... (not yet).
  //
  // Example:
  // DUMP_STRING = 
  //  'FUN FLUXERRCALC  FILTERS iz  CIDLIST 5001,5002
  //      MJDRANGE 53662 53663 ABORT'
  //
  // Will trigger the dump in subroutine FLUXERRCALC for filters
  // i & z, CIDs 5001 & 5002, and within MJDRANGE given above.
  // CIDLIST is interpreated as a list of comma-separated strings.
  // The ABORT flag triggers an abort after all CIDs and FILTERS
  // have been processed.  The job will finish to completion if:
  // a) no ABORT flag, or b) CIDLIST includes an invalid CID, or
  // c) FILTERS includes an invalid filter. For completed jobs,
  // search the stdout for dump info.
  //
  // Default values:
  //   + CIDLIST   --> none
  //   + FILTERS   --> none
  //   + MJDRANGE  --> wide open (0 to 9999999)
  //
  //
  // List of functions integrated with this utility:
  //      file          function         date
  //     ----------------------------------------------
  //    snana.car     FLUXERRCALC     2017-09-21
  //        ... more later ...
  //

  int i;
  char fnam[] = "INIT_SNANA_DUMP" ;

  // --------------- BEGIN --------------

  DUMP_STRING_INFO.NCID      = 0 ;
  DUMP_STRING_INFO.NFILT     = 0 ;
  DUMP_STRING_INFO.ABORTFLAG = 0 ;
  for(i=0; i < MXCID_DUMP; i++ ) 
    { DUMP_STRING_INFO.NFILT_DONE[i] = 0 ; }

  DUMP_STRING_INFO.FUNNAME[0]  = 0 ;
  DUMP_STRING_INFO.FILTLIST[0] = 0 ;

  DUMP_STRING_INFO.MJDRANGE[0] = 0.0 ;
  DUMP_STRING_INFO.MJDRANGE[1] = 9999999. ;

  // bail if required key is not present
  if ( strstr(STRING,"FUN") == NULL ) { return ; }

  // - - - - - - - - - - - - - - - - 
#define MXWORD_DUMP_STRING 20
  char BLANK[] = " " ;
  int MXSPLIT = MXWORD_DUMP_STRING ;
  int Nsplit, iwd, NCID=0 ;
  char *ptrSplit[MXWORD_DUMP_STRING];
  char *wordList[MXWORD_DUMP_STRING];
  int  MEMC = 60 * sizeof(char);
  // allocate wordList and assign ptrSplit
  for(i=0; i < MXWORD_DUMP_STRING; i++) {
    wordList[i] = (char*) malloc ( MEMC ) ;
    ptrSplit[i] = wordList[i];
  }
  splitString(STRING, BLANK, fnam, MXSPLIT,
	      &Nsplit, ptrSplit) ;   // returned

  char *cwd0=wordList[0], *cwd1=wordList[0], *cwd2=wordList[0];
  for(iwd=0; iwd < Nsplit; iwd++ ) {
    cwd0 = wordList[iwd] ;
    if ( iwd < (Nsplit-1) ) { cwd1 = wordList[iwd+1] ; }
    if ( iwd < (Nsplit-2) ) { cwd2 = wordList[iwd+2] ; }

    if ( strcmp(cwd0,"FUN") == 0 ) 
      { sscanf(cwd1, "%s", DUMP_STRING_INFO.FUNNAME );  }

    if ( strcmp(cwd0,"FILTLIST") == 0 || strcmp(cwd0,"FILTERS")==0 )  { 
      sscanf(cwd1, "%s", DUMP_STRING_INFO.FILTLIST );  
      DUMP_STRING_INFO.NFILT = strlen(DUMP_STRING_INFO.FILTLIST);
    }

    if ( strcmp(cwd0,"MJDRANGE") ==0 ) {
      sscanf(cwd1, "%le", &DUMP_STRING_INFO.MJDRANGE[0] );  
      sscanf(cwd2, "%le", &DUMP_STRING_INFO.MJDRANGE[1] );  
    }

    if ( strcmp(cwd0,"ABORT") ==0 ) 
      { DUMP_STRING_INFO.ABORTFLAG=1; }  // no argument

    if ( strcmp(cwd0,"CID") ==0 || strcmp(cwd0,"CIDLIST")==0 ) { 
      char *ptrCCID[MXCID_DUMP],  comma[] = "," ;
      for(i=0;i<MXCID_DUMP;i++) {ptrCCID[i] = DUMP_STRING_INFO.CCIDLIST[i];}
      splitString(cwd1, comma, fnam, MXCID_DUMP, &NCID, ptrCCID) ;  
      DUMP_STRING_INFO.NCID = NCID;
    }

  } // end iwd loop

  // - - - - - -  print summary - - - - - - - - 

  char BANNER[100];
  sprintf(BANNER,"%s: dump instructions", fnam );
  print_banner(BANNER);
  printf("\t Function to Dump: '%s' \n", DUMP_STRING_INFO.FUNNAME  );
  printf("\t Filters  to Dump: '%s' \n", DUMP_STRING_INFO.FILTLIST );

  printf("\t CID list to Dump: ");
  for(i=0; i < NCID; i++ ) { printf("%s ", DUMP_STRING_INFO.CCIDLIST[i] ); }
  printf("\n");

  printf("\t Abort after Dump: %d \n",   DUMP_STRING_INFO.ABORTFLAG );
  printf("\n");

  fflush(stdout);
  //  debugexit(fnam); // xxx REMOVE

  return ;

} // end INIT_SNANA_DUMP

// ==========================================================
int CHECK_SNANA_DUMP(char *FUNNAME, char *CCID, char *BAND, double MJD) {

  int IFLAG = 0 ;
  int NCID  = DUMP_STRING_INFO.NCID ;
  int NFILT = DUMP_STRING_INFO.NFILT ;
  //  char fnam[] = "CHECK_SNANA_DUMP" ;

  // ------------ BEGIN ----------------

  if ( NCID == 0 ) { return(IFLAG); }

  // check function name
  if ( strcmp( DUMP_STRING_INFO.FUNNAME,FUNNAME) != 0 ) 
    { return(IFLAG); }

  // check valid band
  if ( strstr(DUMP_STRING_INFO.FILTLIST,BAND) == NULL ) 
    { return(IFLAG); } 

  // check valid CCID
  int i, ICID=-9;
  for(i=0; i < NCID; i++ ) {
    if ( strcmp(DUMP_STRING_INFO.CCIDLIST[i],CCID)==0 ) { ICID=i; }
  }
  if ( ICID < 0 ) { return(IFLAG); }

  // check valid MJD
  if ( MJD < DUMP_STRING_INFO.MJDRANGE[0] ) { return(IFLAG); }
  if ( MJD > DUMP_STRING_INFO.MJDRANGE[1] ) { return(IFLAG); }

  // - - - - - - - - - - -
  DUMP_STRING_INFO.NFILT_DONE[ICID]++  ;

  // if we get here, set IFLAG > 0
  IFLAG = DUMPFLAG_noABORT ; // default

  // if ABORTFLAG is set, abort only when all CID and FILTERS have
  // been dumped.
  if ( DUMP_STRING_INFO.ABORTFLAG ) {
    int NFILT_DONE, NOTDONE = 0 ;
    for(i=0; i < NCID; i++ ) {
      NFILT_DONE = DUMP_STRING_INFO.NFILT_DONE[i];
      if ( NFILT_DONE < NFILT ) { NOTDONE=1; }
    }
    if ( NOTDONE==0 ) { IFLAG = DUMPFLAG_withABORT; }
  }

  return(IFLAG);

} // end CHECK_SNANA_DUMP

void ABORT_SNANA_DUMP(void) {

  // user should call this routine if CHECK_SNANA_DUMP returns 2,
  // but call this after doing the last dump.
  // The dump here is a friendly dump, not Evil-Abort face dump.

  printf("\n Done with all user-requested DUMPs for: \n");
  printf("\t %d CIDs, FILTERS=%s, MJDRANGE=%.3f-%.3f\n",
	 DUMP_STRING_INFO.NCID, DUMP_STRING_INFO.FILTLIST,
	 DUMP_STRING_INFO.MJDRANGE[0], DUMP_STRING_INFO.MJDRANGE[1] 
	 );
  printf(" User requests ABORT after all DUMPs. Bye Bye. \n");
  fflush(stdout);
  exit(66);

} // end ABORT_SNANA_DUMP


// - - - - - - - -
void init_snana_dump__(char *STRING) { INIT_SNANA_DUMP(STRING); }

int  check_snana_dump__(char *FUNNAME, char *CCID, char *BAND, double *MJD) 
{  return ( CHECK_SNANA_DUMP(FUNNAME,CCID,BAND,*MJD) ) ; } 

void abort_snana_dump__(void) { ABORT_SNANA_DUMP(); }


// ==========================================
void read_SURVEYDEF(void) {

  // Re-written May 2023 by R.Kessler
  // Read SURVEY.DEF file and store ID for each survey.
  // Also check for optional geo location, e.g.,
  //    SURVEY:  LSST 12  geo:-30,-70
  // that can be used to compute airmass.

#define STRING_SURVEY "SURVEY:"

  char SURVEYDEF_FILE[2*MXPATHLEN], cline[MXPATHLEN], nameTmp[40];
  char sepKey[] = " " ;
  char **ptr_wdlist;
  int  MXWD_SURVEYDEF = 20;
  int  idTmp, NWD, i ;
  FILE *fp ;
  char fnam[] = "read_SURVEYDEF" ;

  // ------------ BEGIN ------------

  sprintf(SURVEYDEF_FILE,"%s/SURVEY.DEF", PATH_SNDATA_ROOT);
  fp = fopen(SURVEYDEF_FILE,"rt");
  check_file_pointer(fp, SURVEYDEF_FILE, "rt", fnam);

  // init each survey name to NULL
  for(idTmp=0; idTmp < MXIDSURVEY; idTmp++ ) { 
    sprintf(SURVEY_INFO.SURVEYDEF_LIST[idTmp],"NULL"); 
    SURVEY_INFO.geoLAT[idTmp]     = 99999.0 ;
    SURVEY_INFO.geoLON[idTmp]     = 99999.0 ;
    SURVEY_INFO.geoALT[idTmp]     = 0.0 ;
    SURVEY_INFO.sin_geoLAT[idTmp] = NULLFLOAT;
    SURVEY_INFO.cos_geoLAT[idTmp] = NULLFLOAT;
  }


  // malloc array of words to read for each line of SURVEY.DEF file
  ptr_wdlist   = (char**) malloc( MXWD_SURVEYDEF * sizeof(char*) );
  for(i=0; i < MXWD_SURVEYDEF; i++ ) 
    { ptr_wdlist[i] = (char*)malloc( 40*sizeof(char)) ; } 


  // read each line
  while ( fgets(cline, MXPATHLEN, fp)  != NULL ) {
    if ( commentchar(cline) ) { continue; }

    for(i=0; i < MXWD_SURVEYDEF; i++ ) { ptr_wdlist[i][0] = 0; }

    splitString(cline, sepKey, fnam, MXWD_SURVEYDEF,  // inputs 
    		&NWD, ptr_wdlist );         // outputs
    if ( NWD < 3 ) { continue; }

    if ( strcmp(ptr_wdlist[0],STRING_SURVEY) == 0 ) {

      sscanf(ptr_wdlist[1], "%s", nameTmp ); 
      sscanf(ptr_wdlist[2], "%d", &idTmp );

      if ( idTmp >= MXIDSURVEY ) {
	
        sprintf(c1err,"IDSURVEY=%d(%s) exceeds MXIDSURVEY=%d",
		idTmp, nameTmp, MXIDSURVEY);
        sprintf(c2err,"check $SNDATA_ROOT/SURVEY.DEF");
        errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
      }

      sprintf(SURVEY_INFO.SURVEYDEF_LIST[idTmp],"%s", nameTmp);

      // check for optional geo location on Earth
      if ( NWD >= 4 ) {	parse_geoSURVEYDEF(ptr_wdlist[3], idTmp);  } 

    } // end if SURVEY key

  } // end while


  // free memory
  for(i=0; i < MXWD_SURVEYDEF; i++ )     { free(ptr_wdlist[i]); }
  free(ptr_wdlist);

  return;

} // end read_SURVEYDEF

// =======================
void parse_geoSURVEYDEF(char *string_geo, int ID) {

  // Created May 16 2023 by R.Kessler
  // parse string_geo = 'geo:lat,lon:alt',
  // extract lat, long, and altidue (meters), and store for ID.

#define STRING_geo    "geo:"
#define MXWD_GEO      3
  int LEN_STR_geo = strlen(STRING_geo);
  int LDMP = 0 ;
  int NWD, i ;
  char str_coords[40], *ptr_wdlist[MXWD_GEO];
  double LAT, LON, ALT = -9.0, RAD=RADIAN ;
  char fnam[] = "parse_geoSURVEYDEF" ;

  // ------------ BEGIN ---------

  // check for 'geo:' in strings
  if ( strstr(string_geo,STRING_geo) == NULL ) { return; }

  for(i=0; i < MXWD_GEO; i++ ) 
    { ptr_wdlist[i] = (char*) malloc( 40*sizeof(char) );  }

  sprintf(str_coords,"%s", &string_geo[LEN_STR_geo]); // eveything after 'geo:'
  splitString(str_coords, COMMA, fnam, MXWD_GEO,  // inputs 
	      &NWD, ptr_wdlist );    // outputs

  // read required lat and lon
  sscanf(ptr_wdlist[0], "%le", &LAT );
  sscanf(ptr_wdlist[1], "%le", &LON );

  SURVEY_INFO.geoLAT[ID] = LAT ;
  SURVEY_INFO.geoLON[ID] = LON ;
  SURVEY_INFO.sin_geoLAT[ID] = sin(LAT*RAD) ;
  SURVEY_INFO.cos_geoLAT[ID] = cos(LAT*RAD) ;

  // read optional (but recommended) altitude (meters),
  // and store rough average values for temperature, pressure, vapor pressure
  // Ideally n(lambda) is computed for each observation and SIMLIB should be
  // updated to include index-of-refrac column.
  if ( NWD == 3 ) { 
    sscanf(ptr_wdlist[2], "%le", &ALT ); 
    SURVEY_INFO.geoALT[ID] = ALT;
    SURVEY_INFO.temperature_atmos[ID] = 20.0 - 0.006*ALT ;     // Celsius
    SURVEY_INFO.pressure_atmos[ID]    = pressure_atmos(ALT);   // mm Hg
    SURVEY_INFO.pwv_atmos[ID]         = 3.0*exp(-ALT/2000.0);  // mm Hg
  }


  if ( LDMP ) {
    printf(" xxx %s: SURVEY=%s ID=%d LAT=%f LON=%f \n",
	   fnam, SURVEY_INFO.SURVEYDEF_LIST[ID], ID, LAT, LON);
    fflush(stdout);
  }

  for(i=0; i < MXWD_GEO; i++ ) { free(ptr_wdlist[i]) ; }

  return;

} // // end parse_geoSURVEYDEF


// ==========================================                                   
int get_IDSURVEY(char *SURVEY) {
  // return integer IDSURVEY for input string *SURVEY
  int ID;
  //  char fnam[] = "get_IDSURVEY" ;     
  // -------------- BEGIN -------------  
  for(ID=0; ID < MXIDSURVEY; ID++ ) {
    if ( strcmp(SURVEY_INFO.SURVEYDEF_LIST[ID],SURVEY) == 0 )
      { return ID; }
  }

  return(-9);
} // end get_IDSURVEY 

void  get_geoSURVEY(int ID, double *LAT, double *LON) {

  //  char fnam[] = "get_geoSURVEY";

  *LAT = *LON = 999999.9 ;
  if ( ID >= 0 ) {
    *LAT  = SURVEY_INFO.geoLAT[ID];
    *LON  = SURVEY_INFO.geoLON[ID];
  }
  return ;
} // end get_geoSURVEY


// =====================================
void  print_SURVEY(int ID) {
  // Created Jun 2023 
  // print info about survey                                   

  // ----------- BEGIN ---------

  //  sprintf(BANNER,"SURVEY info:");
  //  print_banner(BANNER);

  printf("   Summary of SURVEY Site: \n");
  printf("\t SNANA IDSURVEY: %d \n", ID);
  printf("\t Instrument:     %s \n", SURVEY_INFO.SURVEYDEF_LIST[ID] );
  if ( SURVEY_INFO.geoLAT[ID] < 1000.0 ) {
    printf("\t geoLAT:       %f deg \n", SURVEY_INFO.geoLAT[ID] );
    printf("\t geoLON:       %f deg \n", SURVEY_INFO.geoLON[ID] );
    printf("\t geoALT:       %.0f meters \n", SURVEY_INFO.geoALT[ID] );
    printf("\t Pressure:     %.1f mm Hg \n",   SURVEY_INFO.pressure_atmos[ID] );
    printf("\t Temperature:  %.1f Celsius \n", SURVEY_INFO.temperature_atmos[ID] );
    printf("\t PWV:          %.1f mm Hg \n",   SURVEY_INFO.pwv_atmos[ID] );
  }

  printf("\n");
  fflush(stdout);

  return;
} // end print_SURVEY

// ============================================
int  exec_cidmask(int mode, int CID) {

  // Created Apri 2017 (code transfered from snana.car)
  // utility to store integer CIDs in bit mask (to save memory),
  // and to check if any CID-bit is set.  Used by simulation
  // and analysis to flag duplicates.

  // Inputs:
  //   mode =  0 --> allocate memory with MXCID=CID
  //   mode =  1 --> set CID'th bit
  //   mode =  2 --> return 1 if CID'th bit is set; 0 otherwise 
  //   mode = -1 --> free memory
  //
  // Apr 25 2017: bug fix, fmodf -> fmod for double

  int J, JBIT, NINT ;
  double dCID = (double)CID;
  char fnam[] = "exec_cidmask" ;

  // --------------- BEGIN -----------------

  if ( mode == 0 ) {
    NINT = (CID+1)/32 + 2 ;
    float xMB  = (float)(NINT*4)/1.0E6 ;
    printf("   Allocate %.2f MB for CIDMASK array "
	   "(to check duplicates)\n", xMB);  fflush(stdout);
    CIDMASK_LIST = (unsigned int*) malloc ( NINT * sizeof(unsigned int) ) ;
    MXCIDMASK = CID;
    NCIDMASK_LIST = NINT;
    for(J=0; J < NINT; J++ ) { CIDMASK_LIST[J]=0; }
    return(1);
  }
  else if ( mode == 1 ) {
    if ( CID > MXCIDMASK ) { return(0); }
    J = (CID/32) + 1 ;    JBIT = (int)fmod(dCID,32.0) ;
    CIDMASK_LIST[J] |= (1 << JBIT) ;
    /*
    printf(" xxx %s: CID=%2d --> J=%d JBIT=%2d  CIDMASK=%u,%u \n",
	   fnam, CID, J, JBIT, CIDMASK_LIST[1], CIDMASK_LIST[2] ); */
    return(1);
  }
  else if ( mode == 2 ) {
    J = (CID/32) + 1 ;    JBIT = (int)fmod(dCID,32.0) ;
    if ( (CIDMASK_LIST[J] & (1 << JBIT)) > 0 )
      { return(1); }
    else
      { return(0); }
  }
  else if ( mode == -1 ) {
    free(CIDMASK_LIST);
    return(1);
  }
  else {
    sprintf(c1err,"Invalid mode=%d for CID=%d", mode, CID);
    c2err[0] = 0 ;
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);     
  }

  return(1);

} // end exec_cidmask

int  exec_cidmask__(int *mode, int *CID) {  
  int istat = exec_cidmask(*mode,*CID); 
  return(istat);
}

void test_cidmask(void) {

  // test exec_cidmask function
#define NLIST 5
  int CIDLIST[NLIST] = { 4, 22, 23, 38, 78 } ;
  int i, CID, LSET ;
  int MXCID = 10000;
  char fnam[] = "test_cidmask";

  // ---------- BEGIN ----------
  
  exec_cidmask(0,MXCID);
  for(i=0; i < NLIST; i++ ) {
    CID = CIDLIST[i];
    exec_cidmask(1,CID);
  }

  for(CID=0; CID<100 ; CID++ ) {
    LSET = exec_cidmask(2,CID);
    printf(" xxx CID = %3d --> LSET=%d \n", CID, LSET);
    
  }

  fflush(stdout);
  debugexit(fnam);

  return ;

} // end test_cidmask


void extract_MODELNAME(char *STRING, char *MODELPATH, char *MODELNAME) {

  // Created Feb 22 2016
  // For input STRING = BLA
  //    return MODELPATH='' and MODELNAME=BLA
  // For input STRING = /project/models/SALT2/SALT2.ABC
  //    return MODELPATH=STRING and MODELNAME=SALT2.ABC
  //


  int LDMP = 0 ;
  int i,i2, lastSlash, LENSTR, ENVstat ;
  char fnam[] = "extract_MODELNAME" ;

  // ------------ BEGIN -----------

  MODELPATH[0] = MODELNAME[0] = 0 ;

  ENVstat   = ENVreplace(STRING,fnam,1);    // check for ENV
  (void)ENVstat;

  LENSTR    = strlen(STRING);
  lastSlash = -9;
  for(i=0; i < LENSTR; i++ ) {
    if ( STRING[i] == '/' ) { lastSlash=i; }
  }

  if ( lastSlash < 0 ) {
    sprintf(MODELNAME, "%s", STRING);
  }
  else {
    sprintf(MODELPATH, "%s", STRING);

    for(i=lastSlash+1; i < LENSTR; i++ ) {
      i2 = i - lastSlash - 1; 
      sprintf(&MODELNAME[i2], "%c", STRING[i] ); 
    } // end i loop over string chars

  } // end lastSlah if

  if ( LDMP ) {
    printf("\n xxx ------------------------------------------------- \n");
    printf(" xxx %s DUMP for STRING='%s=' \n", fnam, STRING);
    printf(" xxx lastSlash = %d \n", lastSlash);
    printf(" xxx MODELPATH = '%s' \n", MODELPATH);
    printf(" xxx MODELNAME = '%s' \n", MODELNAME);
    printf("\n");
    fflush(stdout);
  }

  return ;

} // end extract_MODELNAME

void extract_modelname__(char *STRING, char *MODELPATH, char *MODELNAME) {
  extract_MODELNAME(STRING, MODELPATH, MODELNAME);
}

// ************************************
void parse_commaSepList(char *item_name, char *item, int MAX_ITEM, int MXCHAR,
			int *n_item, char ***arrayList ) {

  // Created Oct 2020
  // Utility to split comma-sep (or space-sep) string *item and return number 
  // of items (n_item) and char arrayList[i]
  //  Inputs:
  //    *item_name : descriptor (for error message)
  //    *item      : comma-sep list
  //    MAX_ITEM   : abort if more than this many items
  //    MXCHAR     : allocate MXCHAR length per item
  //
  //  Output
  //    *n_item   : number of items in *item
  //    arrayList : array of individual items (note malloc done here)
  //
  // Oct 2023: update to work for space-sep or comma sep strings
  //
  // - - - -
  int i;
  int MEMC = MXCHAR * sizeof(char);
  char sep[40];
  char fnam[] = "parse_commaSepList" ;
  char fnam_plus_item_name[100];

  // ---------- BEGIN --------------
  // first allocate memory for file names 
  *arrayList = (char**)malloc( MAX_ITEM*sizeof(char*));
  for(i=0; i < MAX_ITEM; i++ ) 
    { (*arrayList)[i] = (char*)malloc(MEMC); }

  // bail on blank string
  if ( strlen(item) == 0 ) { *n_item=0; return; }

  // split item string
  if ( strstr(item,COMMA) != NULL ) 
    { sprintf(sep,"%s",COMMA); }
  else
    { sprintf(sep," "); }

  sprintf(fnam_plus_item_name, "%s(%s)", fnam, item_name);
  splitString(item, sep, fnam_plus_item_name, MAX_ITEM,    // inputs
	      n_item, *arrayList );                         // outputs 
  
  char *f0 = *arrayList[0];
  if ( IGNOREFILE(f0) ) { *n_item = 0 ; }

} // end parse_commaSepList


// *****************************************************
void FILTER_REMAP_INIT(char *remapString, char *VALID_FILTERLIST,
		       int *NFILT_REMAP,
                       int *IFILTLIST_REMAP, char *FILTLIST_REMAP) {

  // Created Feb 2017
  // Example:
  //   Input remapString = 'abc->U def->B gh->V jklm->R'
  //   
  // Outputs
  //   NFILT_REMAP = 4
  //   IFILTLIST_REMAP = array of 4 indices corresponding to UBVR
  //   FILTLIST_REMAP  = 'UBVR'
  //
  // Inputs  VALID_FILTERLIST is a string of valid input filters
  // to check that the remapString does not contain invalid filters.
  //

  int  NFILT_ORIG, NFILT, ifilt, lenStr;
  int  USEFILT_ORIG[MXFILTINDX], USEFILT_REMAP[MXFILTINDX];
  char *localString, *ptrtok, ctmp[80] ;
  char fnam[] = "FILTER_REMAP_INIT" ;

  // ------------ BEGIN ------------

  // init output function args
  *NFILT_REMAP =  FILTLIST_REMAP[0]  = 0 ;

  // init global
  FILTER_REMAP.NMAP  = 0 ;

  lenStr = strlen(remapString);
  if ( lenStr == 0 ) { return ; }

  // - - - - -
  set_FILTERSTRING(FILTERSTRING);

  localString = (char*) malloc( lenStr* sizeof(char) );
  for(ifilt=0; ifilt<MXFILTINDX; ifilt++) { 
    USEFILT_ORIG[ifilt]  = 0; 
    USEFILT_REMAP[ifilt]  = 0; 

    FILTER_REMAP.IFILTOBS_MAP[ifilt] = -9 ;
    FILTER_REMAP.IFILT_MAP[ifilt]    = -9 ;
  }

  printf("\n %s: \n", fnam);
  printf(" remapString = \n  '%s' \n", remapString);


  // split remapString into pieces, where each piece is a map
  sprintf(localString, "%s", remapString); 
  ptrtok = strtok(localString," ") ; // split string
  NFILT  = NFILT_ORIG = 0;
  while ( ptrtok != NULL ) {
      sprintf(ctmp, "%s", ptrtok );
      if ( NFILT < MXFILT_REMAP )
	{  sprintf(FILTER_REMAP.MAPSTRING[NFILT], "%s", ctmp); }
      NFILT++ ;	
      ptrtok = strtok(NULL, " ");
  }
  free(localString) ;
  sprintf(c2err,"See remapString"); // generic abort comment.

  if ( NFILT >= MXFILT_REMAP ) {
    sprintf(c1err,"NFILT_REMAP=%d exeeds bound MXFILT_REMAP=%d.",
		NFILT, MXFILT_REMAP);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);     
  }

  // analyze each mapstring and load IFILTOBS_MAP
  char *ptrMap, BAND[2], band[2] ;  
  int lenMap, i, IFILTOBS, IFILT_REMAP, ifiltobs;
  for(IFILT_REMAP=0; IFILT_REMAP < NFILT; IFILT_REMAP++ ) {  
    ptrMap = FILTER_REMAP.MAPSTRING[IFILT_REMAP] ;
    lenMap = strlen(ptrMap);

    // start with last char, which is the mapped ifiltobs
    sprintf(BAND, "%c", ptrMap[lenMap-1] ) ;
    IFILTOBS     = INTFILTER(BAND);  // mapped filter
    FILTLIST_REMAP         = strcat(FILTLIST_REMAP,BAND);
    IFILTLIST_REMAP[IFILT_REMAP] = IFILTOBS ;
    // abort if remapped filter is used more than once
    if ( USEFILT_REMAP[IFILTOBS] ) {
      sprintf(c1err,"Remapped filter = %s used more than once.", BAND);
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err);     
    }
    USEFILT_REMAP[IFILTOBS] += 1;

    for(i=0; i < lenMap-3 ; i++ ) {
      sprintf(band, "%c", ptrMap[i] );
      ifiltobs = INTFILTER(band); // original filter

      // abort if original filter is used more than once
      if ( USEFILT_ORIG[ifiltobs] ) {
	sprintf(c1err,"original filter = %s used more than once.", band);
	errmsg(SEV_FATAL, 0, fnam, c1err, c2err);     
      }
      // abort if original filter is not in the VALID_FILTERLIST      
      if ( strstr(VALID_FILTERLIST,band) == NULL ) {
	print_preAbort_banner(fnam);
	printf("  Defined bands: '%s'\n", VALID_FILTERLIST );
	sprintf(c1err,"Invalid filter=%s is not defined ", band);
	errmsg(SEV_FATAL, 0, fnam, c1err, c2err);  
      }

      USEFILT_ORIG[ifiltobs] += 1;
      FILTER_REMAP.IFILTOBS_MAP[ifiltobs] = IFILTOBS;
      FILTER_REMAP.IFILT_MAP[ifiltobs]    = IFILT_REMAP ;

      NFILT_ORIG++ ;
      printf("\t %s: %s->%s (%2.2d->%2.2d)  IFILT_REMAP=%d\n",
	     ptrMap, band, BAND, ifiltobs, IFILTOBS, IFILT_REMAP);
      fflush(stdout);

    }  // i loop
  } // ifilt
 

  *NFILT_REMAP = NFILT ;
  printf("  Done mapping %d original filters to %d mapped filters.\n",
	 NFILT_ORIG, NFILT);
  fflush(stdout);

  return;

} // end FILTER_REMAP_INIT

void filter_remap_init__(char *remapString, char *VALID_FILTERLIST,
			 int *NFILT_REMAP,
                         int *IFILTLIST_REMAP, char *FILTLIST_REMAP) {
  FILTER_REMAP_INIT(remapString, VALID_FILTERLIST,
		    NFILT_REMAP, IFILTLIST_REMAP, FILTLIST_REMAP);
}

void FILTER_REMAP_FETCH(int IFILTOBS_ORIG,
			int *IFILTOBS_REMAP, int *IFILT_REMAP) {

  // Created Feb 2017
  // For input IFILTOBS_ORIG, returns 
  //   + absolute IFILTOBS_REMAP,
  //   + sparse   IFILT_REMAP indices.

  //  char fnam[] = "FILTER_REMAP_FETCH" ;

  // ------------- BEGIN -----------
  
  *IFILT_REMAP    = FILTER_REMAP.IFILT_MAP[IFILTOBS_ORIG] ;
  *IFILTOBS_REMAP = FILTER_REMAP.IFILTOBS_MAP[IFILTOBS_ORIG]  ;

  return ;

} // end FILTER_REMAP_FETCH

void filter_remap_fetch__(int *IFILTOBS_ORIG,
			  int *IFILTOBS_REMAP, int *IFILT_REMAP) {
  FILTER_REMAP_FETCH(*IFILTOBS_ORIG, IFILTOBS_REMAP, IFILT_REMAP) ;
}



// =============================================
void init_GaussIntegral(void) {

  int ix, NX;
  double xmin = 0.0;
  double xmax, xbin, xi;
  double XMAX = 10.0 ;  // store integrals up to 10 sigma
  GAUSS_INTEGRAL_STORAGE.XMAX = XMAX ;

  char fnam[] = "init_GaussIntegral";

  // --------- BEGIN -----------

  GAUSS_INTEGRAL_STORAGE.INIT_FLAG = 1;

  
  NX = 500 ;
  GAUSS_INTEGRAL_STORAGE.NBIN_XMAX = NX ;

  xbin = XMAX / (double)NX ;

  if ( NX <= 0 || NX >= MXSTORE_RAN ) {
    sprintf(c1err,"Invalid NBIN_XMAX=%d", NX);
    sprintf(c2err,"Valid range is < %d", MXSTORE_RAN );
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);     
  }

  for(ix=0; ix < NX; ix++ ) {
    xi   = (double)ix;
    xmax = xmin + xbin * (xi - 0.5) ;
    GAUSS_INTEGRAL_STORAGE.XMAX_LIST[ix] = xmax ;
    GAUSS_INTEGRAL_STORAGE.GINT_LIST[ix] = GaussIntegral(xmin,xmax);   
  }

  // done with init
  GAUSS_INTEGRAL_STORAGE.INIT_FLAG = 0;


#define NDUMP 5
  int LDMP=0, idump;
  if ( LDMP ) {
    double xmin_dump[NDUMP] = { 0.0, -1.0, -1.0, -2.0, 1.0 } ;
    double xmax_dump[NDUMP] = { 1.0,  1.0,  0.0, -1.0, 2.0 } ;
    for(idump=0 ; idump < NDUMP ; idump++ ) {
      xmin= xmin_dump[idump];  xmax=xmax_dump[idump];
      printf(" xxx DUMP %s(%4.1f,%4.1f) = %f \n",  
	     fnam, xmin, xmax, GaussIntegral(xmin,xmax) );
    }
    debugexit(fnam);
  }

  return ;

} // end init_GaussIntegral

// =============================================
double GaussIntegral(double nsig1, double nsig2) {

  // Created Oct 2016
  // return Gaussian integral between nsig1 and nsig2
  //
  // Mar 19 2019: if nsig[1,2] > 10, set GINT=0 to avoid abort.

  int    NBIN, ibin ;
  double SUM, DENOM, SIGBIN, xsig, xi, arg ;
  char fnam[] = "GaussIntegral" ;

  // --------- BEGIN ----------

  SUM    = 0.0 ;

  if ( nsig1 == nsig2 ) { return SUM; }

  if ( GAUSS_INTEGRAL_STORAGE.INIT_FLAG  ) {
    DENOM = sqrt(TWOPI);
    // brute-force integral during init stage
    NBIN  = 1000*(int)(nsig2-nsig1);
    if ( NBIN < 5 ) { NBIN=5; }
    SIGBIN = (nsig2-nsig1)/(double)NBIN;
    for(ibin=0; ibin < NBIN; ibin++ ) {
      xi     = (double)ibin ;
      xsig   = nsig1 + SIGBIN*(xi+0.5);
      arg    = (xsig*xsig)/2.0 ;
      SUM   += exp(-arg);
    }
    SUM *= SIGBIN/DENOM ;
  }

  else {
    // interpolate stored integrals from 0 to xmax
    int    OPT_INTERP=1;
    double GINT1, GINT2, x1, x2, xsign1=1.0, xsign2=1.0 ;
    double *ptr_xmax = GAUSS_INTEGRAL_STORAGE.XMAX_LIST ;
    double *ptr_gint = GAUSS_INTEGRAL_STORAGE.GINT_LIST ;
    double  NSIGMAX  = 0.995*GAUSS_INTEGRAL_STORAGE.XMAX ;

    x1 = fabs(nsig1);  if(nsig1!=0.0) { xsign1 = x1/nsig1; }
    x2 = fabs(nsig2);  if(nsig2!=0.0) { xsign2 = x2/nsig2; }
    NBIN = GAUSS_INTEGRAL_STORAGE.NBIN_XMAX ;

    if ( NBIN <= 0 || NBIN >= MXSTORE_RAN ) {
      sprintf(c1err,"Invalid NBIN_XMAX=%d", NBIN);
      sprintf(c2err,"Check if init_GaussIntegral was called");
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err);     
    }


    if (x1 > NSIGMAX ) { x1 = NSIGMAX; }
    if (x2 > NSIGMAX ) { x2 = NSIGMAX; }

    GINT1 = interp_1DFUN(OPT_INTERP,x1,NBIN, ptr_xmax, ptr_gint, fnam);
    GINT2 = interp_1DFUN(OPT_INTERP,x2,NBIN, ptr_xmax, ptr_gint, fnam);

    SUM   = xsign2*GINT2 - xsign1*GINT1;
  }

  return(SUM) ;

} // end GaussIntegral

// =================================================
double host_confusion(char *CID, int N_DDLR, double *DDLR_LIST_SORTED) {
  
  // Created Sep 2 2022 by R.Kessler
  // Function returns host confusion variable from Eq 3 in
  // Gupta et al 2016: 
  //   https://ui.adsabs.harvard.edu/abs/2016AJ....152..154G

  double HC = -9.0 ;
  double eps = 1.0E-5;
  double preFac, tmp, top, bot;
  double D1, D2, Di, Dj, sqi;
  int i, j ;
  char fnam[] = "host_confusion";

  // -------------- BEGIN -------------

  if ( N_DDLR <=1 ) { return HC; }

  D1 = DDLR_LIST_SORTED[0]; // D1 is Gupta notation; [0] is C index
  D2 = DDLR_LIST_SORTED[1];
  if ( D2 <= 1.0E-6 ) {
    HC = +9.0 ;
    printf ("WARNING(%s): 2nd DDLR=%.2f for CID=%s, set HC=%.2f\n", 
	    fnam, D2,CID,HC);
    fflush(stdout);
    return HC; 
  } // protect against data error

  preFac = (D1*D1/D2 + eps) / (D2 - D1 + eps);

  tmp = 0.0 ;
  // do fortran-like loop from 1-N to mimic Eq 3
  for(i=1; i <= N_DDLR-1; i++ ) {
    sqi = (double)(i*i);
    for(j=i+1; j <= N_DDLR; j++ ) {
      Di   = DDLR_LIST_SORTED[i-1];
      Dj   = DDLR_LIST_SORTED[j-1];
      top  = (Di/Dj) + eps;
      bot  = sqi * ( Dj - Di + eps);
      tmp += ( top / bot );
    }
  }
  //  printf("xxx %s preFac=%f, tmp=%f\n",fnam,preFac,tmp);
  //  printf("xxx %s D1=%f, D2=%f, N_DDLR=%i\n",fnam,D1,D2,N_DDLR);
  HC = log10(preFac * tmp);
  
  return HC;

} // end host_confusion

double host_confusion__(char *CID, int *N_DDLR, double *DDLR_LIST_SORTED)
{ return host_confusion(CID, *N_DDLR, DDLR_LIST_SORTED); }

// =============================================
double angSep( double RA1,double DEC1, 
	       double RA2,double DEC2, double  scale) {

  //
  // Oct 9, 2012 R. Kessler
  // for input coords of point 1 (RA1,DEC1) and point 2 (RA2,DEC2),
  // return angular separation. Inputs are in degrees and output
  // is in degrees x scale ->
  // * scale = 1    -> output is in degrees
  // * scale = 60   -> output is in arcmin
  // * scale = 3600 -> output is in arcsec

  double sep;
  char fnam[] = "angSep";  (void)fnam;
  // ------------- BEGIN ------------------
  sep = angSep_dotprod(RA1,DEC1,  RA2,DEC2);
  return (sep * scale) ;

} // end of angSep


// =============================================
double angSep_dotprod( double RA1,double DEC1, double RA2,double DEC2) {
  //
  // Oct 9, 2012 R. Kessler
  // for input coords of point 1 (RA1,DEC1) and point 2 (RA2,DEC2),
  // return angular separation. Inputs are in degrees.
  // Legacy calc using acos(dot product)
  //
  // Jun 30 2023: need more robust logic to prevent |DOTPROD| < 1

  double X1,Y1,Z1, X2, Y2, Z2, DOTPROD, sep ;
  double tiny = 1.0E-35;
  char fnam[] = "angSep_dotprod" ;  (void)fnam; 

  // ------------- BEGIN ------------------

  X1 = cos(RA1*RADIAN) * cos(DEC1*RADIAN);
  Y1 = sin(RA1*RADIAN) * cos(DEC1*RADIAN);
  Z1 = sin(DEC1*RADIAN);
  
  X2 = cos(RA2*RADIAN) * cos(DEC2*RADIAN);
  Y2 = sin(RA2*RADIAN) * cos(DEC2*RADIAN);
  Z2 = sin(DEC2*RADIAN);
 

  DOTPROD = (X1*X2 + Y1*Y2 + Z1*Z2);
  if ( DOTPROD > +1.0 ) { DOTPROD = +1.0 - tiny; }
  if ( DOTPROD < -1.0 ) { DOTPROD = -1.0 + tiny; }

  sep = acos(DOTPROD)/RADIAN ; // angular sep, degrees

  return (sep) ;

} // end of angSep_dotprod


// ==============================================================
// Altered from the fortran SLALIB by David Cinabro, June 2006.
// Translates equatorial coordinats (RA,DEC) to galactic
// longitude and latitude.  All in degrees and double precision.
// All the subroutines needed are included below.
// Usage: 
//    slaEqgal ( double RA, double DEC, doble *Lon, double *Lat );
// ==============================================================

void slaEqgal ( double dr, double dd, double *dl, double *db )
/*
**  - - - - - - - - -
**   s l a E q g a l
**  - - - - - - - - -
**
**  Transformation from J2000.0 equatorial coordinates to
**  IAU 1958 Galactic coordinates.
**
**  (double precision)
**
**  Given:
**     dr,dd       double       J2000.0 RA,Dec
**
**  Returned:
**     *dl,*db     double       Galactic longitude and latitude l2,b2
**
**  (all arguments were radians, but translation from and to degrees done below)
**
**  Called:
**     slaDcs2c, slaDmxv, slaDcc2s, slaDranrm, slaDrange
**
**  Note:
**     The equatorial coordinates are J2000.0.  Use the routine
**     slaEg50 if conversion from B1950.0 'FK4' coordinates is
**     required.
**
**  Reference:
**     Blaauw et al, Mon.Not.R.astron.Soc.,121,123 (1960)
**
**  Last revision:   21 September 1998
**
**  Copyright P.T.Wallace.  All rights reserved.
*/
{
   double v1[3], v2[3];
   double drr, ddr;
   double DPI = 3.1415926535897932384626433832795028841971693993751;

/*
**  l2,b2 system of Galactic coordinates
**
**  p = 192.25       RA of Galactic north pole (mean B1950.0)
**  q =  62.6        inclination of Galactic to mean B1950.0 equator
**  r =  33          longitude of ascending node
**
**  p,q,r are degrees
**
**  Equatorial to Galactic rotation matrix (J2000.0), obtained by
**  applying the standard FK4 to FK5 transformation, for zero proper
**  motion in FK5, to the columns of the B1950 equatorial to
**  Galactic rotation matrix:
*/
   static double rmat[3][3];

   rmat[0][0] = -0.054875539726;
   rmat[0][1] = -0.873437108010;
   rmat[0][2] = -0.483834985808;
   rmat[1][0] =  0.494109453312;
   rmat[1][1] = -0.444829589425;
   rmat[1][2] =  0.746982251810;
   rmat[2][0] = -0.867666135858;
   rmat[2][1] = -0.198076386122;
   rmat[2][2] =  0.455983795705;

   // Translate to radians
   drr = dr*DPI/180.0;
   ddr = dd*DPI/180.0;

/* Spherical to Cartesian */
   slaDcs2c ( drr, ddr, v1 );

/* Equatorial to Galactic */
   slaDmxv ( rmat, v1, v2 );

/* Cartesian to spherical */
   slaDcc2s ( v2, dl, db );

/* Express in conventional ranges */
   *dl = slaDranrm ( *dl );
   *db = slaDrange ( *db );
   // Translate back to degrees
   *dl = *dl*180.0/DPI;
   *db = *db*180.0/DPI;
   return ;
}

void slaDcs2c ( double a, double b, double v[3] )
/*
**  - - - - - - - - -
**   s l a D c s 2 c
**  - - - - - - - - -
**
**  Spherical coordinates to direction cosines (double precision)
**
**  Given:
**     a,b       double      spherical coordinates in radians
**                           (RA,Dec), (long,lat) etc
**
**  Returned:
**     v         double[3]   x,y,z unit vector
**
**  The spherical coordinates are longitude (+ve anticlockwise looking
**  from the +ve latitude pole) and latitude.  The Cartesian coordinates
**  are right handed, with the x axis at zero longitude and latitude,
**  and the z axis at the +ve latitude pole.
**
**  Last revision:   22 July 2004
**
**  Copyright P.T.Wallace.  All rights reserved.
*/
{
   double cosb;
   cosb = cos ( b );
   v[0] = cos ( a ) * cosb;
   v[1] = sin ( a ) * cosb;
   v[2] = sin ( b );
   return ;
}

void slaDmxv ( double dm[3][3], double va[3], double vb[3] )
/*
**  - - - - - - - -
**   s l a D m x v
**  - - - - - - - -
**
**  Performs the 3-d forward unitary transformation:
**     vector vb = matrix dm * vector va
**
**  (double precision)
**
**  Given:
**     dm       double[3][3]    matrix
**     va       double[3]       vector
**
**  Returned:
**     vb       double[3]       result vector
**
**  Note:  va and vb may be the same array.
**
**  Last revision:   22 July 2004
**
**  Copyright P.T.Wallace.  All rights reserved.
*/
{
   int i, j;
   double w, vw[3];


/* Matrix dm * vector va -> vector vw. */
   for ( j = 0; j < 3; j++ ) {
      w = 0.0;
      for ( i = 0; i < 3; i++ ) {
         w += dm[j][i] * va[i];
      }
      vw[j] = w;
   }

/* Vector vw -> vector vb. */
   for ( j = 0; j < 3; j++ ) {
      vb[j] = vw[j];
   }

   return ;
}

void slaDcc2s ( double v[3], double *a, double *b )
/*
**  - - - - - - - - -
**   s l a D c c 2 s
**  - - - - - - - - -
**
**  Cartesian to spherical coordinates.
**
**  (double precision)
**
**  Given:
**     v       double[3]   x,y,z vector
**
**  Returned:
**     *a,*b   double      spherical coordinates in radians
**
**  The spherical coordinates are longitude (+ve anticlockwise looking
**  from the +ve latitude pole) and latitude.  The Cartesian coordinates
**  are right handed, with the x axis at zero longitude and latitude,
**  and the z axis at the +ve latitude pole.
**
**  If v is null, zero a and b are returned.  At either pole, zero a is
**  returned.
**
**  Last revision:   22 July 2004
**
**  Copyright P.T.Wallace.  All rights reserved.
*/
{
   double x, y, z, r;

   x = v[0];
   y = v[1];
   z = v[2];
   r = sqrt ( x * x + y * y );

   *a = ( r != 0.0 ) ? atan2 ( y, x ) : 0.0;
   *b = ( z != 0.0 ) ? atan2 ( z, r ) : 0.0;
   return ;
}

double slaDranrm ( double angle )
/*
**  - - - - - - - - - -
**   s l a D r a n r m
**  - - - - - - - - - -
**
**  Normalize angle into range 0-2 pi.
**
**  (double precision)
**
**  Given:
**     angle     double      the angle in radians
**
**  The result is angle expressed in the range 0-2 pi (double).
**
**  Defined in slamac.h:  D2PI, dmod
**
**  Last revision:   19 March 1996
**
**  Copyright P.T.Wallace.  All rights reserved.
*/
{
   double w;
   double D2PI = 6.2831853071795864769252867665590057683943387987502;
/* dmod(A,B) - A modulo B (double) */
#define dmod(A,B) ((B)!=0.0?((A)*(B)>0.0?(A)-(B)*floor((A)/(B))\
                                        :(A)+(B)*floor(-(A)/(B))):(A))

   w = dmod ( angle, D2PI );
   return ( w >= 0.0 ) ? w : w + D2PI;
}

double slaDrange ( double angle )
/*
**  - - - - - - - - - -
**   s l a D r a n g e
**  - - - - - - - - - -
**
**  Normalize angle into range +/- pi.
**
**  (double precision)
**
**  Given:
**     angle     double      the angle in radians
**
**  The result is angle expressed in the range +/- pi.
**
**  Defined in slamac.h:  DPI, D2PI, dmod
**
**  Last revision:   22 July 2004
**
**  Copyright P.T.Wallace.  All rights reserved.
*/
{
  double w;
  double DPI = 3.1415926535897932384626433832795028841971693993751;
  double D2PI = 6.2831853071795864769252867665590057683943387987502;
/* dmod(A,B) - A modulo B (double) */
#define dmod(A,B) ((B)!=0.0?((A)*(B)>0.0?(A)-(B)*floor((A)/(B))\
                                        :(A)+(B)*floor(-(A)/(B))):(A))
/* dsign(A,B) - magnitude of A with sign of B (double) */
#define dsign(A,B) ((B)<0.0?-(A):(A))

  w = dmod ( angle, D2PI );
  return ( fabs ( w ) < DPI ) ? w : w - dsign ( D2PI, angle );
}

// =======================================
//      end of SLALIB functions
// =======================================

int ENVreplace(char *fileName, char *callFun, int ABORTFLAG) {

  // Feb 2015 [major overhaul Mar 30 2019]
  // if input *fileName starts with $XXX/yyy 
  // then replace $XXX with getenv("XXX").
  // Note that input fileName is modified.
  //
  // Inputs:
  //   *fileName   : file to check for ENV
  //   *callFun    : name of calling function to print on error
  //    ABORTFLAG  : non-zero -> abort on error; else return null fileName
  //
  //  Return SUCCESS or ERROR
  //

  int LL, i, FOUNDSLASH, SEV, NFILE; ;
  char firstChar[2], c1[2], ENVname[MXPATHLEN], suffix[MXPATHLEN] ;

  char fnam[200] ;  
  concat_callfun_plus_fnam(callFun, "ENVreplace", fnam);

  // ------------- BEGIN -------------

  if ( strcmp(fileName,"init") == 0 || strcmp(fileName,"INIT") ==0 ) 
    { ENVreplace_store.NFILE = 0 ; return(SUCCESS);  }

  sprintf(firstChar,"%c", fileName[0] );
  suffix[0]=0;
  ENVname[0]=0;

  NFILE = ENVreplace_store.NFILE;
  if ( NFILE < MXFILE_ENVreplace-1 ) 
    { sprintf(ENVreplace_store.FILENAME_ORIG[NFILE],"%s", fileName); }

  if ( *firstChar == '$' ) { 

    FOUNDSLASH = 0 ;
    LL = strlen(fileName);
    for(i=1; i < LL ; i++ ) {
      sprintf(c1,"%c", fileName[i] );
      if( *c1 == '/' ) {  FOUNDSLASH++ ;  }

      if ( FOUNDSLASH > 0  ) 
	{ strcat(suffix,c1); }
      else
	{ strcat(ENVname,c1) ; }
    }

    
    /*
    printf(" xxx --------------------------------------------- \n");
    printf(" xxx fileName = '%s' \n", fileName);
    printf(" xxx ENVname  = '%s' \n", ENVname );
    printf(" xxx suffix   = '%s' \n", suffix );
    */

    if ( getenv(ENVname) == NULL ) {
      if ( ABORTFLAG ) { SEV = SEV_FATAL; } else { SEV = SEV_WARN; }
      sprintf(c1err,"getenv(%s) failed", ENVname);
      sprintf(c2err,"check fileName='%s'", fileName);
      errmsg(SEV, 0, fnam, c1err, c2err);     
      return(ERROR);
    }

    sprintf(fileName, "%s%s", getenv(ENVname), suffix);
  } 

  if ( NFILE < MXFILE_ENVreplace-1 ) 
    { sprintf(ENVreplace_store.FILENAME_ENVreplace[NFILE],"%s", fileName); }
  ENVreplace_store.NFILE++ ;

  return(SUCCESS) ; 

} // end of ENVreplace

// void envreplace_(char *fileName) { ENVreplace(fileName); }

void ENVrestore(char *fileName_ENVreplace, char *fileName_orig) {

  // Created July 21, 2019
  // return fileName_orig before ENVreplace was called.

  int NFILE = ENVreplace_store.NFILE ;
  int ifile ;
  char *FILENAME_ENVreplace, *FILENAME_ORIG ;
  // ------------- BEGIN -----------

  sprintf(fileName_orig, "%s", fileName_ENVreplace); 

  for(ifile=0; ifile < NFILE; ifile++ ) {
    FILENAME_ENVreplace = ENVreplace_store.FILENAME_ENVreplace[ifile] ;
    FILENAME_ORIG       = ENVreplace_store.FILENAME_ORIG[ifile];
    if ( strcmp(fileName_ENVreplace,FILENAME_ENVreplace) == 0 ) {
      sprintf(fileName_orig,"%s", FILENAME_ORIG );
    }
  }

  return;
} // end ENVrestore


int intrac_() {  return ((int) isatty(0)); }  // needed by fortran minuit (from intrac.c)

void warn_oldInputs(char *varName_old, char *varName_new) {

  int NWARN, i;

  NWARN = OLD_INPUTS.NWARN ;
  if ( strcmp(varName_old,"init") == 0 ) 
    { OLD_INPUTS.NWARN = 0 ; return ; }

  if ( strcmp(varName_old,"list") == 0 ) {
    if ( NWARN == 0 ) { return ; }

    printf("\n");
    for(i=0; i < NWARN; i++ ) {
      printf("  WARNING: REPLACE OLD INPUT  %s  with %s \n"
	     ,OLD_INPUTS.VARNAME_OLD[i]
	     ,OLD_INPUTS.VARNAME_NEW[i] );
      fflush(stdout);
    }
    return ;
  } // end list loop


  sprintf(OLD_INPUTS.VARNAME_OLD[NWARN], "%s", varName_old );
  sprintf(OLD_INPUTS.VARNAME_NEW[NWARN], "%s", varName_new );
  OLD_INPUTS.NWARN++ ;

} // end of warn_oldInputs

void warn_oldinputs__(char *varName_old, char* varName_new) 
{ warn_oldInputs(varName_old, varName_new); }

// ===================================
void set_FILTERSTRING(char *FILTERSTRING) {
  // Feb 2013: return list with every filter defined.
  sprintf(FILTERSTRING,"%s", FILTERSTRING_DEFAULT );
}


void set_EXIT_ERRCODE(int ERRCODE) {   EXIT_ERRCODE = ERRCODE; }
void set_exit_errcode__(int *ERRCODE) { set_EXIT_ERRCODE(*ERRCODE); }

// ====================================================
int IGNOREFILE(char *fileName) {

  // May 2014
  // Return 1 if fileName is "NULL" or "NONE".
  // These are valid names to override an existing fileName 
  // with a command to ignore it.
  // Return 0 otherwise.
  //
  // Dec 18 2017: include ' '
  // Jul 23 2024: allow python-line "None"
  
  if ( strcmp_ignoreCase(fileName,"null")   == 0 ) { return 1 ; }
  if ( strcmp_ignoreCase(fileName,"none")   == 0 ) { return 1 ; }
  if ( strcmp_ignoreCase(fileName,"blank")  == 0 ) { return 1 ; }
  if ( strcmp_ignoreCase(fileName,"NULL")   == 0 ) { return 1 ; }
  if ( strcmp_ignoreCase(fileName,"NONE")   == 0 ) { return 1 ; }
  if ( strcmp_ignoreCase(fileName,"None")   == 0 ) { return 1 ; }  // pythonic None
  if ( strcmp_ignoreCase(fileName,"BLANK")  == 0 ) { return 1 ; }
  if ( strcmp_ignoreCase(fileName," ")      == 0 ) { return 1 ; }
  if ( strlen(fileName) == 0 ) { return 1; } // Sep 2016

  return  0 ;

}  // end of IGNOREFILE

int ignorefile_(char *fileName) { return IGNOREFILE(fileName); }

// ==================================================
int strcmp_ignoreCase(char *str1, char *str2) {

  // Feb 2014: analog of strcmp, but convert to lower case
  //           before testing so that result is case-insensitive.
  //
  // return strcmp on lower-case comparison.
  //
  // Sep 17 2024: fix memory leak by returning before malloc if len1 != len2
  
  int len1 = strlen(str1) ;
  int len2 = strlen(str2) ;
  if ( len1 != len2 ) { return -1; }
  
  int j;
  char *str1_lc = (char*) malloc ( len1 * sizeof(char) + 10 );
  char *str2_lc = (char*) malloc ( len2 * sizeof(char) + 10 );

  // --------- BEGIN ----------

  for(j=0; j<len1; j++ ) { str1_lc[j] = tolower ( str1[j] ) ;  }
  for(j=0; j<len2; j++ ) { str2_lc[j] = tolower ( str2[j] ) ;  }

  str1_lc[len1] = '\0' ;
  str2_lc[len2] = '\0' ;

  int jcmp = strcmp(str1_lc,str2_lc) ;
  free(str1_lc); free(str2_lc);
  return jcmp;
  
} // end of strcmp_ignoreCase


// ==================================================
int strcmp_ignoregz_basic(char *str1, char *str2) {

  // Nov 2023: compare strings after stripping out possible .gz extension.
  // (basic comparison, no symbolic-link resolution)

  int len1 = strlen(str1) ;
  int len2 = strlen(str2) ;

  char *str1_nogz = (char*) malloc ( len1 * sizeof(char) + 10 );
  char *str2_nogz = (char*) malloc ( len2 * sizeof(char) + 10 );

  // --------- BEGIN ----------

  sprintf(str1_nogz,"%s", str1);
  sprintf(str2_nogz,"%s", str2);

  if ( strstr(str1_nogz,".gz") != NULL )  { str1_nogz[len1-3] = 0; }
  if ( strstr(str2_nogz,".gz") != NULL )  { str2_nogz[len2-3] = 0; }

  int jcmp = strcmp(str1_nogz,str2_nogz) ;

  free(str1_nogz); free(str2_nogz);

  return jcmp;

} // end of strcmp_ignoregz_basic


// ==================================================
char *resolve_path_symlinks(char *path) {

  // Return malloc'ed canonical path of input *path, with symbolic links
  // resolved in ANY component (directory or file name). Caller must free.
  // Works even if the file itself does not exist (e.g., user gives name
  // without .gz but only the .gz file exists): in this case the directory
  // part is resolved and the base name is appended unchanged.
  // Returns NULL if the path cannot be resolved at all.

  char *real_full, *real_dir, *dir, *base, *result;
  char *last_slash;
  size_t len;

  // --------- BEGIN ----------

  // first try the full path (works if file exists, and resolves
  // a link in the file name itself)
  real_full = realpath(path, NULL);
  if ( real_full != NULL ) { return real_full; }

  // full path failed; resolve directory part and append base name
  last_slash = strrchr(path, '/');
  if ( last_slash == NULL ) {
    dir  = strdup(".");
    base = strdup(path);
  }
  else if ( last_slash == path ) {
    dir  = strdup("/");
    base = strdup(last_slash+1);
  }
  else {
    len  = (size_t)(last_slash - path);
    dir  = (char*) malloc(len+1);
    strncpy(dir, path, len);  dir[len] = 0;
    base = strdup(last_slash+1);
  }

  real_dir = realpath(dir, NULL);
  result   = NULL;
  if ( real_dir != NULL ) {
    len    = strlen(real_dir) + strlen(base) + 2;
    result = (char*) malloc(len);
    if ( strcmp(real_dir,"/") == 0 ) { snprintf(result, len, "/%s", base); }
    else                             { snprintf(result, len, "%s/%s", real_dir, base); }
    free(real_dir);
  }

  free(dir);  free(base);
  return result;

} // end of resolve_path_symlinks


// ==================================================
int strcmp_ignoregz(char *str1, char *str2) {

  // Compare strings after stripping out possible .gz extension.
  // If strings do not match, resolve symbolic links in the full path
  // (directory components and/or file name) of each string, and compare
  // again. Return 0 for match, non-zero otherwise (same as strcmp).

  int LDMP = 0 ;
  char fnam[] = "strcmp_ignoregz";
  // ---------- BEGIN -------------

  int jcmp = strcmp_ignoregz_basic(str1, str2);
  if ( jcmp == 0 ) { return jcmp; }

  // strings don't match; resolve symbolic links anywhere in the paths.
  // If a path cannot be resolved, use the original string.
  char *real1 = resolve_path_symlinks(str1);
  char *real2 = resolve_path_symlinks(str2);

  if ( LDMP ) {
    printf(" xxx ----------------------------------- \n");
    printf(" xxx %s DUMP for symlink check \n", fnam);
    printf(" xxx   str1  = %s \n", str1);
    printf(" xxx   str2  = %s \n", str2);
    printf(" xxx   real1 = %s \n", real1 ? real1 : "(null)" );
    printf(" xxx   real2 = %s \n", real2 ? real2 : "(null)" );
    fflush(stdout);
  }

  char *cmp1 = ( real1 != NULL ) ? real1 : str1 ;
  char *cmp2 = ( real2 != NULL ) ? real2 : str2 ;

  jcmp = strcmp_ignoregz_basic(cmp1, cmp2);

  if ( real1 != NULL ) { free(real1); }
  if ( real2 != NULL ) { free(real2); }

  return jcmp;

} // end of strcmp_ignoregz

// ==================================================
void invertMatrix(int N, int n, double *Matrix ) {

  // Jan 2013
  // *Matrix is a 2D matrix of dimension NxN
  // but only the n x n subset is to be inverted.
  //
  // input *Matrix is overwritten with its inverse;
  // if you want to save the original matrix, save
  // it before calling this function.

  int s ;
  int i1, i2, J ;
  
  // -------------- BEGIN ---------------
  // Define all the used matrices
  gsl_matrix * m         = gsl_matrix_alloc (n, n);
  gsl_matrix * inverse   = gsl_matrix_alloc (n, n);
  gsl_permutation * perm = gsl_permutation_alloc (n);

  // Fill the matrix m

  J = 0;
  for ( i1=0; i1 < N; i1++ ) {
    for ( i2=0; i2 < N; i2++ ) {
      
      if ( i1 < n && i2 < n )  { 
	gsl_matrix_set(m,i1,i2, Matrix[J] );
      }

      J++ ;
    }
  }

  // Make LU decomposition of matrix m
  gsl_linalg_LU_decomp (m, perm, &s);

  // Invert the matrix m
  gsl_linalg_LU_invert (m, perm, inverse);

  // load inverse into Matrix
  J = 0;
  for ( i1=0; i1 < N; i1++ ) {
    for ( i2=0; i2 < N; i2++ ) {
      
      if ( i1 < n && i2 < n )  { 
	Matrix[J] = gsl_matrix_get(inverse,i1,i2) ;
      }

      J++ ;
    }
  }

  gsl_matrix_free(m) ;
  gsl_matrix_free(inverse) ;
  gsl_permutation_free(perm) ;

}  // end of invertMatrix

void invertmatrix_(int *N, int *n, double *Matrix ) {
  invertMatrix(*N, *n, Matrix ) ;
}


double getLogDeterminant(int N, double *Matrix1D ){
// Created April 26 2024 by W.D. Kenworthy
//
	CHOLESKY_DECOMP_DEF decomp;
	double logdet=0.0;
	int MEMD=N*N*sizeof(double);
	int i=0;

	//BEGIN
	decomp.COVMAT1D=(double*) malloc(MEMD);
 	decomp.MATSIZE=N;

	init_Cholesky(+1, &decomp);
	for (i=0; i<N; i++){
		logdet+=2* log( decomp.CHOLESKY2D[i][i] );
	}

	free(decomp.COVMAT1D);
	init_Cholesky(-1, &decomp);
	return logdet;
} 
double getlogdeterminant_(int *N, double *Matrix1D ){
	return getLogDeterminant( *N, Matrix1D );
} 



void sortDouble(int NSORT, double *ARRAY, int ORDER, 
		int *INDEX_SORT) {

  // Created Jan 12 2013 by R.Kessler
  // Wrapper to sort NSORT elements of ARRARY (replaces CERNLIB's SORTZV)
  // ORDER = -1/+1  -> decreasing/increasing order
  // Output is *INDEX_SORT (input ARRAY is NOT changed)

  size_t stride_t = 1;
  size_t n_t, *index_t ;
  int i;

  // ---------------- BEGIN ----------------

  n_t = NSORT ;
  index_t = (size_t*)malloc(n_t * sizeof(size_t) );

  // native function is double
  gsl_sort_index(index_t, ARRAY, stride_t, n_t);

  // load output arg.
  for(i=0; i < NSORT; i++ ) { INDEX_SORT[i] = index_t[i]; }

  // check to flip from increasing to decreasing order.
  if ( ORDER < 0 ) 
    { reverse_INDEX_SORT(NSORT, INDEX_SORT); }
  
  free(index_t);

} // end of sortDouble

// mangled sort function for fortran
void sortDouble_(int *NSORT, double *ARRAY, int *ORDER, 
		 int *INDEX_SORT) {
  sortDouble(*NSORT, ARRAY, *ORDER, INDEX_SORT) ;

  int i;
  // add 1 to INDEX_SORT so that index starts at 1 instead of 0
  for ( i=0; i < *NSORT; i++ ) { INDEX_SORT[i] += 1; }
}


void sortFloat(int NSORT, float *ARRAY, int ORDER, 
	       int *INDEX_SORT) {

  // Created Jan 12 2013 by R.Kessler
  // Wrapper to sort NSORT elements of ARRARY (replaces CERNLIB's SORTZV)
  // ORDER = -1/+1  -> decreasing/increasing order
  // Output is *INDEX_SORT (input ARRAY is NOT changed)

  size_t stride_t = 1;
  size_t n_t, *index_t ;
  int i;

  // ---------------- BEGIN ----------------

  n_t = NSORT ;
  index_t = (size_t*)malloc(n_t * sizeof(size_t) );

  gsl_sort_float_index(index_t, ARRAY, stride_t, n_t );

  for(i=0; i < NSORT; i++ ) { INDEX_SORT[i] = index_t[i]; }
  
  // check to flip from increasing to decreasing order.
  if ( ORDER < 0 )  { 
    reverse_INDEX_SORT(NSORT, INDEX_SORT); 
  }
  
  free(index_t);

} // end of sortFloat

// mangled sort function for fortran
void sortfloat_(int *NSORT, float *ARRAY, int *ORDER, 
		int *INDEX_SORT) {
  sortFloat(*NSORT, ARRAY, *ORDER, INDEX_SORT) ;

  int i;
  // add 1 to INDEX_SORT so that index starts at 1 instead of 0
  for ( i=0; i < *NSORT; i++ ) { INDEX_SORT[i] += 1; }
}



void sortInt(int NSORT, int *ARRAY, int ORDER, int *INDEX_SORT) {

  // Created Jan 12 2013 by R.Kessler
  // Wrapper to sort NSORT elements of ARRARY (replaces CERNLIB's SORTZV)
  // ORDER = -1/+1  -> decreasing/increasing order
  // Output is *INDEX_SORT (input ARRAY is NOT changed)

  size_t stride_t = 1;
  size_t n_t, *index_t ;
  int i;

  // ---------------- BEGIN ----------------

  n_t = NSORT ;
  index_t = (size_t*)malloc(n_t * sizeof(size_t) );

  gsl_sort_int_index(index_t, ARRAY, stride_t, n_t);
  
  for(i=0; i < NSORT; i++ ) { INDEX_SORT[i] = index_t[i]; }

  // check to flip from increasing to decreasing order.
  if ( ORDER < 0 ) 
    { reverse_INDEX_SORT(NSORT, INDEX_SORT); }
  

  free(index_t);

} // end of sortInt

// mangled sort function for fortran
void sortint_(int *NSORT, int *ARRAY, int *ORDER, 
	      int *INDEX_SORT) {
  sortInt(*NSORT, ARRAY, *ORDER, INDEX_SORT) ;

  int i;
  // add 1 to INDEX_SORT so that index starts at 1 instead of 0
  for ( i=0; i < *NSORT; i++ ) { INDEX_SORT[i] += 1; }
}


void reverse_INDEX_SORT(int NSORT, int *INDEX_SORT) {

  // revserse the order of INDEX_SORT.
  // Note that input INDEX_SORT array is changed.

  int *INDEX_TMP, i ;


  INDEX_TMP = (int*)malloc( NSORT * sizeof(int) );
    
  for ( i=0; i < NSORT; i++ ) 
    {  INDEX_TMP[i] = INDEX_SORT[i];  }

  for ( i=0; i < NSORT; i++ )  
    {  INDEX_SORT[i] = INDEX_TMP[NSORT-i-1]; }


  free(INDEX_TMP);
    
}  // end of revserse_INDEX_SORT


void float2double(int N, float *flist, double *dlist) {
  int i;
  for(i=0; i < N; i++ ) { dlist[i] = (double)flist[i]; }
} 
void float2double_(int *N, float *flist, double *dlist) 
{ float2double(*N, flist, dlist); }


// ======================================================
void print_KEYwarning(int ISEV, char *key_old, char *key_new) {

  // print warning message to use the new key instead of the old key
  // ISEV = SEV_WARN  -> give warning but do not abort.
  // ISEV = SEV_FATAL -> abort

  char fnam[] = "print_KEYwarning";
  char line[] = "%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%" ;

  if ( ISEV == SEV_FATAL ) {
    sprintf(c1err,"key = '%s' is no longer valid.", key_old);
    sprintf(c2err,"Must use new key = '%s'", key_new);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);     
  }
  else {
    printf("\n");
    printf("%s%s\n", line, line);
    printf("\n");
    printf(" WARNING: use new '%s' key instead of old '%s' key' \n", 
	   key_new, key_old);
    printf("          Old '%s' key will soon become obsolete.\n", 
	   key_old);
    printf("\n");
    printf("%s%s\n", line, line);
    printf("\n");
  }

} // end of print_KEYwarning

void print_mask_comment(FILE *FP, int OPTIONS_MASK, int MASK, char *COMMENT) {
  // Created Apr 23 2023
  // generic util to print bit-mask information.
  // Used for opt_biascor(SALT2mu), HOSTLIB_MSKOPT(sim), etc ...
  //
  // Inputs:
  //   FP = file pointer to write comment
  //   OPTIONS_MASK  : mask of bit options; e.g., 11 = 8+2+1
  //   MASK          : mask for option corresponding to COMMENT (e.g., 2 or 4 or 8)
  //   COMMENT       : name of user mask variable if MASK=0;
  //                   description of MASK if MASK>0
  //


  char fnam[] = "print_mask_comment";  (void)fnam;

  // ---------- BEGIN ---------

  if ( MASK == 0 ) { 
    // print header info
    fprintf(FP,"\n  Bit-mask options for %s = %d \n", COMMENT, OPTIONS_MASK); 
  }
  else if ( OPTIONS_MASK & MASK ) {
    fprintf(FP, "\t MASK=%6d -> %s \n", MASK, COMMENT); 
  }

  fflush(FP);
  return;

}  // end print_mask_comment


// ***************************************************
double SNR_calculator(double ZPT, double PSF, double SKYMAG, double MAG,
		      double *FLUX_and_ERR ) {

  // Created May 2014 by R. Kessler
  // Return signal-to-noise (SNR) for input MAG and 
  // input observing conditions,
  //   ZPT:    Npe = 10**[-0.4*(mag-ZPT)]
  //   PSF:    FWHM, arcsec
  //   SKYMAG: mag/arcsec^2
  //
  // Jun 1 2014: return FLUX and its error in FLUX_and_ERR array.

  double SQSNR, SNR, tA, F, FSKY, arg ;
  double OMEGA = 1.51; // Pararam to define effective sky-noise area
                       //  A = ( OMEGA * PSF )^2
  // ------------- BEGIN -----------

  tA    = ( OMEGA * PSF ) * ( OMEGA * PSF );  // area
  arg   = -0.4*(MAG    - ZPT);   F    = pow(10.0,arg);
  arg   = -0.4*(SKYMAG - ZPT);   FSKY = pow(10.0,arg);
  SQSNR = (F*F)/( F + tA*FSKY );
  SNR   = sqrt(SQSNR);

  // load flux and its error to allow external code to get coadded SNR
  FLUX_and_ERR[0] = F ;
  FLUX_and_ERR[1] = sqrt( F + tA*FSKY );

  return SNR ;

} // end of SNRMAG

// ************************************************************
double MAGLIMIT_calculator(double ZPT, double PSF, double SKYMAG, double SNR){

  // October 2010 by P. Belov & S.Glazov
  //
  // compute and return point-source limiting mag corresponding to SNR = S/N
  // ZPT:    Npe = 10**[-0.4*(mag-ZPT)]
  // PSF:    FWHM, arcsec
  // SKYMAG: mag/arcsec^2
  // SNR   : S/N for limiting mag
  //
  // Aug 7, 2013 RK - fix bugs computing MLIM
  // May 17 2014 RK - moved from simulation code

  double MLIM;
  double tMLIM;  // Temp value for MLIM
  double EA    = 1.00; // The fraction of source-flux
  double OMEGA = 1.51; // Pararam to define effective sky-noise area
                       //  A = ( OMEGA * PSF )^2
  double eps; // epsilon
  double acc; // accuracy
  double arg;

  int cnt, cnt_orig; // counter in order to avoid infinite loop
  double tA, t1, t2; // Temp variables

  char fnam[] = "MAGLIMIT" ;

  // -------------- BEGIN --------------

  // check for crazy args
  if ( ZPT <= 1.01 || PSF <= 0.001 || SKYMAG <= 1.0 ) {
    MLIM = 0.0 ;
    return MLIM;
  }

  eps = 10000.0  ;
  acc =     0.001;  // required accuracy for convergence
  cnt = cnt_orig =  100 ;  
  t2  =  5.0 * log10(SNR/EA);
  tA  = ( OMEGA * PSF ) * ( OMEGA * PSF );  // area
  t1  = 2.5 * log10( tA );
  MLIM = 20.0 ; // very rough guess.

  // here we get the value for mlimit by iterative procedure
  while ( ( eps > acc ) && ( cnt > 0 ) ) {

    if ( cnt == cnt_orig ) 
      // initial guess is with no signal-noise
      {  tMLIM  = 0.5 * ( ZPT + SKYMAG - t1 - t2 ); }
    else
      {  tMLIM = MLIM ; } // previous iteration

    arg    = 0.4*(SKYMAG-tMLIM) ;  // RK added this Feb 2011


    MLIM = 0.5*(tMLIM + ZPT - t2) - 1.25*log10(1.0 +  tA*pow(10.0,-arg) );
    eps    = fabs( MLIM - tMLIM );

    /*
    printf(" xxx cnt=%3d: MLIM=%f  tMLIM=%f  arg=%f \n",
    cnt, MLIM, tMLIM, arg); */
    cnt   -= 1 ;
  }

  if ( cnt == 0 ) {    
    sprintf(c1err,"MLIM=%.3f value has not converged: eps=%f", 
	    MLIM, eps );
    sprintf(c2err,"ZP=%.3f  PSF=%.3f  SKYMAG=%.2f SNR=%.1f ",
	    ZPT, PSF, SKYMAG, SNR );
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err); 
  }


  /*
  double SNR_CHECK = SNR_calculator(ZPT,PSF,SKYMAG, MLIM);
  printf(" xxxx SNR_CHECK/SNR = %.4f/%.4f = %f \n",
	SNR_CHECK, SNR, SNR_CHECK/SNR ); fflush(stdout);
  */


  return MLIM;

} // end of SIMLIB_maglimit


// ************************************************************
double NoiseEquivAperture(double PSFSIG1, double PSFSIG2, 
			  double PSFratio) {

/* ===========================================================
   Returns effective sky aperture, or noise-equivalent area
   
   = 1/ integral[PSF^2 rdr dtheta]
   
   for double-gaussian PSF where

   SIG1  : sigma of inner gaussian       (psf_sigma1 in psField)
   SIG2  : sigma of outer gaussian       (psf_sigma2 in psField)
   ratio : ratio of gaussians at origin  (pdf_b      in psField)

   PSF(r) is defined locally as
   
              exp(-r^2/2\sig1^2)            exp(-r^2/2\sig2^2)
   PSF = A1 * -------------------   +  A2 * ------------------
               2 * PI * sig1^2               2 * PI * sig1^2 
 
  where A1 + A2 = 1.00 for normalized PSF.
  With this definition,
 
            A2/sig2^2                    1
   ratio = -----------  ,  A1 = ------------------------
            A1/sig1^2            1 + ratio*sig2^2/sig1^2
 
 
  and effective aperture  = 
 
            4 * PI * ( sig1^2 + sig2^2 )
    =  ------------------------------------------
         1 + [ A1 * sig2/sig1 + A2*sig1/sig2]^2
 
  Special cases/checks:
   * sig2 = A2 = 0 : Aperture -> 4 * PI * sig1^2
   * sig1 = sig2   : Aperture -> 4 * PI * sig1^2 
   * sig2 = 2*sig1 : Aperture -> 4 * PI * sig1^2 / ( 1 - A2*6/5 )


  Note:  moved here from snana.car (SKY_APERTURE) on Feb 27, 2012,
         and REAL*4 -> double.
 
   ===================== */

  // local var


  //  double PI = 3.14159265 ;
  double PI = TWOPI/2.0 ;
  double A, A1, A2, SQSIG1, SQSIG2, SQSUM, TMP ;

  // ---------- BEGIN -----------

  A = 0.0 ;

  SQSIG1 = PSFSIG1 * PSFSIG1 ;
  SQSIG2 = PSFSIG2 * PSFSIG2 ;
  SQSUM  = SQSIG1 + SQSIG2 ;

  // check for single-gaussian PSF

  if ( PSFratio < 1.0E-5 || PSFSIG2 < 0.0001 ) {
    A = 4.0 * PI * SQSIG1 ;
    return A ;
  }

  TMP  = PSFratio * SQSIG2 / SQSIG1  ;
  A1   = 1.0 / ( 1.0 + TMP ) ;
  A2   = 1.0 - A1 ;
  TMP  = A1 * PSFSIG2/PSFSIG1  +  A2 * PSFSIG1/PSFSIG2 ;
  A    = 4.0 * PI * SQSUM / ( 1.0 + TMP*TMP ) ;
  return A ;

}  // end of   NoiseEquivAperture 

double noiseequivaperture_(double *PSFSIG1, double *PSFSIG2, 
			   double *PSFratio){
  return NoiseEquivAperture(*PSFSIG1, *PSFSIG2, *PSFratio) ;
}

// =================================================
double PROB_Chi2Ndof(double chi2, int Ndof ) {

  // Nov 17, 2011, R.Biswas
  // Return probability that chi2 > chi2 with Ndof
  // Note that this function should replaces CERNLIB's PROB function.
  //
  // For ideal Gaussian noise and correct uncertainties, FITPROB
  // distribution should be a flat between 0 and 1.
  // FITPROB pile-up near 1 suggests that errors are too large;
  // FITPROB pile-up near 0 suggests contamination, or errors too small.
  //
  // Feb 3, 2012: protect againsta Ndof < 1 -> returns P=0
  //
  
  double N, chi2red, P;
  N = (double)Ndof/2.0 ;
  chi2red = chi2/2.0 ;

  if ( Ndof < 1 ) 
    { P = 0.0 ; }   
  else if ( chi2 < 0.0 ) 
    { P = 1.0 ; }
  else
    { P = gsl_sf_gamma_inc_Q(N, chi2red); }

  return P ;

} // end of PROB_Chi2Ndof

double prob_chi2ndof__(double *chi2, int *Ndof) {
  return PROB_Chi2Ndof(*chi2, *Ndof);
} 

// ====================================
int getInfo_PHOTOMETRY_VERSION(char *VERSION      // (I) photometry version 
			       ,char *DATADIR     // (I/O) dir with data files 
			       ,char *LISTFILE    // (O) name of list file
			       ,char *READMEFILE  // (O) name of readme file
			       ) {

  // Created Mar 4, 2011 by R.Kessler
  // For input photometry VERSION, function returns 
  //   DATADIR:     SNANA data directory 
  //   LISTFILE:    file with list of data files in DATADIR
  //   READMEFILE:  file describing data sample
  //
  // If DATADIR is non-null, then it is passed from PRIVATE_DATA_PATH,
  // so use this directory to  determine LISTFILE and READMEFILE.
  // Do NOT change DATADIR in this case. If DATADIR=='', then set
  // to default $SNDATA_ROOT/lcmerge or path in PATH_SNDATA_SIM.DAT
  //
  // If DATADIR matches a standard path, set DATADIR='' which is equivalent
  // to setting PRIVATE_DATA_DIR=''.
  //
  // Function return argument is SUCCESS or ERROR
  // 
  // Sep 19 2018: 
  //  remove local & obsolete MXDIR_CHECK and instead use global
  //  MXPATH_SNDATA_SIM. Abort if NDIR_CHECK >= MXPATH_SNDATA_SIM .
  //
  // Sep 12 2019: 
  //  + abort if DATADIR corresponds to $SNDATA_ROOT/SIM or any SIM path
  // 
  // Apr 20 2021
  //  To auto-find sub-folders under $SNDATA_ROOT/lmerge,
  //  if VERSION = PREFIX_SUFFIX, also check lcmerge/PREFIX/PREFIX_SUFFIX
  //
  // Jul 19 2023: if DATADIR matches an already standard path, do NOT abort.
  //   Instead, set DATADIR=''. 
  //

  char 
    SNDATA_ENV[20] = "SNDATA_ROOT"
    ,SNDATA_ROOT[MXPATHLEN]
    ,tmpDir[MXPATH_SNDATA_SIM][MXPATHLEN]
    ,tmpFile[MXPATH_SNDATA_SIM][MXPATHLEN+20]
    ,prefix[MXPATHLEN]
    ,fnam[] = "getInfo_PHOTOMETRY_VERSION"
    ;

  int idir, ifound, NFOUND, NDIR_CHECK, j_ ;
  int idirFOUND[MXPATH_SNDATA_SIM];
  int LDMP = 0 ;
  FILE *fp ;

  // ---------- BEGIN -----------

  /*
  printf(" xxx %s: check VER='%s' in PATH='%s' \n",
	 fnam, VERSION, DATADIR );
  */
  // init outputs to NULLSTRING value

  sprintf(LISTFILE,   "%s", NULLSTRING );
  sprintf(READMEFILE, "%s", NULLSTRING );

  // first make sure that required env is set.
  if ( getenv(SNDATA_ENV) == NULL ) {
    sprintf(c1err,"env variable '$%s' is not set.",  SNDATA_ENV );
    sprintf(c2err,"%s", "      ");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }
  sprintf(SNDATA_ROOT, "%s", getenv(SNDATA_ENV) ) ;


  // - - - - - - - - -
  // define list of directories to check for data
  idir=0;

  if ( !IGNOREFILE(DATADIR) ) { 
    // private user dir
    sprintf(tmpDir[idir], "%s" ,          DATADIR ); 
    sprintf(tmpFile[idir],"%s/%s.LIST",   tmpDir[idir], VERSION  );
    idir++ ;

    sprintf(tmpDir[idir], "%s/%s",        DATADIR, VERSION);
    sprintf(tmpFile[idir],"%s/%s.LIST",   tmpDir[idir], VERSION  );
    idir++ ;
    
  }
  else {
    // default locations under SNDATA_ROOT
    sprintf(tmpDir[idir], "%s/lcmerge/%s",  SNDATA_ROOT, VERSION);
    sprintf(tmpFile[idir],"%s/%s.LIST",     tmpDir[idir], VERSION  );
    idir++ ;

    j_ = index_charString("_", VERSION);
    if ( j_ > 1 ) {
      strncpy(prefix,VERSION,j_);   prefix[j_] = '\0' ;

      /* 
      printf(" xxx j_ = %d  prefix = '%s' for VERSION = %s \n",
      j_, prefix, VERSION); */

      sprintf(tmpDir[idir], "%s/lcmerge/%s/%s",  
	      SNDATA_ROOT, prefix, VERSION);
      sprintf(tmpFile[idir],"%s/%s.LIST",  tmpDir[idir], VERSION  );
      idir++ ;
    }
    
  }

  // - - - - - - - - - - - - - - - - - - - - - 
  // Nov 18 2017: check for user-defined SIM-output dirs 
  //              based on PATH_SNDATA_SIM
  int ipath, NPATH;
  char **PATHLIST;

  PATHLIST = (char**) malloc ( MXPATH_SNDATA_SIM * sizeof(char*) );
  for(ipath=0; ipath < MXPATH_SNDATA_SIM; ipath++ ) 
    { PATHLIST[ipath] = (char*) malloc ( MXPATHLEN * sizeof(char) ); }
  NPATH = getList_PATH_SNDATA_SIM(PATHLIST);

  // tack on default SIM dir (Sep 2019)
  sprintf(PATHLIST[NPATH], "%s/SIM", SNDATA_ROOT ); NPATH++ ;

  if ( LDMP ) 
    { printf(" xxx DATADIR = '%s' \n", DATADIR); fflush(stdout); }

  for(ipath = 0 ; ipath < NPATH; ipath++ ) {

    if ( idir >= MXPATH_SNDATA_SIM ) { continue; }

    if ( strcmp(DATADIR,PATHLIST[ipath])== 0 )
      { DATADIR[0] = 0 ;   continue ;    } // Jul 19 2023

    sprintf(tmpDir[idir],  "%s/%s" , PATHLIST[ipath],  VERSION );
    sprintf(tmpFile[idir], "%s/%s.LIST", tmpDir[idir], VERSION  );

    if ( LDMP) {
      printf(" xxx check PATHLIST[%d] = '%s' \n", ipath, PATHLIST[ipath] );
      fflush(stdout); 
    }
    
    idir++ ;
  } // end ipath loop

  for(ipath=0; ipath < MXPATH_SNDATA_SIM; ipath++ ) 
    { free(PATHLIST[ipath]) ; }
  free(PATHLIST);

  // -------
  NDIR_CHECK = idir;

  if ( NDIR_CHECK >= MXPATH_SNDATA_SIM ) {
    sprintf(c1err,"NDIR_CHECK=%d exceeds bound", NDIR_CHECK);
    sprintf(c2err,"of MXPATH_SNDATA_SIM=%d", MXPATH_SNDATA_SIM);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }

  // set DATADIR to directory with LIST file
  NFOUND = 0 ;

  for(idir=0; idir < NDIR_CHECK; idir++ ) {
    if ( (fp = fopen(tmpFile[idir], "rt")) != NULL )  { 
      sprintf(DATADIR, "%s", tmpDir[idir]); 
      idirFOUND[NFOUND] = idir;
      fclose(fp);
      NFOUND++ ;
    }
  } // end of idir


  if ( NFOUND == 0 ) {
    print_preAbort_banner(fnam);    
    for(idir=0; idir < NDIR_CHECK; idir++ ) {
      printf("   data not in '%s' \n", tmpDir[idir] );
    }	   
    sprintf(c1err,"Could not find SNANA version '%s'",  VERSION );
    sprintf(c2err,"Check directories above");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }

  if ( NFOUND > 1 ) {
    print_preAbort_banner(fnam);    
    for(ifound=0; ifound < NFOUND; ifound++ ) {
      idir = idirFOUND[ifound];
      printf("   Found %s \n", tmpDir[idir] );
    }
    sprintf(c1err,"Found %d VERSION='%s'", NFOUND, VERSION);
    sprintf(c2err,"Only one unique version allowed.");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }


  // always use DATADIR to construct name of list-file and readme file.
  sprintf(LISTFILE,   "%s/%s.LIST",   DATADIR, VERSION );
  sprintf(READMEFILE, "%s/%s.README", DATADIR, VERSION );

  return SUCCESS ;

}  // end of function


int getinfo_photometry_version__(char *VERSION, char *DATADIR, 
				 char *LISTFILE, char *READMEFILE) {
  return getInfo_PHOTOMETRY_VERSION(VERSION,DATADIR,LISTFILE,READMEFILE);
}


// ==========================================
FILE *openFile_PATH_SNDATA_SIM(char *mode) {

  // Open file for 
  //  + reading (mode='read')
  //  + append  (mode='append')
  //
  // modeArg[2] -> modeArg[4] (fix Mac issue)
  //
  // Feb 2021: abort if open fails (e.g. file is write-protected)

  char fileName[2*MXPATHLEN], SNDATA_ROOT[MXPATHLEN] ;
  char modeArg[4];
  FILE *fp ;
  char fnam[] = "openFile_PATH_SNDATA_SIM" ;

  // ------------- BEGIN --------------

  sprintf(SNDATA_ROOT, "%s", getenv("SNDATA_ROOT") ) ;

  // hard-wire name of file with list of alternate PATH_SNDATA_SIM
  sprintf(fileName, "%s/SIM/%s", SNDATA_ROOT, PATH_SNDATA_SIM_LIST );
  sprintf(modeArg, "%ct", mode[0] );
  fp = fopen(fileName,modeArg);
  check_file_pointer(fp, fileName, modeArg, fnam);

  //  printf("\n Open %s in %s-mode (%s)\n", fileName, mode, modeArg);
  return(fp) ;

} // end openFile_PATH_SNDATA_SIM


void add_PATH_SNDATA_SIM(char *PATH) {

  // Created Nov 18 2017
  // Add PATH to file in $SNDATA_ROOT/SIM so that analysis codes 
  // know where else to check for simulated data files.  If PATH 
  // name is already written, don't write anything.

  FILE *fp;
  int  EXIST=0;
  int  NPATH_DEJA=2; // accounts for default /lcmerge and /SIM 
  char PATH_ENVreplace[MXPATHLEN];
  char ftmp[MXPATHLEN];
  char fnam[] = "add_PATH_SNDATA_SIM" ;

  // -------------- BEGIN ---------------

  // first read file to see if PATH already exists
  fp = openFile_PATH_SNDATA_SIM("read");
  sprintf(PATH_ENVreplace,"%s", PATH);  
  ENVreplace(PATH_ENVreplace,fnam,1);

  if ( fp ) {
    while( (fscanf(fp, "%s", ftmp)) != EOF) {
      ENVreplace(ftmp,fnam,1);
      NPATH_DEJA++ ;
      if ( strcmp(PATH_ENVreplace,ftmp) == 0  ) { EXIST=1; }
    }
    fclose(fp);
  }

  // if PATH does not already exist, append it to list file
  if ( EXIST == 0 ) {
    if ( NPATH_DEJA >= MXPATH_SNDATA_SIM ) {
      print_preAbort_banner(fnam);    
      printf("   NPATH_DEJA = %d (includes /lcmerge and /SIM) \n", NPATH_DEJA);
      printf("   MXPATH_SNDATA_SIM = %d \n", MXPATH_SNDATA_SIM);

      sprintf(c1err,"Too many paths defined in ");
      sprintf(c2err,"$SNDATA_ROOT/SIM/%s", PATH_SNDATA_SIM_LIST);
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err) ; 
    }
    fp = openFile_PATH_SNDATA_SIM("append");
    fprintf(fp, "%s\n", PATH);
    fclose(fp);
  }

  return;

} // end add_PATH_SNDATA_SIM


int  getList_PATH_SNDATA_SIM(char **pathList) {

  // Created Nov 2017
  // Return list (pathList) of user-defined PATH_SNDATA_SIM .
  // Function returns NPATH, number on list.
  // This list is used by analysis codes to look for
  // simulated data files so that user doesn't have
  // to worry about writing sim files to alternate
  // directories
  //
  // Mar 30 2019: refactor so that undefined paths are skipped
  //              without aborting.
  //
  int ENVstat, NPATH=0;
  FILE *fp ;
  char path[MXPATHLEN] ;
  char fnam[] = "getList_PATH_SNDATA_SIM" ;

  // ------------ BEGIN ---------------- 

  // open list file in read mode
  fp = openFile_PATH_SNDATA_SIM("read");
  if ( !fp ) { return(0); }   // return if it does not exist.
 
  // scoop up each PATH in list file.
  while( (fscanf(fp, "%s", path)) != EOF) {

    // do NOT abort on invalid ENV
    ENVstat = ENVreplace(path,fnam,0); 
    if ( ENVstat != SUCCESS ) { continue ; }

    if (NPATH<MXPATH_SNDATA_SIM) { sprintf(pathList[NPATH], "%s", path); }
    NPATH++ ;
  }
  fclose(fp);

  // abort if too many paths.
  if ( NPATH >= MXPATH_SNDATA_SIM ) {
    sprintf(c1err,"NPATH=%d exceeds bound of MXPATH_SNDATA_SIM=%d",
	    NPATH, MXPATH_SNDATA_SIM );
    sprintf(c2err,"Check opened file above." );
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err) ; 
  }

  return(NPATH) ;

} // end getList_PATH_SNDATA_SIM


void test_arrayStat(void) {

#define NTEST_arrayStat 9

  double array_val[NTEST_arrayStat];
  double array_wgt1[NTEST_arrayStat], array_wgt2[NTEST_arrayStat], wgt_ignore = -9.0 ;
  //  double AVG_LEGACY=-9.0, STD_LEGACY=-9.0, MEDIAN_LEGACY=-9.0;
  double AVG[6], STD[6], MEDIAN[6];
  int N, i;
  char fnam[] = "test_arrayStat" ;

  // ----------- begin -----------
  // load array values 1 ... N
  for(i=0; i < NTEST_arrayStat; i++ ) { 
    array_val[i] = (double)(i+1); 
    array_wgt1[i] = 1.0 ;
    array_wgt2[i] = 0.9 - (double)i*.05;
    printf(" xxx %s: array[val | wgt1, wgt2][%2d] = %.2f | %.2f %.2f\n", 
	   fnam, i, array_val[i], array_wgt1[i], array_wgt2[i] ); fflush(stdout);
  }
  
  for(N=NTEST_arrayStat; N > NTEST_arrayStat-3; N-- ) {

    //    arrayStat_legacy(N, array, &AVG_LEGACY, &STD_LEGACY, &MEDIAN_LEGACY);
    arrayStat_STD   (N, array_val, &wgt_ignore, fnam, &AVG[0], &STD[0] );  // REFAC Jun 2026  
    arrayStat_MEDIAN(N, array_val, &wgt_ignore, fnam, &MEDIAN[0] );    // REFAC Jun 2026

    arrayStat_STD   (N, array_val, array_wgt1, fnam, &AVG[1], &STD[1] );  // REFAC Jun 2026  
    arrayStat_MEDIAN(N, array_val, array_wgt1, fnam, &MEDIAN[1] );    // REFAC Jun 2026

    arrayStat_STD   (N, array_val, array_wgt2, fnam, &AVG[2], &STD[2] );  
    arrayStat_MEDIAN(N, array_val, array_wgt2, fnam, &MEDIAN[2] );   
    
    printf(" xxx ------------------------------------------------------- \n");
    //    printf(" xxx %s: N=%d -> LEGACY AVG=%.3f, STD=%.3f, MEDIAN=%.3f \n",
    //	   fnam, N, AVG_LEGACY, STD_LEGACY, MEDIAN_LEGACY ); 

    printf(" xxx %s: N=%d -> NO_WGT AVG=%.3f, STD=%.3f, MEDIAN=%.3f \n",
	   fnam, N, AVG[0], STD[0], MEDIAN[0] ); 

    printf(" xxx %s: N=%d -> WGT=1  AVG=%.3f, STD=%.3f, MEDIAN=%.3f \n",
	   fnam, N, AVG[1], STD[1], MEDIAN[1] ); 

    printf(" xxx %s: N=%d -> WGT<1  AVG=%.3f, STD=%.3f, MEDIAN=%.3f \n",
	   fnam, N, AVG[2], STD[2], MEDIAN[2] ); 

    fflush(stdout);
  }

  debugexit(fnam);

  return;

} // end test_arrayStat

// ========================================================
double STD_from_SUMS(int N, double SUM, double SQSUM) {

  // Created Aug 2017
  // Compute standard deviation (STD) from sums.

  double STD = 0.0 ;
  double XN  = (double)N;
  if ( N == 0 ) { return(STD); }

  double AVG = SUM/XN ;
  double ARG = SQSUM/XN - AVG*AVG;
  if ( ARG > 0.0 ) { STD = sqrt(ARG); }

  return(STD);

} // end STD_from_SUMS


// =============================================================
void arrayStat_STD(int N, double *array_val, double *array_wgt, char *callFun, 
		   double *AVG, double *STD) {

  // Created Jun 2026 [modified from original arrayStat, but remove *median output]
  //
  // For input *array_val return *AVG and *STD.
  // Apply optional array_wgt if array_wgt[0] >= 0.
  // To ignore weights, define  "double WGT_IGNORE = -9.0" and pass &WGT_IGNORE
  // in the array_wgt slot.

  int i;
  double sum_wgt, wgt, val, avg, sum, sqsum, std ;

  bool USE_WGT = array_wgt[0] >= 0.0 ;
  char fnam[200];
  concat_callfun_plus_fnam(callFun, "arrayStat_STD", fnam);

  // ----------- BEGIN ------------

  *AVG = *STD = 0.0 ;
  if ( N <= 0 ) { return ; }

  avg  = std = sqsum = sum = sum_wgt = 0.0 ;

  for ( i=0; i < N; i++ ) { 
    val  = array_val[i] ; 
    if ( USE_WGT ) { wgt = array_wgt[i]; }  else { wgt = 1.0; }
    sum_wgt +=  (wgt );
    sum     +=  (wgt * val); 
    sqsum   +=  (wgt * val*val); 
  }

  avg = sum/sum_wgt ; 
  std = STD_from_SUMS(N, sum, sqsum);

  // load results to output variables.
  *AVG    = avg ;
  *STD    = std ;

  return ;

} // end of arrayStat_STD


void arrayStat_MEDIAN(int N, double *array_val, double *array_wgt, char *callFun, 
		      double *median) {

  // Created Jun 2026
  // Return *median of array_val, optionally  weighted by array_wgt if array_wgt[0] > 0.
  // To ignore weights, define  "double WGT_IGNORE = -9.0" and pass &WGT_IGNORE
  // in the array_wgt slot.

  double median_local = 0.0 ;
  bool USE_WGT  = array_wgt[0] >= 0.0 ;
  bool IS_ODD   = ( N%2 == 1 );
  int ORDER_SORT  = +1;
  int *INDEX_SORT = (int*) malloc( N * sizeof(int) ) ;
  int i, imed0 = -9, imed1 = -9 , iHalf ;

  char fnam[200];
  concat_callfun_plus_fnam(callFun, "arrayStat_MEDIAN", fnam);

  // ---------------- BEGIN --------------

  sortDouble(N, array_val, ORDER_SORT, INDEX_SORT );

  if ( USE_WGT ) {
    //brute force with weights
    double SUM_WGT=0.0, sum_wgt=0.0, SUM_WGT_HALF ;
    for(i=0; i < N; i++ ) { SUM_WGT += array_wgt[i]; }  
    SUM_WGT_HALF = SUM_WGT/2.0;  i=0;
    while ( sum_wgt < SUM_WGT_HALF ) {      
      imed0 = INDEX_SORT[i];
      imed1 = INDEX_SORT[i+1] ;
      sum_wgt += array_wgt[imed0];  i++ ;  
    }
    if ( IS_ODD ) { imed1 = imed0; }

  }
  else {
    // easy way with no weights
    iHalf  = N/2;
    if ( IS_ODD ) { 
      // odd number of elements -> use middle value
      imed0   = INDEX_SORT[iHalf]; imed1 = imed0 ;
    }
    else {
      // even number of elements; average middle two values
      imed0 = INDEX_SORT[iHalf-1];    imed1 = INDEX_SORT[iHalf];
    }
  }

  // - - - - - - - - - - 
  if ( imed0 < 0 || imed1 < 0 || imed0 >= N || imed1 >= N ) {
    sprintf(c1err,"Invalid array indices imed0, imed1 = %d, %d ", imed0, imed1);
    sprintf(c2err,"Either < 0 or >= list size of %d", N);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err) ; 
  }

  median_local  = 0.5 * ( array_val[imed0] + array_val[imed1] );
  // - - - - - - - - - -

  free(INDEX_SORT);
  *median = median_local ;

  return ;

} // end arrayStat_MEDIAN

void arraystat_median__(int *N, double *array_val, double *array_wgt, char *callFun, double *MEDIAN) {
  arrayStat_MEDIAN(*N, array_val, array_wgt, callFun, MEDIAN);
}

// ======================================================
double sigint_muresid_list(int N_LIST, double *MURES_LIST, double *MUCOV_LIST,
			   double *WGT_LIST, int OPTMASK, char *callFun ) { 


  // Created July 24 2021 by R.Kessler [extracted from SALT2mu code]
  // Utility to compute sig_scat term in Eq 4 in https://arxiv.org/abs/2202.04077
  // from N_LIST  mu-residuals
  //   MURES_LIST   : mu - mu(true,fit)
  //   MUCOV_LIST   : covariance per mu
  //   WGT_LIST     : weight per element (e.g., from REWGT option in biasCor)
  //
  // 
  // Strategy is to make first pass over LISTs and compute sigint_approx. 
  // Then make another pass over LIST and compute STD_PULL on a grid of 
  // sigint in small steps around sigint_approx. Finally, interpolate 
  // sigint vs. STD_PULL at STD_PULL=1.0
  //
  // OPTMASK & 1 --> allow negative covint (i.e. do not abort);
  //                  return negative sqrt(abs(cov)) to give value
  //                  and flag for sign of cov.
  //
  // OPTMASK & 2 --> apply WGT_LIST to reweight each elment on list
  //
  // OPTMASK & 4  --> use MAD instead of default STD  (Jun 2026)
  //
  // OPTMASK & 32 --> implement test feature
  // OPTMASK & 64 --> print debug dump
  //
  // *callFun is for error messages.
  //
  // Sep 27 2021
  //   + implement debug dump with OPTMASK & 64
  //   + reduce covtotfloor from 0.1^2 to 0.02^2
  //
  // May 2 2024
  //  + if there is only 1 bin and |rmsPull-1| < 0.001, return sigTmp_store[0].
  //
  // May 10 2024
  //   nbin_lo[hi] -> 50 (was 30) is hopefully a more robust fix for extra
  //   lensing scatter, and for the May 2 hack.
  //
  // May 20 2024: add WGT_LIST arg (used if OPTMASK & 2 > 0)
  // Jun 05 2024: WGT /= WGTMAX so that int(SUM_WGT) has less round off error
  //
  // Jun 02 2026: 
  //  + new OPTMASK += 4 -> use 1.48*MAD instead of STDDEV
  //  + refactor/simplify to use new arrayStat_STD[MEDIAN]
  //
  // Sep 22 2026: 
  //   + increase MXSTORE_PULL 100 -> 110 to handle nbin_lo nbin_hi bins
  //   + use LTEST to fix subtle convergence issues (debug_flag=922 in SALT2mu)
  //       + sigint_min should be sigTmp_lo (smallest grid value)
  //       + nbin_hi = 50 -> 60
  //  + if first try results in stdPull > 1, increase sigma and start over;
  //     follow new variable N_ADJUST_SIGINT_HI
  //
  // Dec 9 2026: Claude-fix to correctly solve for cov1; fixes unnecessary abort.
  
  bool LABORT  = (OPTMASK &  1) == 0 ;
  bool USE_WGT = (OPTMASK &  2) > 0 ;   
  bool USE_MAD = (OPTMASK &  4) > 0 ;     // Jun 2, 2026
  bool LTEST   = (OPTMASK & 32) > 0 ;  (void)LTEST;
  bool LDMP    = (OPTMASK & 64) > 0 ;
  
  int    OPT_INTERP  = 1 ;
  double sigint_bin  = 0.01 ;
  double sigint_stop ;
  double covtotfloor = 0.02*0.02 ; // protection for negative covtot

  int    nbin_lo     = 50 ; // prep this many bins below sigint_approx
  int    nbin_hi     = 60 ; // idem above sigint_approx
#define MXSTORE_PULL 120  // at least as large as nbin_lo + nbin_hi

  int MEMD =  sizeof(double) * N_LIST ;
  int i;
  double STD_MURES_ORIG, STD_MURES, STD_MUCOV_ORIG, MURES, median;
  double WGT_IGNORE = -9.0, *ptr_WGT_LIST ;
  double sigint = 0.0, sigint_approx, tmp;
  double AVG_MUCOV, AVG_MUERR, AVG_MURES ;
  double *ABS_MURES_LIST ;
  char fnam[200];  
  concat_callfun_plus_fnam(callFun, "sigint_muresid_list", fnam);

  bool LEGACY_ALGORITHM = false;
  if ( LTEST ) LEGACY_ALGORITHM = true; // temp revert, 9.22.2026

  // ---------------- BEGIN -------------

  if ( USE_WGT ) { ptr_WGT_LIST = WGT_LIST; }  else { ptr_WGT_LIST = &WGT_IGNORE; }

  // - - - -  start be getting approx sigint: STD_MURES_ORIG  - - - - - - 

  // get avg MUCOV (ignore STD_MUCOV_ORIG)
  arrayStat_STD(N_LIST, MUCOV_LIST, ptr_WGT_LIST, fnam, 
		  &AVG_MUCOV, &STD_MUCOV_ORIG);  // <== returned
  AVG_MUERR = sqrt(AVG_MUCOV);

  // get AVG_MURES & STD_MURES
  arrayStat_STD(N_LIST, MURES_LIST, ptr_WGT_LIST, fnam, 
		  &AVG_MURES, &STD_MURES);  // <== returned

  if ( USE_MAD ) { 
    // Median absolute deviation (implemented Jun 2026)
    ABS_MURES_LIST = (double*) malloc(MEMD); 
    for(i=0; i < N_LIST; i++ ) {
      MURES = MURES_LIST[i]; 
      ABS_MURES_LIST[i] = fabs(MURES); 
    }
    
    arrayStat_MEDIAN(N_LIST, ABS_MURES_LIST, ptr_WGT_LIST, fnam, &median);
    STD_MURES_ORIG = 1.48 * median;
    free(ABS_MURES_LIST);
  }
  else {
    // STDDEV (original implementation for Pantheon+)
    STD_MURES_ORIG = STD_MURES;
  }


  // - - - - 

  bool INVALID_SIGINT_APPROX = (STD_MURES_ORIG < AVG_MUERR);
  if  ( INVALID_SIGINT_APPROX && LABORT ) {
      sprintf(c1err,"Cannot compute sigint because STD < AVG_MUERR ??");
      sprintf(c2err,"STD=%.3f, sqrt(AVG_COV)=%.3f  N=%d",
	      STD_MURES_ORIG, AVG_MUERR, N_LIST );
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err) ;       
  } 
  

  tmp = STD_MURES_ORIG*STD_MURES_ORIG - AVG_MUCOV ;
  if (tmp < 0 ) {
    sigint_approx = -sqrt(fabs(tmp)) ; // fixed 9.22.2026
    if ( LEGACY_ALGORITHM ) { sigint_approx = 0. ; }
  }
  else 
    { sigint_approx = sqrt(tmp);  }

  // Sep 22 2026

  // - - - - - - - 
  // prepare interp-grid of sigint vs. RMS around sigint_approx.
  
  int    NBIN_SIGINT = 0,  N_ADJUST_SIGINT_HI = 0;
  double sigTmp_lo   = sigint_approx - (nbin_lo*sigint_bin) - 1.0E-7 ;
  double sigTmp_hi   = sigint_approx + (nbin_hi*sigint_bin) ;
  double sigTmp, covTmp, covtot=0.0, pull ;
  double sigTmp_store[MXSTORE_PULL], stdPull_store[MXSTORE_PULL], stdPull, avgPull ;
  double ONE = 1.0 ;
  bool BOUND_ONE = false;
  

  if ( LDMP ) {
    printf(" xxx - - - - - - - - - - - - \n");
    printf(" xxx %s: debug dump for %s with N_LIST=%d \n", fnam, callFun, N_LIST );
    printf(" xxx %s: AVG[MURES,MUCOV,MUERR] = %.3f, %.5f, %.3f \n",
	   fnam, AVG_MURES, AVG_MUCOV, AVG_MUERR);
    printf(" xxx %s: STD(MURES_ORIG) = %.3f \n", 
	   fnam, STD_MURES_ORIG);
    printf(" xxx %s: sigint[approx, (lo-hi)] = %.3f,  (%.3f to %.3f) \n",
	   fnam, sigint_approx, sigTmp_lo, sigTmp_hi);
    fflush(stdout);
  }

  // start with largest sigInt and decrease so that STD is increasing     
  // for the interp function below. 
  // for(sigTmp = sigTmp_hi; sigTmp >= sigTmp_lo; sigTmp -= sigint_bin ) {

  sigTmp      = sigTmp_hi;
  sigint_stop = sigTmp_lo;  // stop when reaching this limit

  if ( LEGACY_ALGORITHM ) { sigint_stop = -0.3 ; }

  while ( !BOUND_ONE ) {
    
    if ( sigTmp < sigint_stop ) {
      if ( LABORT ) {
	sprintf(c1err,"Cannot compute sigint because sig trial < %f ??", sigint_stop );
	sprintf(c2err,"STD=%le, sqrt(AVG_COV)=%le  N=%d", STD_MURES_ORIG, sqrt(AVG_MUCOV), N_LIST );
	errmsg(SEV_FATAL, 0, fnam, c1err, c2err) ;       
      }
      else { 
	return sigint_stop; 
      }
    }
    

    covTmp = sigTmp * fabs(sigTmp) ;
    double *MUPULL_LIST     = (double*) malloc(MEMD);
    double *ABS_MUPULL_LIST = (double*) malloc(MEMD);
    for(i=0; i < N_LIST; i++ ) {
      covtot = MUCOV_LIST[i] + covTmp; 
      if ( covTmp < 0  &&  covtot < covtotfloor ) { covtot = covtotfloor; }      
      pull        = (MURES_LIST[i] - AVG_MURES) / sqrt(covtot); 
      MUPULL_LIST[i]     = pull ;
      ABS_MUPULL_LIST[i] = fabs(pull) ;
    }

    if ( USE_MAD ) {
      arrayStat_MEDIAN(N_LIST, ABS_MUPULL_LIST, ptr_WGT_LIST, fnam, &median);
      stdPull = 1.48*median;
    }
    else {
      arrayStat_STD(N_LIST, MUPULL_LIST, ptr_WGT_LIST, fnam,
		    &avgPull, &stdPull); // <== returned
    }
   
    if ( LDMP ) {
      printf(" xxx %s: bin=%3d  covTMP=%.5f  covtot=%.5f  stdPull=%.4f \n",
	     fnam, NBIN_SIGINT, covTmp, covtot, stdPull) ; fflush(stdout);
    }

    free(MUPULL_LIST); free(ABS_MUPULL_LIST);

    // 9.23.2026: on first trial with max sigint, if corresponding min stdPull is > 1
    // then there is no hope to find bins with stdPull < 1 and > 1 since stdPull
    // can only increase. In this case, increase sigTmp_hi.
    //
    // Dec 2026: stdPull is NOT a simple function of sigTmp (covtotfloor and
    // heterogeneous MUCOV), so no analytic estimate; stdPull decreases
    // monotonically with sigTmp -> use steps that double each time
    // (0.1, 0.2, 0.4, ...) until stdPull < 1, then fine grid below.
    int MXADJUST_SIGINT_HI = 20 ;
    if ( NBIN_SIGINT == 0 && stdPull > 1.0 && N_ADJUST_SIGINT_HI < MXADJUST_SIGINT_HI ) {
      double delta_sigTmp = 10.0 * sigint_bin * (1+N_ADJUST_SIGINT_HI)*(1+N_ADJUST_SIGINT_HI) ;
      sigTmp += delta_sigTmp;
      printf(" WARNING: min stdPull = %.2f (N_LIST=%d) -> try fix with %.3f increase in max(sigint) (try %d) \n",
	     stdPull, N_LIST, delta_sigTmp, N_ADJUST_SIGINT_HI+1); fflush(stdout);
      N_ADJUST_SIGINT_HI++ ;
      continue ;
    }

    // - - - - 
    if ( stdPull == 0.0 ) {
      sprintf(c1err,"Invalid stdPull = %f", stdPull);
      sprintf(c2err,"NBIN_SIGINT=%d", NBIN_SIGINT);
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err) ;
    }

    if ( NBIN_SIGINT < MXSTORE_PULL) {
       stdPull_store[NBIN_SIGINT] = stdPull;
       sigTmp_store[NBIN_SIGINT]  = sigTmp ;
    }

    NBIN_SIGINT++ ;

    if (NBIN_SIGINT >= MXSTORE_PULL) {
      print_preAbort_banner(fnam);

      for(i=0; i < NBIN_SIGINT; i++ ) {
	printf("\t NBIN_SIGINT=%3d: sigTmp=%8.4f  stdPull=%8.4f \n",
	       i, sigTmp_store[i] , stdPull_store[i]  ); fflush(stdout);
      } 

      sprintf(c1err,"NBIN_SIGINT=%d exceeds bound MXSTORE_PULL=%d",
	      NBIN_SIGINT,MXSTORE_PULL);
      sprintf(c2err,"Increase bound or check array input");
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err) ;             
    }
    
    sigTmp -= sigint_bin;

    if ( stdPull > 1.0 ) { BOUND_ONE = true; }

  } // end sigTmnp loop


  // - - - - -
  if ( NBIN_SIGINT == 1 && fabs(stdPull_store[0]-1.0) < 0.001 )  { 
    return sigTmp_store[0] ;       // May 2 2024 
  }

 
  bool ONE_TEST = (ONE >= stdPull_store[0]) && (ONE <= stdPull_store[NBIN_SIGINT-1]) ;
  if ( !ONE_TEST ) { 
    print_preAbort_banner(fnam);
    printf("  sigTmp_store range is %f to %f \n", 
	   sigTmp_store[0], sigTmp_store[NBIN_SIGINT-1]);
    printf("  NBIN_SIGINT=%d N_LIST=%d sigint_approx=%f  sigint(lo,hi) = %.3f,%.3f \n", 
	   NBIN_SIGINT, N_LIST, sigint_approx, sigTmp_lo, sigTmp_hi );
    printf("  STD_MURES_ORIG=%f sqrt(AVG_MUCOV)=%f\n", 
	   STD_MURES_ORIG, sqrt(AVG_MUCOV) );

    sprintf(c1err,"ONE is NOT CONTAINED by stdPull_store array" );
    sprintf(c2err,"stdPull_store range is %f to %f",
	    stdPull_store[0], stdPull_store[NBIN_SIGINT-1]);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err) ;
  }
  // interpolate sigInt vs. stdPull at stdPull=1                          
  sigint = interp_1DFUN(OPT_INTERP, ONE, NBIN_SIGINT,
			stdPull_store, sigTmp_store, fnam);

  if ( LDMP ) {
    printf(" xxx %s: sigint(approx->final) = "
	   "%.4f -> %.4f  (<MURES>=%f)\n",
	   fnam, sigint_approx, sigint, AVG_MURES);
    printf(" xxx \n");
    fflush(stdout) ;
  }

  return sigint;

} // end sigint_muresid_list


// =============================================
void remove_quote(char *string) {

  // remove quote(s) from string
  // Input *string is returned without quotes.

  char q[]=  "'" ;
  char qq[] = "\"" ;
  char fnam[] = "remove_quote"; (void)fnam;
  // ----------- BEGIN ----------------

  if ( strstr(string,q) == NULL && strstr(string,qq) == NULL ) 
    { return ; }

  int i, i2, lens = strlen(string);
  char *string_orig = (char*) malloc( (lens+1) * sizeof(char) );  
  char ctmp[2] ;
  i2=0;  sprintf(string_orig,"%s", string);  string[0]=0; 
  for(i=0; i<lens; i++ ) {
    sprintf(ctmp, "%c", string_orig[i] ) ;
    if ( strcmp(ctmp,q)  == 0 ) { continue ; }
    if ( strcmp(ctmp,qq) == 0 ) { continue ; }
    sprintf(&string[i2], "%c", string_orig[i] );
    i2++ ;
  }

  free(string_orig);

  return ;

} // end remove_quote


// =============================================
void remove_char(char *string, char *c) {

  // Created Jun 2026
  // remove char *c from string.
  // Input *string is returned without *c.

  char fnam[] = "remove_char" ;  (void)fnam;

  // ----------- BEGIN ---------------

  if ( strstr(string,c) == NULL )   { return ; }

  int i, i2, lens = strlen(string);
  char *string_orig = (char*) malloc( (lens+1) * sizeof(char) );  
  char ctmp[2] ;
  i2=0;  sprintf(string_orig,"%s", string);  string[0]=0; 
  for(i=0; i<lens; i++ ) {
    sprintf(ctmp, "%c", string_orig[i] ) ;
    if ( strcmp(ctmp,c)  == 0 ) { continue ; }
    sprintf(&string[i2], "%c", string_orig[i] );
    i2++ ;
  }

  free(string_orig);

  return ;

} // end remove_char


// =========================================
void extractStringOpt(char *string, char *stringOpt) {

  // Created Aug 23 2016                          
  //                                                         
  // For input *string = 'blabla(stringOpt)moreBlaBla' 
  // return 
  //   *string    = 'blablamoreBlaBla' 
  //   *stringOpt = 'stringOpt'
  //  
  // i.e., remove () from *string and return contents of () 
  // in *stringOpt.  If there are no (), then *string is
  // returned unchanged and *stringOpt="".   

  int  i,lens = strlen(string);
  int  L=0, R=0 ;                // Left & Right parentheses logicals 
  char *stringLocal, ctmp[2] ;
  char fnam[] = "extractStringOpt"; (void)fnam ;

  // --------------- BEGIN --------------    

  stringOpt[0]=0;
  if ( strstr(string,"(") == NULL ) { return ; }

  stringLocal = (char*) malloc ( (lens+2)*sizeof(char) );
  sprintf(stringLocal, "%s", string);  string[0]=0; ;

  for(i=0; i < lens; i++ ) {
    sprintf(ctmp, "%c", stringLocal[i] ) ;
    if ( *ctmp == '(' ) { L=1; R=0; continue ; }
    if ( *ctmp == ')' ) { R=1; L=0; continue ; }

    if ( L==1 && R==0 )
      { strcat(stringOpt,ctmp); }
    else
      { strcat(string,ctmp); }

  }

  free(stringLocal);
  return ;

} // end extractStringOpt

void extractstringopt_(char *string, char *stringOpt) 
{ extractStringOpt(string,stringOpt); }

// ===============================================
void  remove_string_termination(char *STRING, int LENTOT) {

  // Created Jan 2014 by R.Kessler
  // remove string termination and replace with padding
  // up to length LENTOT. Note that inputs *STRING is modified.
  int ic, LEN;
  // -------------- BEGIN -------------
  LEN = strlen(STRING);
  for(ic=LEN; ic < LENTOT; ic++ )  { STRING[ic] = ' ' ;  }
} 

// ====================================
void trim_blank_spaces(char *string) {

  // April 2013
  // return string without blank spaces.
  // Assume that first blank space after char is end of string
  // Examples:
  //   "BLA1   BLA2   " -> "BLA1".
  //   "   BLA1   BLA2" -> "BLA1".
  // Note that input string is overwritten !
  // 
  // strlen() is NOT used in case there is no '\0' termination.
  //
  // Jan 10 2017: check for termination char '\0' so that it now
  //              works for properly terminated strings with no
  //              extra blank spaces.
  //
  // Mar 13 2019:
  //  Check \r and \n for <CR> or line-feed. 
  //  

  int MXchar, i, FOUNDCHAR, ISCHAR, ISBLANK, ISTERM ;
  char *tmpString, c1[2] ;
  //  char fnam[] = "trim_blank_spaces" ;

  // -------------- BEGIN ---------

  MXchar  = 1000 ;

  // alloate temporary/huge array since we don't know the length
  // and cannot use strlen.
  tmpString = (char*) malloc( sizeof(char) * MXchar ) ;
  tmpString[0]=0;

  if ( strlen(string) == 0 ) { return; } // Aug 2014

  //  printf(" xxx trim string='%s' \n",string); fflush(stdout);

  // transfer non-null chars in string to tmpString
  FOUNDCHAR = 0 ;

  for ( i=0; i < MXchar-1; i++ ) {
    sprintf(c1, "%c", string[i] );
    ISBLANK = ( string[i] == ' '  )  ;
    ISCHAR  = ( ISBLANK == 0  );
    ISTERM  = ( string[i] == '\0' || string[i] == '\n' || string[i]=='\r' ) ;

    /*
    printf(" xxx ----------------- \n");
    printf(" xxx %s: '%s'(%d): ISCHAR=%d  ISBLANK=%d FOUNDCH=%d  ISTERM=%d \n",
	   fnam, string, i, ISCHAR, ISBLANK, FOUNDCHAR, ISTERM);
    printf(" xxx %s: tmpString = '%s'  will; add c1='%s' \n",  
	   fnam, tmpString, c1);
    */

    if ( ISCHAR ) { FOUNDCHAR++ ; } // once set, stays set

    if ( ISBLANK && FOUNDCHAR ) { goto DONE ; }
    if ( ISTERM               ) { goto DONE ; }

    if ( ISCHAR )  { strcat(tmpString,c1); } 
  }


  // overwrite input arg.
 DONE:

  sprintf(string, "%s", tmpString);
  free(tmpString);
  
} // end of trim_blank_spaces

int index_charString(char *c, char *s) {
  // Nov 9 2020
  // Return index of character *c in string *s
  int indx  = -9;
  char *e   = strstr(s,c);
  if ( e != NULL ) { indx = (int)(e-s); }

  return(indx);

} // index_charString

void splitString(char *string, char *sep, char *callFun, int MXsplit,
		 int *Nsplit, char **ptrSplit ) {

  // Created July 2016
  //
  // Inputs:
  //    *string  : string to split (preserved)
  //    *sep     : separator, e.g., ',' or ' ' or '+'
  //    *callFun : name of calling function for abort message
  //    MXsplit  : abort if Nsplit >= MXsplit
  //
  // Output :
  //  *Nsplit     : number of split elements return in ptrSplit
  //  **ptrSplit  : array of pointers to split elements
  //
  // Aug 18 2021
  //   remove termination char in case extra blank spaces + <CR> are included.
  // Apr 22 2023: 
  //   pass calling function *callFun for abort message
  // ---------------

  bool ISTERM;
  int LEN, N;
  char *localString, *ptrtok, lastc[2] ;

  static char fnam_local[] = "splitString";
  char fnam[200];

  // ------------ BEGIN ---------------
  LEN         = strlen(string);
  if(LEN==0) { *Nsplit=0; return; }

  localString = (char*) malloc( (LEN+10) * sizeof(char) );
  sprintf(localString, "%s", string);

  // remove termination char
  sprintf(lastc,"%c", localString[LEN-1]);
  ISTERM  = ( lastc[0] == '\0' || lastc[0] == '\n' || lastc[0] == '\r' );
  if ( ISTERM ) { localString[LEN-1] = 0; }

  ptrtok      = strtok(localString,sep) ; // split string
  N=0;

  while ( ptrtok != NULL  ) {
    if ( N < MXsplit ) 
      { sscanf(ptrtok,"%s", ptrSplit[N] );  }
    ptrtok = strtok(NULL, sep);
    N++ ;
  }

  if ( N > MXsplit ) {
    concat_callfun_plus_fnam(callFun, fnam_local, fnam);
    sprintf(c1err, "Nsplit = %d  exceeds bound MXsplit=%d", N, MXsplit );
    sprintf(c2err, "string to split= '%s'  ; split separator= '%s' ", string, sep);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err) ; 
  }


  *Nsplit = N ; // load output arg
  free(localString);

  return ;

} // end splitString


void nsplitString(char *string, char *sepList, char *callFun, int MXsplit,
                  int *Nsplit, char **ptrSplit, char *sep ) {

  // Created Mar 27 2026
  // Similar to splitString, except sepList is a list of separators to check.
  // Example: sepList = " ," -> check for space and comma sep; return *sep = 
  // found separator (single char)
  // Initial use is to check PLUS or MINUS separator in variables for SEARCHEFF maps.
  
  int  i, LENsepList = strlen(sepList);

  char fnam[200];
  concat_callfun_plus_fnam(callFun, "nsplitString", fnam);

  // ---------- BEGIN ---------

  for(i=0; i < LENsepList; i++ ) {
    sprintf(sep, "%c", sepList[i] );
    if( strstr(string,sep) != NULL ) {
      splitString(string, sep, fnam, MXsplit, Nsplit, ptrSplit );
      return ;
    }
  }

  // did not find any separator, so return null sep, and 1 split substring = string
  sep[0] = 0;   *Nsplit = 1;     sprintf(ptrSplit[0], "%s", string);

  return ;
} // end nsplitString

void splitString2(char *string, char *sep, int MXsplit,
		  int *Nsplit, char **ptrSplit) {

  // ----
  // Use strtok_r ... much faster than strtok, 
  // but input string is destroyed.
  // ----
  //
  // Created July 2016                                
  //                                                                  
  // Inputs:                                                           
  //    *string  : string to split (destroyed)
  //    *sep     : separator, e.g., ',' or ' ' or '+'            
  //    MXsplit  : abort if Nsplit >= MXsplit                    
  //                                   
  // Output : 
  //  *Nsplit     : number of split elements return in ptrSplit 
  //  **ptrSplit  : array of pointers to split elements    
  //
  // Dec 27 2017: avoid <CR> in case of fgets scooping up extra
  //              blank spaces.
  //
  // Sep 10 2026: add abort if N > MXsplit
  // ---------------                                             

  int   N;
  char *localString, *token ;
  char fnam[] = "splitString2" ; (void)fnam;

  // ------------ BEGIN ---------------

  localString = string ;
  N=0;

  while (( token = strtok_r(localString, sep, &localString ))) {

    /*
    printf(" xxx %s: token = '%s' L=%d \n", 
    fnam, token, strlen(token));  */

    if ( token[0] != '\0'  && token[0] != '\n' ) {
      if ( N < MXsplit ) {  sprintf(ptrSplit[N],"%s", token );  }
      N++ ;
    }
  }

  if ( N > MXsplit ) {
    sprintf(c1err, "Nsplit = %d  exceeds bound MXsplit=%d", N, MXsplit );
    sprintf(c2err, "string to split begins with '%s'  ; split separator= '%s' ", string, sep);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err) ; 
  }

  *Nsplit = N ; // load output arg       

  return ;

}  // end of splitString2


// ======================================================================
void splitString3(char *string, char sep, int MXsplit,
		  int *Nsplit, char **ptrWord, int *lenWord) {

  // Created Apr 2026
  // Fast in-place split: no copy of words and no preallocated buffers
  // (unlike splitString2, which copies each word with sprintf).
  //
  // Inputs:
  //    *string  : string to split ; MODIFIED: a '\0' is written after each
  //               word, so each word is a regular C-string (strtod, atoi, ...).
  //    sep      : single-char separator (e.g., ' ' or ',' or '+') ; 
  //               consecutive separators are skipped (as with strtok_r).
  //    MXsplit  : size of ptrWord[] (and lenWord[] if not NULL)
  //
  // Output:
  //   *Nsplit    : total number of words, including words beyond MXsplit
  //   **ptrWord  : pointers to start of each word, inside 'string'.
  //                Valid only while 'string' is alive and unchanged.
  //                Only the first MXsplit words are stored.
  //   *lenWord   : length of each word, or NULL if not needed.
  //
  // No abort if Nsplit > MXsplit; caller decides what to do.
  // ---------------

  int   N = 0 ;
  char *p = string, *p0 ;

  // ------------ BEGIN ---------------

  while ( *p != '\0' ) {
    while ( *p == sep ) { p++; }
    if ( *p == '\0' ) { break; }

    p0 = p ;
    while ( *p != sep && *p != '\0' ) { p++; }

    if ( N < MXsplit ) { 
      ptrWord[N] = p0 ; 
      if ( lenWord != NULL ) { lenWord[N] = (int)(p - p0); }
    }

    if ( *p != '\0' ) { *p = '\0'; p++; }  // terminate word
    N++ ;
  }

  *Nsplit = N ;

  return ;

}  // end of splitString3


// ======================================================================
// Extended-precision path (D1) only where long double is x87 80-bit with 
// 64-bit precision by default (Linux on x86); otherwise use strtod fallback.
#if ( defined(__x86_64__) || defined(__i386__) ) && defined(__linux__) && ( LDBL_MANT_DIG == 64 )
#define STRTOD_FAST_LD 1
#endif

double strtod_fast(const char *str, char **endptr) {

  // Created Apr 2026
  // Drop-in replacement for strtod(str,endptr) that is much faster for 
  // typical decimal strings, and returns the identical double.
  //
  // Fast path (Clinger): if the decimal mantissa is an integer M <= 2^53 
  // and the power of 10 satisfies |k| <= 22, then M*10^k (or M/10^-k) is 
  // exact in both operands and has a single rounding step, so the result 
  // is correctly rounded, bit-for-bit the same as strtod
  // (requires SSE2 double arithmetic and default rounding mode).
  //
  // Extended path (up to 19 digits): M < 2^64 and 10^k (k <= 27) are exact 
  // in a 64-bit significand (long double), so M*10^k or M/10^-k has one 
  // rounding to long double, and then one rounding to double. This double
  // rounding can differ from strtod only if the long double result is 
  // within 1 ulp(long double) of a halfway point between two doubles;
  // these cases (11 low bits = 0x3FF, 0x400, 0x401; ~0.15% of random 
  // inputs) are passed to strtod. Result is bit-identical to strtod.
  //
  // Anything else (more than 19 digits, larger mantissa or exponent, 
  // nan, inf, hex, no digits ...) is passed to strtod.
  // ---------------

  static const double P10[23] = { 
    1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11,
    1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22 } ;
  const unsigned long long MXMANT = 9007199254740992ULL ; // 2^53

  const char *p = str ;
  bool  neg = false ;
  unsigned long long mant = 0 ;
  int   ndig = 0, nfrac = 0, exp10 = 0, ndig_total = 0 ;
  double val ;

  // ------------ BEGIN ---------------

  while ( *p==' ' || (*p >= '\t' && *p <= '\r') ) { p++; }  // as strtod

  if ( *p == '-' ) { neg = true; p++; }  else if ( *p == '+' ) { p++; }

  if ( p[0] == '0' && (p[1] == 'x' || p[1] == 'X') ) { goto SLOW ; } // hex float

  // integer part
  while ( *p >= '0' && *p <= '9' ) {
    ndig_total++ ;
    if ( mant > 0 || *p != '0' ) { ndig++ ; }
    mant = mant*10 + (unsigned)(*p - '0') ;
    if ( ndig > 19 ) { goto SLOW ; }
    p++ ;
  }

  // fractional part
  if ( *p == '.' ) {
    p++ ;
    while ( *p >= '0' && *p <= '9' ) {
      ndig_total++ ;
      if ( mant > 0 || *p != '0' ) { ndig++ ; }
      mant = mant*10 + (unsigned)(*p - '0') ;
      nfrac++ ;
      if ( ndig > 19 ) { goto SLOW ; }
      p++ ;
    }
  }

  if ( ndig_total == 0 ) { goto SLOW ; }  // no digits: nan, inf, hex, junk

  // optional exponent; consume only if 'e' is followed by [sign]digit
  if ( *p == 'e' || *p == 'E' ) {
    const char *q = p + 1 ;
    bool eneg = false ;
    int  eval = 0, ned = 0 ;
    if ( *q == '-' ) { eneg = true; q++; }  else if ( *q == '+' ) { q++; }
    while ( *q >= '0' && *q <= '9' ) {
      if ( eval < 10000 ) { eval = eval*10 + (*q - '0'); }
      ned++ ; q++ ;
    }
    if ( ned > 0 ) { 
      exp10 = eneg ? -eval : eval ;  
      p = q ;
    }
  }

  exp10 -= nfrac ;

#ifdef STRTOD_FAST_LD
  if ( mant > MXMANT && exp10 >= -27 && exp10 <= 27 ) {
    static const long double P10L[28] = { 
      1e0L, 1e1L, 1e2L, 1e3L, 1e4L, 1e5L, 1e6L, 1e7L, 1e8L, 1e9L, 1e10L, 
      1e11L, 1e12L, 1e13L, 1e14L, 1e15L, 1e16L, 1e17L, 1e18L, 1e19L, 1e20L,
      1e21L, 1e22L, 1e23L, 1e24L, 1e25L, 1e26L, 1e27L } ;
    volatile long double rld = (long double)mant ;
    unsigned long long bits ;
    if ( exp10 < 0 )  { rld = rld / P10L[-exp10]; }
    else              { rld = rld * P10L[exp10]; }
    memcpy(&bits, (const void*)&rld, sizeof(bits));   // 64-bit significand
    bits &= 0x7FFULL ;                                 // bits below double
    if ( bits < 0x3FFULL || bits > 0x401ULL ) {
      val = (double)rld ;
      if ( endptr != NULL ) { *endptr = (char*)p ; }
      return ( neg ? -val : val ) ;
    }
    goto SLOW ;
  }
#endif

  if ( mant > MXMANT || exp10 < -22 || exp10 > 22 ) { goto SLOW ; }

  val = (double)mant ;
  if ( exp10 < 0 )  { val /= P10[-exp10]; }
  else              { val *= P10[exp10]; }

  if ( endptr != NULL ) { *endptr = (char*)p ; }
  return ( neg ? -val : val ) ;

 SLOW:
  return strtod(str, endptr) ;

}  // end of strtod_fast


// ======================================================================                                                            
void splitString_protect(char *string, char *sep, char *protect, char *callFun, int MXsplit,
                         int *Nsplit, char **ptrSplit ) {

  // Created Juj 2026
  // Similar to splitString, but protect splitting content inside *protect symbols.
  // 
  // Examples with sep = + and protect = || 
  //   string = '|N_DEEP+N_WIDE|'  
  //      -> returns Nsplit=1 and ptrSplit[0] = N_DEEP+N_WIDE because the || symbols 
  //         protect everything inside from being split.
  //
  //  string = |N_DEEP+N_WIDE|+DEEP
  //    -> returns  Nsplit=2 and
  //          ptrSplit[0] = N_DEEP+N_WIDE
  //          ptrSplit[1] = DEEP
  //
  //  string = |N_DEEP+N_WIDE|+DEEP+WIDE+|S_DEEP+S_WIDE|
  //    -> returns Nsplit=4 and
  //          ptrSplit[0] = N_DEEP+N_WIDE
  //          ptrSplit[1] = DEEP
  //          ptrSplit[2] = WIDE
  //          ptrSplit[3] = S_DEEP+S_WIDE
  //
  // *protect must have len=2; e.g, ||  or  []   or ()
  //
  int LEN_STRING  = strlen(string);
  int LEN_PROTECT = strlen(protect);

  int i, Nsplit_local=0 ;

  int LDMP = 0 ;
  char protect0[2], protect1[2];

  char fnam[200];
  concat_callfun_plus_fnam(callFun, "splitString_protect", fnam);

  // ------------- BEGIN --------------                         

  if ( LEN_PROTECT != 2 ) {
    sprintf(c1err,"Invalid input protect = '%s' has %d chars \n", protect, LEN_PROTECT);
    sprintf(c2err,"protect string must have 2 characters; e.g. || or []");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err) ; 
  }

  sprintf(protect0, "%c", protect[0] );
  sprintf(protect1, "%c", protect[1] );

  bool FOUND_PROTECT_START = false, FOUND_PROTECT_END = false;
  bool FOUND_SEP=false, FOUND_SEP_LAST=false, ISCHAR_PROTECT ;
  char c[2]="", c_last[2]="";
  int  NCHAR_PROTECT = -9 ;

  for(i=0; i < MXsplit; i++ ) { ptrSplit[i][0] = 0 ; }

  for(i=0; i < LEN_STRING; i++ ) {
    sprintf(c, "%c", string[i] );

    FOUND_SEP           = ( strcmp(c,sep)      == 0 );
    FOUND_SEP_LAST      = ( strcmp(c_last,sep) == 0 );

    ISCHAR_PROTECT = false;

    if ( NCHAR_PROTECT < 0 ) {
      FOUND_PROTECT_START = ( strcmp(c,protect0) == 0 );
      if ( FOUND_PROTECT_START )
        { FOUND_PROTECT_END=false; NCHAR_PROTECT=0 ; ISCHAR_PROTECT=true; }
    }


    if ( NCHAR_PROTECT > 1 )  {
      FOUND_PROTECT_END   = ( strcmp(c,protect1) == 0 );
      if ( FOUND_PROTECT_END   )
        { FOUND_PROTECT_START = false; NCHAR_PROTECT=-9; ISCHAR_PROTECT=true ; }
    }

    if ( LDMP ) {
      printf(" xxx  c[last,now]='%s,%s' -> FOUND_SEP[last,now]=%d,%d  "
	     "PROTECT[START,END | ISCHAR,NCHAR] = %d %d | %d %d\n",
             c_last, c, FOUND_SEP_LAST, FOUND_SEP,
             FOUND_PROTECT_START, FOUND_PROTECT_END,
             ISCHAR_PROTECT, NCHAR_PROTECT );
    }

    if ( ISCHAR_PROTECT ) { continue; }

    if ( FOUND_SEP_LAST && NCHAR_PROTECT <= 0 ) {
      Nsplit_local++ ;  // increment next field index
    }

    bool STORE_CHAR = true;
    if ( FOUND_SEP && NCHAR_PROTECT < 0 ) { STORE_CHAR = false; }

    if ( STORE_CHAR ) 
      { strcat(ptrSplit[Nsplit_local], c); }  // increment next char in field name

    if ( FOUND_PROTECT_START ) { NCHAR_PROTECT++; }
    sprintf(c_last, "%s", c);
  }


  *Nsplit = Nsplit_local + 1 ;
  return ;

} // end splitString_protect                                                                                                         

void split2doubles(char *string, char *sep, double *dval) {

  // Created May 29025 [copied from split2floats from Jun 26 2019]
  // for *string = 'xxx[sep]yyy,
  // returns dval[0]=xxx and dval[1]=yyy.
  // Example:
  //   Input string   = 1.3,4.6
  //   Output dval[0] = 1.3
  //   Output dval[1] = 4.6
  //
  // Example:
  //   Input string   =  1.3
  //   Output dval[0] =  1.3
  //   Output dval[1] =  1.3
  //
  int Nsplit ;
  char cnum[2][40], *cptr[2];  cptr[0]=cnum[0]; cptr[1]=cnum[1];
  char fnam[] = "split2doubles" ;
  // ---------------- BEGIN --------------------

  dval[0] = dval[1] = -9.0 ;

  if ( strstr(string,sep) == NULL ) 
    { sscanf(string, "%le", &dval[0] ); dval[1]=dval[0];  return ;  }
  

  // split the string by the sep input
  splitString(string, sep, fnam, 2, &Nsplit, cptr);
  if ( Nsplit != 2 ) {
    sprintf(c1err,"Invalid Nsplit=%d (expected 2)", Nsplit);
    sprintf(c2err,"Input string='%s'  sep='%s' ", string, sep);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err) ; 
  }

  sscanf(cnum[0], "%le", &dval[0] );
  sscanf(cnum[1], "%le", &dval[1] );

  return;
} // end split2doubles


void split2floats(char *string, char *sep, float *fval) {
  // May 2025: See plit2doubles for explanation
  double dval[2];
  //  char fnam[] = "split2floats" ;
  // ---------------- BEGIN --------------------
  split2doubles(string, sep, dval);
  fval[0] = (float)dval[0];
  fval[1] = (float)dval[1];
  return;
} // end split2floats



void split2floats_legacy(char *string, char *sep, float *fval) {

  // Created Jun 26 2019
  // for *string = 'xxx[sep]yyy,
  // returns fval[0]=xxx and fval[1]=yyy.
  // Example:
  //   Input string   = 1.3,4.6
  //   Output fval[0] = 1.3
  //   Output fval[1] = 4.6
  //
  // Example:
  //   Input string   =  1.3
  //   Output fval[0] =  1.3
  //   Output fval[1] =  1.3
  //
  int Nsplit ;
  char cnum[2][40], *cptr[2];  cptr[0]=cnum[0]; cptr[1]=cnum[1];
  char fnam[] = "split2floats_legacy" ;
  // ---------------- BEGIN --------------------

  fval[0] = fval[1] = -9.0 ;

  if ( strstr(string,sep) == NULL ) 
    { sscanf(string, "%f", &fval[0] ); fval[1]=fval[0];  return ;  }
  

  // split the string by the sep input
  splitString(string, sep, fnam, 2, &Nsplit, cptr);
  if ( Nsplit != 2 ) {
    sprintf(c1err,"Invalid Nsplit=%d (expected 2)", Nsplit);
    sprintf(c2err,"Input string='%s'  sep='%s' ", string, sep);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err) ; 
  }

  sscanf(cnum[0], "%f", &fval[0] );
  sscanf(cnum[1], "%f", &fval[1] );

  return;
} // end split2float2_legacy


// =====================================
void warn_NVAR_KEY(char *fileName) {
  printf("   WARNING: Should remove obsolete NVAR key from %s\n", fileName);
} 

// =====================================
int file_timeDif(char *file1, char *file2) {

  // Mar  29, 2011
  // Return time-stamp difference between file1 and file2.
  // Dif > 0 if  file1 is  more  recent
  // Dif < 0 if  file1 is  older.
  //
  // Aug 18 2020: Allow for .gz in either file.

  char fnam[] = "file_timeDif" ;

  char file1gz[MXPATHLEN], file2gz[MXPATHLEN];
  struct stat statbuf1, statbuf1gz;
  struct stat statbuf2, statbuf2gz;

  int j1, j2, j1gz, j2gz, t1,  t2 ;

  // ------------ BEGIN ----------------

  j1 = stat(file1, &statbuf1); // returns 0 if file exists
  j2 = stat(file2, &statbuf2);

  sprintf(file1gz, "%s.gz", file1);
  sprintf(file2gz, "%s.gz", file2);
  j1gz = stat( file1gz, &statbuf1gz); 
  j2gz = stat( file2gz, &statbuf2gz);

  if ( j1 !=0 && j1gz != 0 ) {
    sprintf(c1err,"istat returned %d  for", j1);
    sprintf(c2err,"file1='%s' ", file1);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }

  if ( j2 !=0  && j2gz != 0 ) {
    sprintf(c1err,"istat returned %d  for", j2);
    sprintf(c2err,"file2='%s' ", file2);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }

  if ( j1 == 0 )
    { t1 = statbuf1.st_mtime ; }
  else
    { t1 = statbuf1gz.st_mtime ; }

  if ( j2 == 0 ) 
    { t2 = statbuf2.st_mtime ; }
  else
    { t2 = statbuf2gz.st_mtime ; }

  return t1 - t2 ;

} // end of  file_timeDif

// =====================================
int nrow_read(char *file, char *callFun) {

  // Created Jan 19 2016 by R.Kessler
  // read and return number of rows in ascii *file.
  // *calFun is the name of the calling function to 
  // print in case of error.
  // Useful to estimate malloc size.
  //
  // Dec 29 2017: use open_TEXTgz to read gzipped files.

  int NROW = 0, GZIPFLAG ;
  FILE *fp;
  char line[1000];
  char fnam[200];
  concat_callfun_plus_fnam(callFun, "nrow_read", fnam);

  fp = open_TEXTgz(file, "rt", 0, &GZIPFLAG, fnam );

  if ( fp == NULL ) {
    sprintf(c1err,"Could not open file:");
    sprintf(c2err," %s", file );
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }

  while ( fgets (line, 1000, fp) !=NULL  ) {  NROW++ ; }
  fclose(fp);

  return(NROW);

} // end nrow_read



// =====================================
int rd2columnFile(
		   char *file   // (I) file to read
		   , int MXROW  // (I) max size of column arrays
		   , int *Nrow  // (O) number of rows read from file
		   , double *column1, double *column2 // (O) column data
		   , int OPT
		   ) {

  // open  *file and read/return 2 data columns.
  // Abort if Nrow exceeds MXROW or if file does not exist.
  // Returns SUCCESS flag upon completion
  // Skips rows that have comments starting with #, !, %
  //
  // OPT |= 1 --> do NOT abort on missing file; return ERROR instead
  //
  // Dec 29 2017: use open_TEXTgz() to allow for gzipped file.
  // Oct 17 2020: skip optional DOCUMENTATION lines
  // Dec 05 2023: add OPT arg
  FILE *fp ;
  int  n, GZIPFLAG, IS_DOCANA=0 ;
  double tmp1, tmp2;  
  char line[MXPATHLEN], tmpline[MXPATHLEN], s1[40], s2[40] ;
  char *ptrtok ;
  char fnam[] = "rd2columnFile" ;

  // -------------- BEGIN ---------

  fp = open_TEXTgz(file, "rt", 0, &GZIPFLAG, fnam );
  if ( fp == NULL ) {
    if ( (OPT & 1) > 0 ) {
      return ERROR;
    }
    else {
      sprintf(c1err,"Could not open file");
      sprintf(c2err,"%s", file);
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
    }
  }

  *Nrow =  n = 0;

  while ( fgets (line, 180, fp) !=NULL  ) {

    // skip blank lines
    if ( strlen(line) <= 2 ) { continue ; }
    
    // break of tmpline into blank-separated strings
    sprintf(tmpline,"%s", line);
    ptrtok = strtok(tmpline," ");
    sscanf ( ptrtok, "%s", s1 );
    ptrtok = strtok(NULL, " ");

    // skip comment-lines
    if ( commentchar(s1) ) { continue ; }

    // skip DOCUMENTATION lines (Oct 2020)
    if (strcmp(s1,KEYNAME_DOCANA_REQUIRED)  == 0 ) 
      { IS_DOCANA = 1; }
    if (strcmp(s1,KEYNAME2_DOCANA_REQUIRED) == 0 ) 
      { IS_DOCANA = 0; continue; }

    if (IS_DOCANA) { continue; }

    // get 2nd string 
    sscanf ( ptrtok, "%s", s2 );
    ptrtok = strtok(NULL, " ");

    // strip off the numerical values
    sscanf(s1, "%le" , &tmp1 ) ;
    sscanf(s2, "%le" , &tmp2 ) ;

    column1[n] = tmp1 ;
    column2[n] = tmp2 ;

    n++ ;
    if ( n >= MXROW ) {
      sprintf(c1err,"Nrow exceeds MXROW=%d for file", MXROW );
      sprintf(c2err,"%s", file);
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
    }

  } // end of while loop


  *Nrow = n ;
  fclose(fp);

  return SUCCESS ;

}  // rd2columnFile

// define mangle routine for fortran
int rd2columnfile_(char *file, int *MXROW, int *Nrow,
		   double *col1, double *col2, int *OPT) {
  return rd2columnFile(file,*MXROW, Nrow, col1, col2, *OPT);
}


// ==========================================
int commentchar(char *str) {

  // returns 1 if input string s is a comment character
  // such as #  %  ! 
  // Nov 17 2021: Return true on blank string.

  char c1[2];
  if ( strlen(str) == 0 ) return 1;
  sprintf(c1,"%c", str[0]);

  if ( strcmp(c1,"#") == 0 ) return  1 ;
  if ( strcmp(c1,"!") == 0 ) return  1 ;
  if ( strcmp(c1,"%") == 0 ) return  1 ;
  if ( strcmp(c1,"@") == 0 ) return  1 ;
  return  0;
}

// ==================
void remove_comment(char *string) {

  //  Created Mar 2023
  // If input string = 'GENMODEL: ABC # this is crazy model
  // then this function returns
  //    sring = 'GENMODEL: ABC 

  char *e = strchr(string, '#');
  int index;
  char fnam[] = "remove_comment" ;  (void)fnam ;

  // -------- BEGIN ----------
  if ( e != NULL ) {
    index = (int)(e - string);
    string[index] = 0;
  }
  return;
} // end remove_comment

// ============================================
void fillbins(int OPT, char *name, int NBIN, float *RANGE, 
	      float *BINSIZE, float *GRIDVAL ) {

  // Created Octg 16, 2010 by RSK
  // For input NBIN and *RANGE (min,max),
  // return *BINSIZE  and *GRIDVAL array
  // OPT=1 : grid goes from MIN to MAX
  // OPT=2 : grid goes from MIN+BINSIZE/2 to MAX-BINSIZE/2
  //         (i.e, bin-centers like HBOOK histograms)
  //
  // Initial use is for sngridtools.c
  // if *name is NOT null, then print each gridval


  float VALMIN, VALMAX, DIF, xi, VAL, BIN, BINOFF ;
  int i, LDMP ;

  char fnam[] = "fillbins" ;

  // --------------- BEGIN --------------

  if ( NBIN <= 0 ) {
    sprintf(c1err,"invalid NBIN=%d for '%s' ", NBIN, name );
    errmsg(SEV_FATAL, 0, fnam, c1err, BLANK_STRING );
  }

  VALMIN = *(RANGE+0); 
  VALMAX = *(RANGE+1); 
  DIF    =  VALMAX - VALMIN ;

  if ( OPT == 2 || NBIN == 1 ) {
    BIN    =  DIF / (float)(NBIN);
    BINOFF = 0.5;
  }
  else {
    BIN    =  DIF / (float)(NBIN-1);
    BINOFF = 0.0 ;
  }

  *BINSIZE = BIN ;

  LDMP = strlen(name);
  if ( LDMP ) printf(" %2d GRID-BINS for %8s : ", NBIN, name );


  // now fill grid value at each grid center

  for ( i = 0; i < NBIN; i++ ) {
    xi = (float)i;
    VAL = VALMIN + BIN * (xi + BINOFF) ;
    *(GRIDVAL+i) = VAL;

    if ( LDMP ) printf("%6.2f ", VAL);
  }

  if ( LDMP ) printf("\n");


} // end of fillbins



// ***********************************
double getRan_Flat(int ilist, double *range ) {

  // return random number between range[0] and range[1]
  // 'ilist' selects which random list.
  // Jul 12 2021: rename FlatRan -> getRan_Flat

  double xran, dif, rantmp;
  double x0, x1;

  xran     = getRan_Flat1(ilist);
  x0       = range[0] ;
  x1       = range[1] ;
  dif      = x1 - x0;
  rantmp   = x0  + xran * dif ;

  return rantmp;

}  // end of rangen


// ****************************************
double getRan_GaussAsym(double siglo, double sighi, double peakinterval ) {

  // Return random number from bifurcate gaussian
  // with sigmas = "siglo" and "sighi" and peak = 0.0
  // Peak Interval extends from 0 to 0 + peakinterval
  // siglo extends below 0 
  // sighi extends above peakinterval
  //
  // Jan 2012: always pick random number to keep randoms synced.
  // July 6 2021 added peakinterval argument 

  double rr, rg, psum, biran, p[3]   ;
  double BIGAUSSNORMCON = 1.25331413732 ;
    // ---------- BEGIN ------------


  // pick random number to decide which half of the gaussian we are on
  rr = getRan_Flat1(1) ;  // pick random number between 0 and 1

  biran = 0.;

  if ( siglo == 0.0 && sighi == 0.0 ) { return biran;  } 

  psum = (siglo + sighi) * BIGAUSSNORMCON + peakinterval ;
  p[0] = (siglo * BIGAUSSNORMCON) / psum ;
  p[1] = p[0] + peakinterval / psum ; 
  p[2] = p[1] + (sighi * BIGAUSSNORMCON) / psum ; 

  if (rr < p[0]) {
    //useGauss_lo = true ; 
    rg = getRan_Gauss(1) ;
    biran = -fabs(rg) * siglo ; 
  }
  else if (rr < p[1]) {
    //use_peakinterval = true ;
    rg = getRan_Flat1(1) ; 
    biran = (peakinterval * rg) ; 
  }
  else {
    //useGauss_hi = true ; 
    rg = getRan_Gauss(1) ; 
    biran = +fabs(rg) * sighi + peakinterval ; 
  }

  return biran ;

} // end of getRan_GaussAsym


// **********************************************
double getRan_skewGauss(double xmin, double xmax, 
			double siglo, double sighi, 
			double skewlo, double skewhi) {

  //  Mar 16 2014
  //
  // Select random number from skewed Gaussian defined by
  //
  //      SG(x) = exp [ x^2 / (2 * SIG^2) ]
  // where
  //   SIGLO = siglo + |x|*skewlo
  //   SIGHI = sighi + |x|*skewhi
  //
  //
  // Notes:
  //   *  'skew' is not the usual definition of a skewed Gaussian.
  //   *  xmin, xmax are bounds such that peak of distribution is 
  //      xpeak=0; therefore pass xmin = XMIN-XPEAK and xmax = XMAX-XPEAK.  
  //   * xmin must be negative, and xmax must be positive.
  //   * siglo and sighi must both be positive
  //   * skew can be positive or negative, but if SIGLO or SIGHI
  //     become negative, code aborts.
  //
  // Method:
  // Since we cannot do exact solution, select bi_Gaussian random 'x' 
  // from Bounding BiGaussian Function [BBGF] defined with the skewed
  // sigma = |xmax| or |xmin|,  depending on the sign of skew.
  // Then assign probability Prob = SG(x)/BBGF(x) and verify that
  // 0 <= P <= 1. Keep selecting from BBGF until random(0-1) < Prob.
  //

  double SIGHI_BBGF, SIGLO_BBGF, x, P_BBGF, P_SG, Prob, ran1 ;
  char fnam[] = "getRan_skewGauss" ;
  int NTRY;
  int MXTRY = 100 ;

  // ------------ BEGIN -----------

  // define BBGF = Bounding Bi-Gaussian Function
  if ( skewlo > 0.0 ) 
    { SIGLO_BBGF = fabs(xmin) ; }
  else 
    { SIGLO_BBGF = siglo ; }


  if ( skewhi > 0.0 ) 
    { SIGHI_BBGF = fabs(xmax) ; }
  else 
    { SIGHI_BBGF = sighi ; }


  sprintf(c2err,"BND=%6.3f,%6.3f  sig=%6.3f,%6.3f  skew=%.3f,%.3f", 
	  xmin,xmax, siglo,sighi, skewlo,skewhi );
  


  NTRY = 0 ;
  P_SG = P_BBGF = Prob = ran1 = -9.0 ;

 PICKRAN:
  NTRY++ ;

  /* xxx
  printf(" xxx ------------------------------- \n");
  printf(" xxx NTRY = %d (xmin,xmax=%.3f,%.3f) \n", NTRY, xmin, xmax );
  printf(" xxx x=%.3f  Prob= %.4le/%.4le = %.4le   (ran1=%f) \n",
	 x, P_SG, P_BBGF, Prob, ran1); 
  fflush(stdout);
  xxx */


  if ( NTRY > MXTRY ) {
    sprintf(c1err,"Could not find random from skewed Gaussian after %d tries", 
	    NTRY );
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }

  x = getRan_GaussAsym(SIGLO_BBGF, SIGHI_BBGF, 0.);
  if ( x < xmin ) { goto PICKRAN ; }
  if ( x > xmax ) { goto PICKRAN ; }

  P_BBGF = funVal_skewGauss(x, SIGLO_BBGF, SIGHI_BBGF, skewlo, skewhi );
  P_SG   = funVal_skewGauss(x, siglo,      sighi,      skewlo, skewhi );

  if ( P_BBGF <= 1.0E-9 ) {
    sprintf(c1err,"Invalid P_BBGF = %le for x=%.3f", P_BBGF, x);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }

  Prob = P_SG / P_BBGF ;
    
  if ( Prob < 0.0 || Prob > 1.0 ) {
    sprintf(c1err,"Invalid P_SG/P_BBGF = %.4le/%.4le = %.4f for x=%.3f", 
	    P_SG, P_BBGF, Prob, x);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }

  // apply weight for this x value

  ran1 = getRan_Flat1(2); // 2-> 2nd list of randoms
  if ( ran1 < Prob ) 
    { return x ; }
  else
    { goto PICKRAN ; }


} // end of getRan_skewGauss

double funVal_skewGauss(double x, double siglo,double sighi, 
			double skewlo, double skewhi ) {

  // March 2014
  // See function definition at top of skewGaussRan().
  // Note that function peak value (mode) must correspond to x=0.

  double sqx, sig, sqsig, arg, funval ;
  char fnam[] = "funVal_skewGauss";

  // ---------------  BEGIN ----------------

  if ( x < 0.0 ) 
    { sig = siglo + skewlo * fabs(x); }
  else
    { sig = sighi + skewhi * x; }

  if ( sig < 0.0 ) {
    sprintf(c1err, "sig = %f < 0 for x=%f", sig, x);
    sprintf(c2err, "sig(lo,hi)=%.3f,%.3f  skew(lo,hi)=%.3f,%.3f",
	    siglo, sighi, skewlo, skewhi);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }

  sqx    =   x * x ;
  sqsig  = sig * sig ;
  arg    = 0.5 * sqx/sqsig ;
  funval = exp(-arg);

  return funval ;

} // end of funVal_skewGauss


// ************************************
void init_random_seed(int ISEED, int NSTREAM) {

  // Create Jun 4 2020 by R.Kessler
  //  [moved init_simRandoms from snlc_sim.c to here, and re-named it]
  //
  // Init random seed(s) 
  // NSTREAM = 1 -> one random stream and regular init with srandom()
  // NSTREAM = 2 -> two independent streams, use srandom_r

  GENRAN_INFO.NSTREAM = NSTREAM ;
  int i ;
  int ISEED2 = ISEED * 7 + 137; // for 2nd stream, if requested
  int ISEED_LIST[MXSTREAM_RAN] = { ISEED, ISEED2 } ;
  //  char fnam[] = "init_random_seed" ;

  // ----------- BEGIN ----------------

  if ( NSTREAM == 1 ) 
    {   srandom(ISEED); }
  else {

#ifdef ONE_RANDOM_STREAM
    sprintf(c1err,"Invalid NSTREAM_RAN=%d because", NSTREAM);
    sprintf(c2err,"ONE_RANDOM_STREAM pre-proc flag is set in sntools.h");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
#else
    for(i=0; i < NSTREAM; i++ ) {
      memset( &GENRAN_INFO.ranStream[i], 0,  
	      sizeof(GENRAN_INFO.ranStream[i]) ) ;
      initstate_r(ISEED_LIST[i], GENRAN_INFO.stateBuf[i], BUFSIZE_RAN, 
		  &GENRAN_INFO.ranStream[i] ); 
      srandom_r( ISEED_LIST[i], &GENRAN_INFO.ranStream[i] ); 
    }
#endif
  }

  fill_RANLISTs(); 
  for ( i=1; i <= GENRAN_INFO.NLIST_RAN; i++ )  { 
    GENRAN_INFO.RANFIRST[i]    = getRan_Flat1(i); 
    GENRAN_INFO.NWRAP_MIN[i]   = 99999.0 ;
    GENRAN_INFO.NWRAP_MAX[i]   = 0.0; 
    GENRAN_INFO.NWRAP_SUM[i]   = 0.0; 
    GENRAN_INFO.NWRAP_SUMSQ[i] = 0.0; 
  }

  GENRAN_INFO.NCALL_fill_RANSTATs = 0;
  
  // ---------------- skewNormal stuff -------------------
  //
  // xxx  init_skewNormal(ISEED);  // one-time init, to set seed in python

  return ;

} // end init_random_seed


// **********************************************
void fill_RANLISTs(void) {

  // Dec 1, 2006 RSK
  // Load RANSTORE array with random numbers (uniform from 0-1)
  // from stream 0 using unix_getRan_Flat1(0)
  //
  // Jun 9 2018: use unix_getRan_Flat1() call.
  // Jun 4 2020: change function name from init_RANLIST -> fill_RANLISTs

  int ilist, istore, NLIST_RAN;
  char fnam[] = "fill_RANLISTs" ;

  // ---------------- BEGIN ----------------

  NLIST_RAN = 0 ;
  NLIST_RAN++ ;   // main generation
  NLIST_RAN++ ;   // genSmear
  NLIST_RAN++ ;   // spectrograph
  GENRAN_INFO.NLIST_RAN = NLIST_RAN ;

  if ( NLIST_RAN > MXLIST_RAN ) {
    sprintf(c1err,"NLIST_RAN=%d exceeds bound.", NLIST_RAN);
    sprintf(c2err,"Check MXLIST_RAN = %d", MXLIST_RAN);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }

  sumstat_RANLISTs(0);

  for (ilist = 1; ilist <= NLIST_RAN; ilist++ ) {
    // fill new list of randoms
    GENRAN_INFO.NSTORE_RAN[ilist] = 0 ;
    for ( istore=0; istore < MXSTORE_RAN; istore++ ) {
      GENRAN_INFO.RANSTORE[ilist][istore] = unix_getRan_Flat1(0);
    }
  }

  return ;

}  // end of fill_RANLISTs

// **********************************
void sumstat_RANLISTs(int FLAG) {

  // Created Jun 4 2020
  // called by fill_RANLISTs
  // FLAG = 0 -> increment stats
  // FLAG = 2 -> print final symmary stats

  int NLIST_RAN = GENRAN_INFO.NLIST_RAN ;
  int ilist, NCALL ;
  double XNWRAP, XN1, XN0 = (double)MXSTORE_RAN ;

  // --------- BEGIN ----------

  if ( FLAG == 0 ) {
    if ( GENRAN_INFO.NSTORE_RAN[1] == 0 ) { return; }   
    GENRAN_INFO.NCALL_fill_RANSTATs++ ;
    for (ilist = 1; ilist <= NLIST_RAN; ilist++ ) {      
      // increment stats for previous wrap-usage
      XN1 = GENRAN_INFO.NSTORE_RAN[ilist];
      GENRAN_INFO.NWRAP[ilist]       += (XN1/XN0) ;
      XNWRAP = GENRAN_INFO.NWRAP[ilist];     
      GENRAN_INFO.NWRAP_SUM[ilist]   += XNWRAP;
      GENRAN_INFO.NWRAP_SUMSQ[ilist] += (XNWRAP*XNWRAP);      
      GENRAN_INFO.NWRAP[ilist]        = 0.0 ;
    } // end ilist
  }
  else {
    // compute final AVG and RMS
    double SUM, SUMSQ ;
    for (ilist = 1; ilist <= NLIST_RAN; ilist++ ) { 
      SUM   = GENRAN_INFO.NWRAP_SUM[ilist] ;
      SUMSQ = GENRAN_INFO.NWRAP_SUMSQ[ilist] ;
      NCALL = GENRAN_INFO.NCALL_fill_RANSTATs ;
      GENRAN_INFO.NWRAP_AVG[ilist] = SUM/(double)NCALL ; 
      GENRAN_INFO.NWRAP_RMS[ilist] = STD_from_SUMS(NCALL, SUM, SUMSQ);
    }
  }

  return;

} // end sumstat_RANLISTs

// **********************************
double unix_getRan_Flat1(int istream) {
  // Created Jun 9 2018
  // Input istream is the random stream: 0 or 1
  // Return random between 0 and 1.
  //
  // Jul 30 2020: check pre-proc flag ONE_RANDOM_STREAM

  int NSTREAM = GENRAN_INFO.NSTREAM ;
  int JRAN ;
  //  char fnam[] = "unix_getRan_Flat1";
  // ------------ BEGIN ----------------
  if ( NSTREAM == 1 )  { 
    JRAN = random(); 
  }
  else {
#ifdef ONE_RANDOM_STREAM
    sprintf(c1err,"Cannot use 2nd random stream because");
    sprintf(c1err,"ONE_RANDOM_STREAM pre-proc flag is set in sntools.h");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
#else
    random_r(&GENRAN_INFO.ranStream[istream], &JRAN); 
#endif
  }

  double r8 = (double)JRAN / (double)RAND_MAX ;  // 0 < r8 < 1 
  return(r8);
}

double unix_getRan_Flat1__(int *istream) 
{ return( unix_getRan_Flat1(*istream) ); }

// ***********************************
double getRan_Gauss(int ilist) {
  // return Gaussian random number using randoms from "ilist",
  // which uses stream 0.
  double R,  V1, V2, FAC, G ;
  // --------------- BEGIN ----------------
 BEGIN:
  V1 = 2.0 * getRan_Flat1(ilist) - 1.0;
  V2 = 2.0 * getRan_Flat1(ilist) - 1.0;
  R  = V1*V1 + V2*V2 ;
  if ( R >= 1.0 ) { goto BEGIN ; }
  FAC = sqrt(-2.*log(R)/R) ;
  G = V2 * FAC ;

  return G ;
}  // end of getRan_Gauss


double unix_getRan_Gauss(int istream) {
  // Created Jun 4 2020
  // pick random Gaussian directly from unix_getRan_Flat1 using 
  // independent "istream" input.
  double R,  V1, V2, FAC, G ;
  int    NSTREAM = GENRAN_INFO.NSTREAM ;
  char fnam[] = "unix_getRan_Gauss" ;

  // --------------- BEGIN ----------------
 BEGIN:
  if ( istream >= NSTREAM ) {
    sprintf(c1err,"Invalid istream = %d (NSTREAM=%d)", istream, NSTREAM);
    sprintf(c2err,"Check call to init_random_seed." );
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }
  V1 = 2.0 * unix_getRan_Flat1(istream) - 1.0;
  V2 = 2.0 * unix_getRan_Flat1(istream) - 1.0;
  R  = V1*V1 + V2*V2 ;
  if ( R >= 1.0 ) { goto BEGIN ; }
  FAC = sqrt(-2.*log(R)/R) ;
  G = V2 * FAC ;
  return G ;
} // end unix_getRan_Gauss

double getRan_GaussClip(int ilist, double ranGmin, double ranGmax ) {
  // Created Aug 2016
  double ranG ;
 PICK_RANGAUSS:
  ranG = getRan_Gauss(ilist);
  if ( ranG < ranGmin || ranG > ranGmax ) { goto PICK_RANGAUSS; }
  return(ranG);

} // end getRan_GaussClip

// *********************************
double getRan_Flat1(int ilist) {

  // return random number between 0 and 1
  // Feb 2013: pass argument 'ilist' to pick random list.

  int  N ;
  double   x8;
  int  NLIST_RAN = GENRAN_INFO.NLIST_RAN ;
  char fnam[] = "getRan_Flat1" ;

  // ----------- BEGIN -------------

  if ( ilist < 1 || ilist > NLIST_RAN ) {
    sprintf(c1err,"Invalid ilist = %d", ilist);
    sprintf(c2err,"Valid ilist is 1 to %d", NLIST_RAN );
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }

  // check to wrap around with random list.
  if ( GENRAN_INFO.NSTORE_RAN[ilist] >= MXSTORE_RAN ) { 
    GENRAN_INFO.NSTORE_RAN[ilist] = 0;  
    GENRAN_INFO.NWRAP[ilist] += 1.0 ;
  }

  // use current random in list
  N  = GENRAN_INFO.NSTORE_RAN[ilist] ;
  x8 = GENRAN_INFO.RANSTORE[ilist][N] ;

  // increment for next usage.
  GENRAN_INFO.NSTORE_RAN[ilist]++;  

  return x8;

}  // end of getRan_Flat1


double getran_gauss__(int *ilist) { return getRan_Gauss(*ilist); }
double getran_flat1__(int *ilist) { return getRan_Flat1(*ilist); }


// ********************************************************
double interp_SINFUN(double VAL, double *VALREF, double *FUNREF,
		     char *ABORT_COMMENT) {

  // Created April 11, 2012
  // sin-function interpolation.
  // Interpolate function(val) where VALREF[0] <= val <= VALREF[1]
  // and FUNREF[0-1] are the function values at the edges.
  // Use sin function to interpolate so that derivative=0
  // at the edges.
  // Initial usage is to pass wavelength for 'val' for
  // interpolating functions of intrinsic SN variations.
  //

  double VAL_MEAN, VAL_DIF, FUN_MEAN, FUN_DIF, FUN, ARG, S ;
  double PI = TWOPI/2.0 ;
  char fnam[] = "interp_SINFUN" ;

  // ----------------- BEGIN ----------------

  if ( VAL < VALREF[0] || VAL > VALREF[1] ) {
    sprintf(c1err,"Invalid VAL=%f passed from '%s'", VAL, ABORT_COMMENT);
    sprintf(c2err,"VALREF = %f to %f", VALREF[0], VALREF[1]) ;
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
  }

  VAL_MEAN = ( VALREF[1] + VALREF[0] ) * 0.5 ;
  VAL_DIF  = ( VALREF[1] - VALREF[0] );
  FUN_MEAN = ( FUNREF[1] + FUNREF[0] ) * 0.5 ;
  FUN_DIF  = ( FUNREF[1] - FUNREF[0] );
  
  ARG = PI * (VAL - VAL_MEAN)/VAL_DIF ;
  S   = sin(ARG);
  FUN = FUN_MEAN + ( 0.5 * FUN_DIF * S ) ;

  return FUN ;

} // end interp_SINFUN


// **************************************************************
double interp_1DFUN(
		    int OPT         // (I) 1=linear, 2=quadratic interp
		    ,double val     // (I) interp at this point (e.g., lambda)
		    ,int NBIN       // (I) number of function bins  passed
		    ,double *VAL_LIST  // (I) list of grid values
		    ,double *FUN_LIST  // (I) list of function values
		    ,char *abort_comment // (I) comment in case of abort
		    ) {

  // Created April 2011 by R.Kessler
  // 1D interp-utility.
  // Interpolate FUN_LIST(VAL_LIST) at the point *val.
  // Note that the input function need NOT be specified
  // on a uniform grid.
  // 
  // NBIN=3   => do the old interp8   functionality
  // NBIN > 3 => do the old lamInterp functionality
  //
  // Dec 13 2019: return min val immediately if NBIN==1

  int  IBIN, ibin0, ibin2 ;
  double 
    val0, val1, frac
    ,fun0, fun1, fun
    ,dif0, dif1
    ,*ptrVAL, *ptrFUN
    ;

  char fnam[] = "interp_1DFUN" ;

  // ------------- BEGIN -----------------

  if ( NBIN==1 ) { return(VAL_LIST[0]) ; }

  // do binary search to quickly find which bin contains 'val'
  IBIN = quickBinSearch(val, NBIN,VAL_LIST, abort_comment, fnam );

  if ( IBIN < 0 || IBIN >= NBIN-1 ) {
    sprintf(c1err,"quickBinSearch returned invalid IBIN=%d (NBIN=%d)", 
	    IBIN, NBIN );
    sprintf(c1err,"Check '%s'", abort_comment);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
  }


  if ( OPT == OPT_INTERP_LINEAR ) {
    val0 = VAL_LIST[IBIN] ;
    val1 = VAL_LIST[IBIN + 1] ;
    fun0 = FUN_LIST[IBIN ] ;
    fun1 = FUN_LIST[IBIN + 1] ;
    frac = (val - val0)/(val1-val0) ;
    fun  = fun0 + frac*(fun1-fun0);
    return fun ;
  }
  else if ( NBIN < 3 ) {
    sprintf(c1err,"Cannot do quadratic interp with %d bins.", NBIN);
    sprintf(c1err,"Check '%s'", abort_comment);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
  }
  else if ( OPT == OPT_INTERP_QUADRATIC ) {
    // quadratic interp
    dif0   = val - VAL_LIST[IBIN];
    dif1   = VAL_LIST[IBIN+1] - val;
    
    if ( dif0 <= dif1 && IBIN > 0 )  
      { ibin0 = IBIN - 1; }
    else 
      { ibin0 = IBIN ; }

    // if there are only three bins, then there is no choice
    // for which bins to use.
    if ( NBIN == 3 ) { ibin0 = 0; } 

    // make sure that all three bins are defined
    ibin2 = ibin0+2;
    if ( ibin0 < 0 || ibin2 > NBIN-1 ) {
      sprintf(c1err,"Invalid quadInterp bins: %d to %d", ibin0, ibin2);
      sprintf(c2err,"Must be within defined bins 0 to %d (val=%f)", 
	      NBIN-1, val );
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
    }

    ptrVAL = &VAL_LIST[ibin0];
    ptrFUN = &FUN_LIST[ibin0];
    fun = quadInterp ( val, ptrVAL, ptrFUN, abort_comment);
    return fun;

  }
  else { 
    sprintf(c1err,"Invalid OPT=%d for '%s'", OPT, abort_comment);
    sprintf(c2err,"%s", "=> Cannot interpolate.") ;
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
    return(-999.);
  }

  return(-999.);

} // end of interp_1DFUN


// **************************************************************
// mangle interp function for fortran.
double interp_1dfun__(int *OPT, double *val, int *NBIN
		    ,double *VAL_LIST, double *FUN_LIST
		    ,char *abort_comment ) {
  return interp_1DFUN(*OPT, *val, *NBIN, VAL_LIST, FUN_LIST, abort_comment);
}

// **************************************************************
double quadInterp ( double VAL, double VAL_LIST[3], double FUN_LIST[3],
		    char *abort_comment ) {
 
/***

  Created April 2011 by R.Kessler, 

  Do quadratic interp using the 3 function values.
  It is recommended that
       a_lam[0] <= lambda  <= a_lam[2]

  or you might get pathological solutions
  
  We solve 

     FUN_LIST[0] = A + B ( VAL_LIST[0] - LBAR )^2
     FUN_LIST[1] = A + B ( VAL_LIST[1] - LBAR )^2
     FUN_LIST[2] = A + B ( VAL_LIST[2] - LBAR )^2

 for A, B and LBAR,
 and then convert to

       quadInterp = C0 + C1*lambda + C2*(lambda**2)

 to avoid divide-by-zero when the 2nd order C2=0

 May 5, 2011:
   no need evaluate C[3]. For a little extra speed,
   compute   FUN = A + B(VAL-LBAR)^2

 Dec 30 2013: fix check on pure linear relation by allowing
              slope of E-12

 ****/

   double 
     A, B, LBAR   // defines quadratic function 
     , v0, v1, v2   // three values of input VAL_LIST
     , f0, f1, f2   // three values of input function 
     , sqv0, sqv1, sqv2
     , dprod, fprod  // internal
     , sqdval10, sqdval21, sqdval02
     , dval10,   dval21,   dval02
     , top, dval, dum
     , slope
     , dif
     , fun            // fun(lambda) => return value 
     , C[3]
        ;


   int LDMP;

   /* ------------------------ BEGIN -------------------- */

   f0 = FUN_LIST[0];
   f1 = FUN_LIST[1];
   f2 = FUN_LIST[2];

   v0 = VAL_LIST[0];
   v1 = VAL_LIST[1];
   v2 = VAL_LIST[2];

   // check trivial case of flat function
   if ( f0 == f1 && f1 == f2 ) {  fun = f1; return fun ; }

   // check for pure linear relation 
   if ( f1 != f0 ) {
     dum = (f2-f1)/(f1-f0) ;
     if ( fabs(dum-1.0) < 1.0E-12 ) {  // f2-f1 \simeq f1 - f0
       dval  = v1 - v0 ;
       slope = (f1-f0) / dval ;
       dval  = VAL - v0 ; 
       fun   = f0 + slope * dval ;       
       return fun;     
     }
   }

   // if we get here, do quadratic interpolation

   sqv0 = v0 * v0 ;
   sqv1 = v1 * v1 ;
   sqv2 = v2 * v2 ;

   sqdval10 = sqv1 - sqv0 ;
   sqdval21 = sqv2 - sqv1 ;
   sqdval02 = sqv0 - sqv2 ;

   dval10   = v1 - v0 ; 
   dval21   = v2 - v1 ; 
   dval02   = v0 - v2 ; 
   dprod = dval21 * dval10 * dval02;


   fprod = f0*dval21 + f1*dval02 + f2*dval10;

   if ( dprod == 0.0 ) 
      B = 0;
   else
      B = -fprod / dprod;


   top = f0 * sqdval21 + f1*sqdval02 + f2*sqdval10;
   if ( fprod == 0.0 )
      LBAR = 0.0 ;
   else
      LBAR = 0.5 * top / fprod;
  
   dval = v0 - LBAR;
   A = f0 - B*dval*dval;

   // compute function value

   dif  = VAL - LBAR ;
   fun  = A + B * (dif*dif) ; 

   /*
   C[0] = A + B * LBAR * LBAR;
   C[1] = top / dprod;
   C[2] = B;
   fun  = C[0] + C[1]*VAL + C[2]*(VAL*VAL) ;
   */

   LDMP = 0 ; // ( VAL == 4040.0 ) ; 
   if ( LDMP ) {
     printf(" xxxx -------- NEW interp_1DFUN DUMP ------------------ \n") ;
     printf(" xxxx v0,v1,v2 = %f %f %f \n", v0, v1, v2 );
     printf(" xxxx f0,f1,f2 = %f %f %f \n", f0, f1, f2 );
     printf(" xxxx quadInterp = %f  at val=%f \n", fun, VAL );
     printf(" xxxx C0, C1, C2 = %f %f %f \n", 
	    C[0], C[1], C[2] );
     printf(" xxx A=%le  B=%le  LBAR=%f \n", A, B, LBAR);
     //     debugexit("quad interp");
   }

   return fun ;

} // end of quadInterp


// ===================================================
int quickBinSearch(double VAL, int NBIN, double *VAL_LIST,
		   char *abort_comment, char *callFun) {

  // April 2011.
  // Return integer bin [0 < IBIN < NBIN-1] such that 
  // VAL_LIST[IBIN] contains VAL.
  // Use binary search to quickly find IBIN when NBIN is very large.
  //
  // Dec 13 2019: return(0) immediately if NBIN=1
  // Oct 22 2025: pass fnam for error message

  int  NITER, ibin_min, ibin_max, ibin, ibin1, ibin2, ISTEP ;
  double    MINVAL, MAXVAL, VAL1, VAL2 ;

  static char fnam_local[] = "quickBinSearch";
  char fnam[200] ;  
  // Apr 2026: fnam is built only when needed (error paths) for speed.

  // ------------- BEGIN --------------

  MINVAL = VAL_LIST[0] ;
  MAXVAL = VAL_LIST[NBIN-1];

  if ( VAL < MINVAL || VAL > MAXVAL )  {
    concat_callfun_plus_fnam(callFun, fnam_local, fnam);
    sprintf(c1err,"VAL = %le outside '%s' range",  
	    VAL, abort_comment );
    sprintf(c2err,"defined for %le < VAL < %le", 
	    MINVAL, MAXVAL );
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
  }

  NITER    = 0;  // for efficiency testing only
  ibin_min = 0; 
  ibin_max = NBIN-1 ;
  
  if ( NBIN ==  1 ) { return(0); } 

 NEXTSTEP:

  ISTEP    = (ibin_max-ibin_min)/2 ;  // start with just two lambda bins

  // if we are down to fewer than 6 bins to check,
  // skip binary search and just do brute force search
  // one bin at a time.
  if ( ISTEP < 6 ) { ISTEP = 1; }

  /*
  printf("\t xxxx ibin = %3d to %3d  STEPS of %d \n", 
	 ibin_min, ibin_max, ISTEP);
  */

  for ( ibin=ibin_min; ibin <= ibin_max; ibin+=ISTEP ) {

    if ( ibin >= NBIN - 1 ) { continue ; }

    ibin1 = ibin ;
    ibin2 = ibin + ISTEP;
    if ( ibin2 >= NBIN-1 ) { ibin2 = NBIN-1 ; }

    VAL1 = VAL_LIST[ibin1] ;
    VAL2 = VAL_LIST[ibin2] ;
    NITER++ ;

    // abort if NITER gets larger than NBIN
    if ( NITER > NBIN ) {
      concat_callfun_plus_fnam(callFun, fnam_local, fnam);
      print_preAbort_banner(fnam);
      printf("\t ibin1=%d     ibin2=%d  (ISTEP=%d) \n", 
	     ibin1,  ibin2, ISTEP );
      printf("\t VAL1/VAL2 =%6.0f/%6.0f A\n", VAL1,  VAL2);
      printf("\t MINVAL/MAXVAL(entire grid) = %6.0f/%6.0f \n", MINVAL, MAXVAL);

      sprintf(c1err,"Could not find '%s' bin after NITER=%d (NBIN=%d)", 
	      abort_comment, NITER, NBIN);
      sprintf(c2err,"Something is wrong here.");
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
    }

    // just do linear interpolation when we find the right bin
    if ( VAL >= VAL1 && VAL <= VAL2 ) {
      if ( ISTEP == 1 ) 
	{ return ibin1 ; }
      else {
	ibin_min = ibin1 ;
	ibin_max = ibin2 ;
	goto NEXTSTEP ;
      }
    
    }  // VAL if-block
  }  // ibin loop

  
  // if we get here, then something is really wrong.
  concat_callfun_plus_fnam(callFun, fnam_local, fnam);
  print_preAbort_banner(fnam);
  printf("\t MINVAL=%f  MAXVAL=%f  NBIN=%d\n", MINVAL, MAXVAL, NBIN);
  sprintf(c1err,"Something is REALLY messed up:");
  sprintf(c2err,"Could not find '%s' bin for VAL=%le", abort_comment, VAL );
  errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
  return(-9) ;

} // end of quickBinSearch


// ************************************************
double polyEval(int N, double *coef, double x) {
  // evaluate polynomial function sum_1^N coef[i] * x^i
  // and avoid using the slow pow function.
  // Note that poly order is N-1, not N. N is total number of terms.
  double F=0.0, xpow=1.0 ;
  int i;
  for(i=0; i<N; i++ ) { F += coef[i] * xpow ;  xpow *= x ; }
  return F ;
} // end of polyEval


// ====================================================
int rd_sedFlux(
	     char *sedFile         // (I) name of SED file to read
	     ,char *sedcomment     // (I) comment to print in front of SED
	     ,double DAYrange[2]   // (I) rest-frame range (days) to accept
	     ,double LAMrange[2]   // (I) lambda-range to accept (A)
	     ,int    MXDAY         // (I) bound on *DAY_LIST
	     ,int    MXLAM         // (I) bound on *LAM_LIST
	     ,int    OPTMASK       // (I) see OPTMASK bits below
	     ,int    *NDAY         // (O) # of epochs within Trange
	     ,double *DAY_LIST     // (O) list of epochs (days)
	     ,double *DAY_STEP     // (O) day-step
	     ,int    *NLAM         // (O) # of lambda bins within LAMrange
	     ,double *LAM_LIST     // (O) list of lambdas
	     ,double *LAM_STEP     // (O) lambda-step
	     ,double *FLUX_LIST    // (O) flux list
	     ,double *FLUXERR_LIST // (O) flux error list
	     ,int    *nflux_nan    // (O) number of nan fluxes
	    ) {

  /***************
   Created Apr 8, 2009 by R.Kessler
   General function to read SED flux with format

      DAY-0   WAVELENGTH-0   FLUX-0
      DAY-0   WAVELENGTH-1   FLUX-1
      DAY-0   WAVELENGTH-2   FLUX-2
      etc ...
 
   Binning in DAY and WAVELENGTH must be uniform, 
   although there is no explicit check here.

   OPTMASK += 1 --> read FLUXERR (4th column of SEDFILE)
   OPTMASK += 2 --> allow non-uniform DAY bins 
   OPTMASK += 1024 --> do NOT abort on NLAM_PER_DAY (temporary)

   The return-arg lengths are
     - DAY_LIST has length NDAY
     - LAM_LIST has length NLAM and 
     - FLUX_LIST has length NDAY * NLAM

    To extract
    for ( jflux=0; jflux < NDAY * NLAM ; jflux++ ) 
       iep  = jflux/NLAM
       ilam = jflux - NLAM * iep

       Flux   = *(FLUX_LIST+jflux);
       epoch  = *(DAY_LIST+iep);
       lambda = *(LAM_LIST+ilam);


     HISTORY

  Jan 19 2017: if just one bin, return DAY_STEP=0 or LAM_STEP=0.
               Fix divide-by-zero bug.

  Aug 7 2017: little refactoring and abort if DAYSTEP changes.
  Aug 11 2017: 
     + use splitString2 to simplify reading & parsing
     + read 80 chars per line instead of 180 ... hopefully faster
     + pass OPTMASK arg instead of IERRFLAG. See mask def above
  
  Dec 29 2017: use open_TEXTgz() to read gzipped file.

  May 29 2018: 
   + prepare to suppress DAYs in which FLUX=0 at all wavelenghts.
     See NONZEROFLUX counter. Not implemented

  Jan 4 2019:
   +  move error checking earlier, right after loop.
   + add error check for NDAY=NLAM=0 (maybe catch tabs)
        
  Feb 4 2020:
    + read 120 chars per line instead of 80 (and define MXCHAR_RDFLUX)
    + abort if line length is too long (to avoid corruption)
    + abort if fewer than 3 words are read

  Nov 13 2023: increment NLAM_PER_DAY, and set abort trap if any
               NLAM differs for a pareticular day.

  Dec 5 2023: return nflux_nan.

  Sep 16 2024: pass OPTMASK_NOFILE=2 to try opening file twice in case of disk glith
  **********/

  FILE *fpsed;
  char txterr[20], line[200], lastLine[200] ;
  char *ptrStringVal[MXWORDLINE_FLUX], StringVal[MXWORDLINE_FLUX][40];
  char space[] = " ";

  double day, lam, day_last, lam_last, lam_expect, flux, fluxerr, XN ;
  double daystep_last, daystep, daystep_dif ;
  double lamstep_last, lamstep, lamstep_dif ;
  int iep, ilam, iflux, ival, LAMFILLED, OKBOUND_LAM, OKBOUND_DAY, NBIN ;
  int  NRDLINE, NRDWORD, GZIPFLAG, FIRST_NONZEROFLUX, NONZEROFLUX, LEN ;
  bool OPT_READ_FLUXERR, OPT_FIX_DAYSTEP;

  int *NLAM_PER_DAY = (int*)malloc ( MXDAY * sizeof(int) );
  bool OPT_ABORT_NLAM_PER_DAY;

  // define tolerances for binning uniformity (Aug 2017)
  double DAYSTEP_TOL = 0.5E-3; // tolerance on DAYSTEP uniformity
  double LAMSTEP_TOL = 0.01;   // tolerance on LAMSTEP uniformity
 
  char fnam[]  = "rd_sedFlux" ;  (void)fnam;

  // ------------- BEGIN -------------

  // init return args
  *NDAY = *NLAM = *nflux_nan = 0 ;

  // set flags that *NDAY and *NLAM are within bounds
  OKBOUND_DAY = OKBOUND_LAM = 1; 

  // open SED file.

  int OPTMASK_NOFILE = 2; 
  fpsed = open_TEXTgz(sedFile, "rt", OPTMASK_NOFILE, &GZIPFLAG, fnam );
  if ( !fpsed  ) {
    sprintf(c1err,"Cannot open SED file (GZIPFLAG=%d): ", GZIPFLAG );
    sprintf(c2err,"  '%s' ", sedFile);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }

  // check OPTMASK args
  OPT_READ_FLUXERR = false ;      // default: ignore fluxerr column
  OPT_FIX_DAYSTEP  = true;     // default => require fixed bin size
  OPT_ABORT_NLAM_PER_DAY = true;

  if ( (OPTMASK & 1) > 0 ) { OPT_READ_FLUXERR = true ; }
  if ( (OPTMASK & 2) > 0 ) { OPT_FIX_DAYSTEP  = false ; }
  if ( (OPTMASK & 1024)>0) { OPT_ABORT_NLAM_PER_DAY = false; }

  if ( OPT_READ_FLUXERR  ) 
    { sprintf(txterr, "and errors"); }
  else
    { txterr[0]=0; }

  printf("  Read  %s  SED %s from : \n    %s \n", 
	 sedcomment, txterr, sedFile );

  fflush(stdout);

  iflux = iep = ilam = 0 ;

  LAMFILLED = NRDLINE = NONZEROFLUX = FIRST_NONZEROFLUX = 0;
  daystep_last = daystep=-9.0;  day_last = -999999. ;
  lamstep_last = lamstep=-9.0;  lam_last = -999999. ;

  NLAM_PER_DAY[iep] = 0 ;

  for(ival=0; ival < MXWORDLINE_FLUX; ival++ ) 
    { ptrStringVal[ival] = StringVal[ival];   }

  line[0] = lastLine[0] = 0 ;

  while ( fgets (line, MXCHARLINE_FLUX+10, fpsed ) != NULL  ) {
    
    LEN = strlen(line);
    if ( LEN > MXCHARLINE_FLUX ) {
      print_preAbort_banner(fnam);
      printf("   sedFile: %s \n", sedFile);
      printf("   current  line: '%s' \n", line);
      sprintf(c1err,"Line length=%d exceeds bound of %d",
	      LEN, MXCHARLINE_FLUX );
      sprintf(c2err,"Either increase MXCHARLINE_FLUX, or reduce line len");
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err ) ;
    }

    NRDLINE++ ;   

    // skip blank lines
    if ( strlen(line) <= 2 ) { continue ; }
    if ( commentchar(line) ) { continue ; }

    //    splitString2(line, space, MXWORD_RDFLUX,  // input line is destroyed
    //		 &NRDWORD, ptrStringVal ) ;  // returned

    splitString(line, space, fnam, MXWORDLINE_FLUX, 
		&NRDWORD, ptrStringVal ) ;  // returned
   
    if ( NRDWORD < 3 ) {
      print_preAbort_banner(fnam);
      printf("   sedFile: %s \n", sedFile);
      printf("   previous line: '%s' \n", lastLine);
      printf("   current  line: '%s' \n", line);
      sprintf(c1err,"NRDWORD = %d, but expected at least 3", NRDWORD);
      sprintf(c2err,"Check dumped lines from file above.");
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err ) ;
    }

    sscanf(StringVal[0], "%le" , &day  ) ;
    sscanf(StringVal[1], "%le" , &lam  ) ;
    sscanf(StringVal[2], "%le" , &flux ) ;

    // protect against nan and increment number of nans
    if ( isnan(flux) ) { flux = 0.0;  (*nflux_nan)++ ; }

    sprintf(lastLine, "%s", line);

    if ( OPT_READ_FLUXERR ) { 
      if ( NRDWORD < 4 ) {
	printf("   sedFile: %s \n", sedFile);
	printf("   previous line: '%s' \n", lastLine);
	printf("   current  line: '%s' \n", line);
	sprintf(c1err,"NRDWORD = %d, but expected at least 4", NRDWORD);
	sprintf(c2err,"to read FLUXERR from 4th coloumn.");
	errmsg(SEV_FATAL, 0, fnam, c1err, c2err ) ;
      }
      sscanf(StringVal[3], "%le" , &fluxerr ) ;  
    }

    if ( day < DAYrange[0] ) { continue ; }
    if ( day > DAYrange[1] ) { continue ; }

    if ( lam < LAMrange[0] ) { continue ; }
    if ( lam > LAMrange[1] ) { continue ; }

    if ( day > day_last ) {
      if ( iep >= MXDAY ) 
	{ OKBOUND_DAY = 0 ; }
      else
	{ DAY_LIST[iep] = day; }
      
      // check that each DAYSTEP is the same (Aug 2017)
      if ( iep>0 && OKBOUND_DAY && OPT_FIX_DAYSTEP ) {
	daystep      = DAY_LIST[iep] - DAY_LIST[iep-1] ;
	daystep_dif  = fabs(daystep - daystep_last);
	if ( iep>1 && daystep_dif > DAYSTEP_TOL ) {
	  sprintf(c1err,"daystep[iep=%d] = (%.4f) - (%.4f) = %le",
		  iep, DAY_LIST[iep], DAY_LIST[iep-1], daystep);
	  sprintf(c2err,"daystep_last   = (%.4f) - (%.4f) = %le",
		  DAY_LIST[iep-1], DAY_LIST[iep-2], daystep_last);
	  errmsg(SEV_FATAL, 0, fnam, c1err, c2err ) ;
	}
	daystep_last = daystep ;
      }

      iep++ ; *NDAY = iep ;  NONZEROFLUX = 0 ; 
      NLAM_PER_DAY[iep] = 0  ;

    /* xxx not now
      // do NOT increment this day if all fluxes are zero.
      // Once a valid flux is found, alway store fluxes, 
      // even if non-zero. Thus only UV region is suppressed if zero.
      if ( NONZEROFLUX || FIRST_NONZEROFLUX ) 
	{ iep++ ; *NDAY = iep ;  NONZEROFLUX = 0 ; }
      else
	{ iflux -= *NLAM; }
    */

    }
    else if ( day < day_last ) {
      sprintf(c1err,"day_last = %f   but day=%f ", day_last, day );
      sprintf(c2err,"New day must increment." ) ;
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err ) ;
    }

    if ( lam < lam_last )  { ilam = 0; LAMFILLED = 1; }
 
    if ( LAMFILLED == 0 ) {

      // increment NLAM and LAM_LIST on first epoch
      if ( ilam >= MXLAM ) 
	{ OKBOUND_LAM = 0 ; }
      else
	{ LAM_LIST[ilam] = lam; }

      *NLAM = ilam+1 ;

      // check that each LAMSTEP is the same (Aug 2017)
      if ( ilam>0 && OKBOUND_LAM ) {
	lamstep      = LAM_LIST[ilam] - LAM_LIST[ilam-1] ;
	lamstep_dif  = fabs(lamstep - lamstep_last);
	if ( ilam>1 && lamstep_dif > LAMSTEP_TOL ) {
	  sprintf(c1err,"lamstep[ilam=%d] = (%.4f) - (%.4f) = %le",
		  ilam, LAM_LIST[ilam], LAM_LIST[ilam-1], lamstep);
	  sprintf(c2err,"lamstep_last   = (%.4f) - (%.4f) = %le",
		  LAM_LIST[ilam-1], LAM_LIST[ilam-2], lamstep_last);
	  //	  errmsg(SEV_FATAL, 0, fnam, c1err, c2err ) ;
	  errmsg(SEV_WARN, 0, fnam, c1err, c2err ) ;
	}
	lamstep_last = lamstep ;
      }

    } else {

      // make sure that lambdas repeat exactly
      lam_expect = LAM_LIST[ilam] ;
      if ( lam != lam_expect && OKBOUND_LAM ) {
	print_preAbort_banner(fnam);
	printf("\t DAYrange = %7.2f to %7.2f  (NBIN=%d) \n", 
	       DAYrange[0], DAYrange[1], *NDAY  );
	printf("\t LAMrange = %7.1f to %7.1f  (NBIN=%d) \n", 
	       LAMrange[0], LAMrange[1], *NLAM );
	printf("\t iep=%d  ilam=%d \n", iep, ilam);

	sprintf(c1err,"Found LAM=%6.1f at day = %f ", lam, day);
	sprintf(c2err,"But expected LAM=%7.2f (ilam=%d)", lam_expect, ilam );
	errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
      }
    }

    ilam++ ; 


    // load flux after OKBOUND arrays are set
    if( OKBOUND_DAY && OKBOUND_LAM )  { 
      FLUX_LIST[iflux] = flux ;  
      if ( flux > 1.0E-12 ) { NONZEROFLUX++ ; FIRST_NONZEROFLUX = 1 ;}
      if ( OPT_READ_FLUXERR ) { FLUXERR_LIST[iflux] = fluxerr ;  }
      iflux++ ;  
    }

    NLAM_PER_DAY[iep-1]++ ;
    day_last = day;
    lam_last = lam;

  }  // end of read-while loop


  // - - - - - - - - - 
  // error checking

  if ( *nflux_nan > 0 ) 
    { printf("\n   >>>>>> WARNING: %s SED contains %d flux=nan values <<<<<<<\n\n", 
	     sedcomment, *nflux_nan); 
    }

  if ( OKBOUND_DAY == 0 ) {
    sprintf(c1err,"NDAY=%d exceeds bound of MXDAY=%d", *NDAY, MXDAY );
    sprintf(c2err,"%s", "Increase EPOCH  binsize or increase MXDAY");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }

  if ( OKBOUND_LAM == 0 ) {
    sprintf(c1err,"NLAM=%d exceeds bound of MXLAM=%d", *NLAM, MXLAM );
    sprintf(c2err,"%s", "Increase LAMBDA  binsize or increase MXLAM");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }

  // more error checking related to tabs in SED file:
  if ( *NDAY == 0 || *NLAM == 0 ) {
    sprintf(c1err, "Invalid NDAY=%d and NLAM=%d", *NDAY, *NLAM);
    sprintf(c2err, "Check sed file for tabs; DAYrange=%.1f to %.1f",
	    DAYrange[0], DAYrange[1] );
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }

  // - - - - - -
  // check that all NLAM_PER_DAY are the same (Nov 2023)
  int NLAM_REF = NLAM_PER_DAY[0];
  int NLAM_TEST, NERR=0;
  for ( iep=1; iep < *NDAY; iep++ ) {
    NLAM_TEST = NLAM_PER_DAY[iep];
    if ( NLAM_TEST != NLAM_REF ) {
      printf(" ERROR: NLAM=%d at DAY=%.2f but NLAM=%d at DAY=%.2f \n",
	     NLAM_REF,  DAY_LIST[0], 
	     NLAM_TEST, DAY_LIST[iep] ); fflush(stdout);
      NERR++ ;
    }
  }
  if ( NERR > 0 && OPT_ABORT_NLAM_PER_DAY ) {
    sprintf(c1err, "%d phases have invalid NLAM", NERR);
    sprintf(c2err, "Wavelength grid must be the same for each day.");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }

  // - - - - - - - - - 
  NBIN = *NDAY;
  if ( NBIN > 1 ) {
    XN   = (double)(NBIN-1);
    *DAY_STEP = ( DAY_LIST[NBIN-1] - DAY_LIST[0] ) / XN ;
  }
  else 
    { *DAY_STEP = 0.0 ; }


  NBIN = *NLAM ;
  if ( NBIN > 1 ) {
    XN   = (double)(NBIN-1);
    *LAM_STEP = ( LAM_LIST[NBIN-1] - LAM_LIST[0] ) / XN ;
  }
  else
    { *LAM_STEP = 0.0 ; }

  free(NLAM_PER_DAY);

  if ( GZIPFLAG==0 ) 
    { fclose(fpsed); } // normal file stream
  else
    { pclose(fpsed); } // for gzip file


  return SUCCESS ;

} // end of rd_sedFlux


// ****************************************************
float effective_aperture ( float PSF_sigma, int VBOSE ) {

  // Returns effective aperture to determine background
  // for PSF defined as Gaussian with sigma = PSF_sigma
  // in pixels.
  // Aperture area = 1 / sum PSF^2
  // PSF = exp(-R^2/2*sigma^2)

  int NPIX, ix, iy ;
  double 
    x, y
    ,arg
    ,PSF, SQPSF
    ,SQR, SQSIG
    ,SUM_PSF, SUM_SQPSF
    ,area
    ,factor
    ;

  // -------------- BEGIN -------------



  // get number of pixels to sum
  NPIX = (int)(20.0 * PSF_sigma) ;
 
  SQSIG = (double)(PSF_sigma * PSF_sigma);

  SUM_PSF       = 0.0 ;
  SUM_SQPSF     = 0.0 ;

  for ( ix = -NPIX; ix <= NPIX; ix++ ) {
    x = (double)ix ;
    for ( iy= -NPIX; iy <= NPIX; iy++ ) {
      y          = (double)iy ;
      SQR        = x*x + y*y ;
      arg        = -0.5 * SQR / SQSIG;
      PSF        = exp(arg) ;
      SQPSF      = PSF * PSF ;
      SUM_PSF   += PSF ;
      SUM_SQPSF += SQPSF ;
    }
  }

  area = SUM_PSF * SUM_PSF / SUM_SQPSF ;

  if ( VBOSE == 1 ) {
    factor = area / (SQSIG * 3.14159265);
    printf(" APERTURE(PSF_sigma=%6.3f) = %10.2f = %8.3f * PI * PSFSIG^2 \n",
	   PSF_sigma, area, factor );
  }

  return area ;

} // end of effective_aperture



// ***************************************************
void clr_VERSION ( char *version, int prompt ) {

  /*****************
   remove files from 

      $SNDATA_ROOT/photometry/version*
      $SNDATA_ROOT/lcmerge/version*
      $SNDATA_ROOT/SIM/version*

     if prompt = 1 then prompt user first before removing.

   Aug 16, 2007: double char-string memory from 100 to 200.

   Oct 7, 2007: include new _SIM path as well.

   Nov 12, 2007: replace VERSION.LIST with VERSION.* to remove
                 .README file as well as .LIST file

  May 29, 2008: remove entire SIM/VERSION directory to avoid
                'arglist too long' for rm * command.

 Sep 30, 2010: replace gets() with scanf() => no more compile warnings !

 Jan 11 2017: remove user-query to remove old version; just do it.

  ***/

  char fnam[] = "clr_VERSION" ;   (void)fnam;
  char cmd[5*MXPATHLEN];
  char listFile[2*MXPATHLEN];
  char vprefix[2*MXPATHLEN];
  int  RMFILE_PHOTOMETRY, RMFILE_LCMERGE, RMFILE_SIM, DO_RMFILE, isys ;
  FILE *fp;

  // ----------- BEGIN ------------

  print_banner(fnam);

  // check if this version exists by checking listFile

  DO_RMFILE = 0;  // init remove flag to false
  RMFILE_PHOTOMETRY = 0 ;
  RMFILE_LCMERGE = 0 ;
  RMFILE_SIM     = 0;

  sprintf(listFile, "%s/%s.LIST", PATH_SNDATA_LCMERGE, version);
  if ( (fp = fopen(listFile, "rt"))==NULL ) 
    printf("\t LCMERGE Version %s does not exist. \n", version );
  else { 
    printf("\t LCMERGE Version %s exists. \n", version );
    RMFILE_LCMERGE = 1;  DO_RMFILE = 1 ; fclose(fp); 
  }


  sprintf(listFile, "%s/%s.LIST", PATH_SNDATA_SIM, version);
  if ( (fp = fopen(listFile, "rt"))==NULL ) 
    printf("\t SIM Version %s does not exist. \n", version );
  else {
    printf("\t SIM Version %s exists. \n", version );
    RMFILE_SIM = 1;  DO_RMFILE = 1 ; fclose(fp); 
  }


  sprintf(listFile, "%s/%s.LIST", PATH_SNDATA_PHOTOMETRY, version);
  if ( (fp = fopen(listFile, "rt"))==NULL ) 
    printf("\t PHOTOMETRY Version %s does not exist. \n", version );
  else {
    printf("\t PHOTOMETRY Version %s exists. \n", version );
    RMFILE_PHOTOMETRY = 1; DO_RMFILE = 1 ; fclose(fp); 
  }



  if ( DO_RMFILE == 0 ) return ;


  if ( DO_RMFILE == 1 ) {

    printf("\t Removing version %s files ... ", version );

    // make sure to remove ONLY "version" files and not
    // "version*" files in case different versions have
    // similar names.
    // This means that the .LIST and _XXX files are removed separately.

    if ( RMFILE_PHOTOMETRY == 1 ) {
      sprintf(vprefix,"%s/%s", PATH_SNDATA_PHOTOMETRY, version );
      sprintf(cmd,"rm %s.*  %s_*", vprefix, vprefix );
      fflush(stdout);  isys = system ( cmd );
    }

    if ( RMFILE_LCMERGE == 1 ) {
      sprintf(vprefix,"%s/%s", PATH_SNDATA_LCMERGE, version );
      sprintf(cmd,"rm %s.*  %s_*", vprefix, vprefix );
      fflush(stdout);    
      isys = system ( cmd );
    }

    if ( RMFILE_SIM == 1 ) {
      sprintf(cmd,"rm -rf  %s/ ", PATH_SNDATA_SIM );
      printf("\n execute command: %s \n", cmd);
      fflush(stdout);    
      isys = system ( cmd );
    }
    
    printf(" Done. \n" );
  }

  (void)isys;

  return;
}  // end of clr_VERSION


// ***************************************************
int  init_VERSION ( char *version ) {

  // init VERSION_INFO structure

  // -------------- BEGIN ----------------

  sprintf(VERSION_INFO.NAME, "%s" , version );

  VERSION_INFO.N_SNLC     = 0;
  VERSION_INFO.N_SNFILE   = 0;
  VERSION_INFO.NEPOCH_TOT = 0;

  return SUCCESS ;

}  // end of init_VERSION



// ********************************************
void ld_null (float *ptr, float value) {
  // load *ptr with "value" if *ptr = NULLFLOAT ;
  // If *ptr is not null, then leave it with current value.
  if ( *ptr == NULLFLOAT ) *ptr = value ;
}

int ISMODEL_SNIa(int MODEL_INDEX) {

  // Created Apr 2024
  // Return 1 if MODEL_INDEX is SNIa;   else return 0.
  int flag = 0;
  if ( MODEL_INDEX == MODEL_SALT2   ) { flag = 1; }
  if ( MODEL_INDEX == MODEL_SALT3   ) { flag = 1; }
  if ( MODEL_INDEX == MODEL_BAYESN  ) { flag = 1; }
  if ( MODEL_INDEX == MODEL_SNEMO   ) { flag = 1; }
  if ( MODEL_INDEX == MODEL_MLCS2k2 ) { flag = 1; }
  if ( MODEL_INDEX == MODEL_SNOOPY  ) { flag = 1; }  
  return flag;
} 
int ismodel_snia__(int *MODEL_INDEX)
{ return ISMODEL_SNIa(*MODEL_INDEX); }

// ********************************************
int  init_SNPATH(void) {

  // Feb 19 2015: 
  //   checkg getenv() == NULL rather than if it returns "(null)".
  //   Set SURVEYNAME to "" instead of SDSS.
  //
  // Jan 31 2020: init PATH_USER_INPUT = ""

  char fnam[] = "init_SNPATH" ;  (void)fnam;

  // ------------ BEGIN ----------


  if ( getenv("SNDATA_ROOT") == NULL ) {
    sprintf(c1err,"Environment variable SNDATA_ROOT not defined.");
    sprintf(c2err,"See SNANA installation instructions.");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }

  sprintf( PATH_SNDATA_ROOT, "%s", getenv("SNDATA_ROOT") );
  printf (" SNDATA_ROOT = %s \n", PATH_SNDATA_ROOT);


  // ENV is defined, but now check that the directory is really there.
  // Abort if $SNDATA_ROOT/ does not exist
  int istat;
  struct stat statbuf ;
  istat = stat( PATH_SNDATA_ROOT, &statbuf);
  if ( istat != 0 ) {
    print_preAbort_banner(fnam);
    printf("  SNDATA_ROOT = %s \n", PATH_SNDATA_ROOT);
    sprintf(c1err,"SNDATA_ROOT (printed above) does not exist !?!?!?");
    sprintf(c2err,"Check your $SNDATA_ROOT .");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
  }

  if ( getenv("SNANA_DIR") == NULL ) {
    sprintf(c1err,"Environment variable SNANA_DIR not defined.");
    sprintf(c2err,"See SNANA installation instructions.");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }
  sprintf( PATH_SNANA_DIR, "%s", getenv("SNANA_DIR") );
  printf (" SNANA_DIR   = %s \n", PATH_SNANA_DIR);

  // - - - - -

  sprintf(PATH_SNDATA_PHOTOMETRY, "%s/photometry", PATH_SNDATA_ROOT);
  sprintf(PATH_SNDATA_LCMERGE,    "%s/lcmerge",    PATH_SNDATA_ROOT);
  sprintf(PATH_SNDATA_SIM,        "%s/SIM",        PATH_SNDATA_ROOT);
  SNDATA.SURVEY_NAME[0]=0;
  SNDATA.SUBSURVEY_NAME[0] = 0 ;
  SNDATA.SUBSURVEY_LIST[0] = 0 ;

  PATH_USER_INPUT[0] = 0 ; 

  fflush(stdout);
  return(SUCCESS);

}   // end of init_SNPATH


// ================================
int init_SNDATA_GLOBAL(void) {

  // one-time init of global variables
  //
  // Apr 14 2026: add calls to init_SNDATA_HOSTGALz
  // Jun 30 2026: init SNDATA.MXLEN_FILTNAME and SNDATA.MXLEN_FIELDNAME
  // Oct 22 2026: init NEPOCH=-9 to avoid potential bug on first event where last NEP=0

  int ifilt, ep, igal ;
  char fnam[] = "init_SNDATA_GLOBAL" ;  (void)fnam;

  // ---------------- BEGINN -------------

  printf("\n  %s: \n", fnam); fflush(stdout);

  SNDATA.SOURCE = 0;

  // Aug 17 2026: copy WRFLAG_xxx from init_SNDATA_EVENT to here
  SNDATA.WRFLAG_BLINDTEST     = false ; 
  SNDATA.WRFLAG_PHOTPROB      = false ;
  SNDATA.WRFLAG_ATMOS         = false ;
  SNDATA.WRFLAG_SPECTRA       = true  ;
  SNDATA.WRFLAG_DETINFO       = false ;

  
  // - - - -
  FORMAT_SNDATA_READ  = 0; 
  FORMAT_SNDATA_WRITE = 0;

  SNDATA.MXLEN_FILTNAME    = MXCHAR_FILTNAME ;
  SNDATA.MXLEN_FIELDNAME   = MXCHAR_FIELDNAME ;
  SNDATA.SURVEY_NAME[0]    =  0 ;
  SNDATA.MASK_FLUXCOR      =  0 ;
  SNDATA.VARNAME_SNRMON[0] =  0 ;
  SNDATA.DATATYPE[0]       =  0 ;
  SNDATA.ZP_FLUXCAL        = NULLFLOAT ; // Jul 2025

  SNDATA.NEPOCH = -9; 

  SNDATA_FILTER.NDEF       =  0 ;
  SNDATA_FILTER.LIST[0]    =  0 ;
  for ( ifilt=0; ifilt < MXFILTINDX; ifilt++ ) {
    SNDATA_FILTER.MAP[ifilt] = 0;
  }

  SNDATA.NVAR_PRIVATE      = 0 ;  // for data only
  SNDATA.NPAR_SIMSED       = 0 ;    
  SNDATA.NPAR_LCLIB        = 0 ;
  SNDATA.NPAR_PySEDMODEL   = 0 ;
  SNDATA.NPAR_SIM_HOSTLIB  = 0 ;
  
  SNDATA.SIMOPT_MWCOLORLAW = NULLINT ;
  SNDATA.SIMOPT_MWEBV      = NULLINT ;

  SNDATA.SIM_SL_FLAG    = 0 ;
  SNDATA.SIMLIB_FILE[0] = 0 ;
  SNDATA.SIMLIB_MSKOPT  = 0 ;
  
  SNDATA.APPLYFLAG_MWEBV = 0 ;

  SNDATA.SIM_BIASCOR_MASK = 0 ;
  SNDATA.SIM_WRITE_MASK   = 0 ;

  SNDATA.PHOTFLAG_DETECT  = 0 ; // July 2022

  for(ep=0; ep < MXEPOCH; ep++ ) {
    SNDATA.FILTNAME[ep]  = (char*)malloc( MXCHAR_FILTNAME  * sizeof(char) );
    SNDATA.FIELDNAME[ep] = (char*)malloc( MXCHAR_FIELDNAME * sizeof(char) );
  }

  SNDATA.HOSTGAL_NFILT_MAGOBS = 0;
  SNDATA.HOSTGAL_USEMASK      = 0;


  DEBUG_HOSTGALz = 0; // .xyz
  // init HOSTGALz stucture for refactor (note that REFAC_DATA_FLAG isn't set yet)
  for(igal=0; igal < MXHOSTGAL; igal++ ) {
    init_SNDATA_HOSTGALz(&SNDATA.HOSTGALz_QUANTILE_ZPHOT[igal], igal, MXBIN_HOSTGALz_QUANTILE,
			 SUFFIX_QUANTILE_ZPHOT, SUFFIX_QUANTILE_PERCENT, "" );
    init_SNDATA_HOSTGALz(&SNDATA.HOSTGALz_LOGMASS[igal], igal, MXBIN_HOSTGALz,
			 SUFFIX_LOGMASS_ZGRID, SUFFIX_LOGMASS_VALGRID, SUFFIX_LOGMASS_ERRGRID );
  }

  return(SUCCESS);

} // end init_SNDATA_GLOBAL

// *******************************************
int init_SNDATA_EVENT(void) {

  // initialize SNDATA.xxxx elements
  // Note that only one SN index is initialized per call.
  //
  // Mar 13 2021: ZEROPT_ERR[SIG] = 0 instead of -9 in case they are 
  //              not in data files.
  //
  // Jun 26 2026: reduce MXPOCH loop [=60000]  to NEP_LAST
  //   to speed up init.

  int NEP_LAST = SNDATA.NEPOCH;
  int i_epoch, ifilt, i, igal ;
  int LDMP=0 ;
  char fnam[] = "init_SNDATA_EVENT" ;  (void)fnam;

  // --------- BEGIN -----------------

  if ( LDMP ) { printf(" 1. xxx %s start: NEP_LAST=%d \n", fnam, NEP_LAST); fflush(stdout); }

  sprintf(SNDATA.NAME_IAUC,      "UNKNOWN" );
  sprintf(SNDATA.NAME_TRANSIENT, "UNKNOWN" );
  sprintf(SNDATA.AUXHEADER_FILE, "UNKNOWN" );

  if ( NEP_LAST == 0 ) { return SUCCESS; } // 7.03.2026 bail quickly if skipping unread events

  SNDATA.NLINES_AUXHEADER = 0;
  for ( i=0; i < 20; i++ ) 
    { sprintf(SNDATA.AUXHEADER_LINES[i],"GARBAGE AUXHEADER_LINE"); }


  SNDATA.RA_AVG  = NULLFLOAT ;
  SNDATA.DEC_AVG = NULLFLOAT ;
  SNDATA.FAKE    = NULLINT ;
  SNDATA.MWEBV   = NULLFLOAT ;
  SNDATA.SNTYPE = 0 ;

  SNDATA.FILTCHAR_1D[0] = 0 ;
  SNDATA.FIELDNAME_1D[0] = 0 ;
  SNDATA.NOBS   = 0;
  SNDATA.NEPOCH = 0;
  SNDATA.NEWMJD = 0;
  SNDATA.MJD_TRIGGER      = 1.0E6 ;
  SNDATA.MJD_DETECT_FIRST = 1.0E6 ;
  SNDATA.MJD_DETECT_LAST  = 1.0E6 ;

  // default mag settings (1/25/2007)
  sprintf(SNDATA.MAGTYPE, "LOG10");
  sprintf(SNDATA.MAGREF,  "AB");

  // init redshift info

  SNDATA.REDSHIFT_HELIO        = NULLFLOAT ;
  SNDATA.REDSHIFT_HELIO_ERR    = NULLFLOAT ;
  SNDATA.REDSHIFT_FINAL        = NULLFLOAT ;
  SNDATA.REDSHIFT_FINAL_ERR    = NULLFLOAT ;
  SNDATA.VPEC    = SNDATA.VPEC_ERR = 0.0 ;
  SNDATA.LENSDMU = SNDATA.LENSDMU_ERR = 0.0 ;
  SNDATA.REDSHIFT_QUALITYFLAG  = 0 ;
  SNDATA.MASK_REDSHIFT_SOURCE  = 0 ;

  // init HOSTGAL info
  if ( LDMP ) { printf(" 2. xxx %s:  \n", fnam); fflush(stdout); }

  SNDATA.HOSTGAL_NMATCH[0] = -9 ; // negative -> no key exists in header file
  SNDATA.HOSTGAL_NMATCH[1] = -9 ;
  SNDATA.HOSTGAL_CONFUSION = -99.0;
  
  for(igal=0; igal<MXHOSTGAL; igal++ ) {  
    SNDATA.HOSTGAL_OBJID[igal]        =  0 ;
    SNDATA.HOSTGAL_FLAG[igal]         =  0 ;
    SNDATA.HOSTGAL_SPECZ[igal]        = -9.0 ;
    SNDATA.HOSTGAL_SPECZ_ERR[igal]    = -9.0 ;
    SNDATA.HOSTGAL_PHOTOZ[igal]       = -9.0 ;
    SNDATA.HOSTGAL_PHOTOZ_ERR[igal]   = -9.0 ;

    SNDATA.HOSTGAL_SNSEP[igal]        = -9.0 ;
    SNDATA.HOSTGAL_RA[igal]           = -999.0 ;
    SNDATA.HOSTGAL_DEC[igal]          = -999.0 ;
    SNDATA.HOSTGAL_DDLR[igal]         =  -9.0 ;

    SNDATA.HOSTGAL_LOGMASS_TRUE[igal] =  HOSTLIB_PROPERTY_UNDEFINED ;
    SNDATA.HOSTGAL_LOGMASS_OBS[igal]  =  HOSTLIB_PROPERTY_UNDEFINED ;
    SNDATA.HOSTGAL_LOGMASS_ERR[igal]  =  HOSTLIB_PROPERTY_UNDEFINED ;
    SNDATA.HOSTGAL_LOGSFR_TRUE[igal]  =  HOSTLIB_PROPERTY_UNDEFINED ;
    SNDATA.HOSTGAL_LOGSFR_OBS[igal]   =  HOSTLIB_PROPERTY_UNDEFINED ;
    SNDATA.HOSTGAL_LOGSFR_ERR[igal]   =  HOSTLIB_PROPERTY_UNDEFINED ;
    SNDATA.HOSTGAL_LOGsSFR_TRUE[igal] =  HOSTLIB_PROPERTY_UNDEFINED ;
    SNDATA.HOSTGAL_LOGsSFR_OBS[igal]  =  HOSTLIB_PROPERTY_UNDEFINED ;
    SNDATA.HOSTGAL_LOGsSFR_ERR[igal]  =  HOSTLIB_PROPERTY_UNDEFINED ;
    SNDATA.HOSTGAL_COLOR_TRUE[igal]   =  HOSTLIB_PROPERTY_UNDEFINED ;
    SNDATA.HOSTGAL_COLOR_OBS[igal]    =  HOSTLIB_PROPERTY_UNDEFINED ;
    SNDATA.HOSTGAL_COLOR_ERR[igal]    =  HOSTLIB_PROPERTY_UNDEFINED ;

    SNDATA.HOSTGAL_SQRADIUS[igal]     = HOSTLIB_PROPERTY_UNDEFINED ;
    SNDATA.HOSTGAL_ELLIPTICITY[igal]  = HOSTLIB_PROPERTY_UNDEFINED ;
    SNDATA.HOSTGAL_OBJID2[igal]       = 0 ;
    SNDATA.HOSTGAL_OBJID_UNIQUE[igal] = 0 ;

    DEBUG_HOSTGALz = 1; // .xyz
    init_SNDATA_HOSTGALz(&SNDATA.HOSTGALz_QUANTILE_ZPHOT[igal], igal, MXBIN_HOSTGALz_QUANTILE,
    			 SUFFIX_QUANTILE_ZPHOT, SUFFIX_QUANTILE_PERCENT, ""  );
    init_SNDATA_HOSTGALz(&SNDATA.HOSTGALz_LOGMASS[igal], igal, MXBIN_HOSTGALz,
    			 SUFFIX_LOGMASS_ZGRID, SUFFIX_LOGMASS_VALGRID, SUFFIX_LOGMASS_ERRGRID );
  }


  // init SEARCH parameters
  SNDATA.SEARCH_TYPE      = NULLINT ;
  SNDATA.SEARCH_PEAKMJD   = NULLFLOAT ;
  SNDATA.MJD_TRIGGER      = NULLFLOAT ;
  SNDATA.MJD_DETECT_FIRST = NULLFLOAT ;
  SNDATA.MJD_DETECT_LAST  = NULLFLOAT ;
  
  // init sim parameters (used for simulation only)
  sprintf(SNDATA.SIM_MODEL_NAME, "NULL" );
  sprintf(SNDATA.SIM_COMMENT,    "NULL" );
  SNDATA.SIM_MODEL_INDEX    = NULLINT ; // model class; e.g., SIMSED
  SNDATA.SIM_TEMPLATE_INDEX = NULLINT ; // specific template or SED

  SNDATA.SIM_NOBS_UNDEFINED = 0 ;
  SNDATA.SIM_SEARCHEFF_MASK = 0 ;
  SNDATA.SIM_LIBID      = -9 ;
  SNDATA.SIM_NGEN_LIBID =  0 ;


  SNDATA.SIM_REDSHIFT_HELIO = NULLFLOAT ;
  SNDATA.SIM_REDSHIFT_CMB   = NULLFLOAT ;
  SNDATA.SIM_REDSHIFT_HOST  = NULLFLOAT ;
  SNDATA.SIM_REDSHIFT_FLAG        = -9 ;
  SNDATA.SIM_REDSHIFT_COMMENT[0]  =  0 ;

  SNDATA.SIM_DLMU         = NULLFLOAT ;
  SNDATA.SIM_LENSDMU      = 0.0;
  SNDATA.SIM_MUSHIFT      = 0.0;

  SNDATA.SIM_RA       = NULLFLOAT ;
  SNDATA.SIM_DEC      = NULLFLOAT ;
  SNDATA.SIM_PEAKMJD  = NULLFLOAT ;
  SNDATA.SIM_MJD_EXPLODE = NULLFLOAT ;
  SNDATA.SIM_AVTAU    = NULLFLOAT ;
  SNDATA.SIM_AV       = NULLFLOAT ;
  SNDATA.SIM_RV       = NULLFLOAT ;
  SNDATA.SIM_STRETCH  = NULLFLOAT ;
  SNDATA.SIM_DM15     = NULLFLOAT ;
  SNDATA.SIM_DELTA    = NULLFLOAT ;

  SNDATA.SIM_MWRV    = NULLFLOAT ;
  SNDATA.SIM_MWEBV   = NULLFLOAT ;


  SNDATA.SIM_SALT2alpha = NULLFLOAT ;
  SNDATA.SIM_SALT2beta  = NULLFLOAT ;
  SNDATA.SIM_SALT2x0  = NULLFLOAT ;
  SNDATA.SIM_SALT2x1  = NULLFLOAT ;
  SNDATA.SIM_SALT2c   = NULLFLOAT ;
  SNDATA.SIM_SALT2mB  = NULLFLOAT ;

  SNDATA.SIM_MAGSMEAR_COH = 0.0 ;

  SNDATA.SIM_RISETIME_SHIFT = 0.0 ;
  SNDATA.SIM_FALLTIME_SHIFT = 0.0 ;

  SNDATA.SIM_TRESTMIN = 0.0 ;
  SNDATA.SIM_TRESTMAX = 0.0 ;
  SNDATA.SIMFLAG_COVMAT_SCATTER = 0 ;

  SNDATA.SIM_HOSTLIB_GALID = -9 ;

  int MXFILT = MXFILTINDX;
  for ( ifilt=0; ifilt < MXFILT; ifilt++ ) {

    SNDATA.RA_AVG_BAND[ifilt]      = NULLFLOAT ;
    SNDATA.DEC_AVG_BAND[ifilt]     = NULLFLOAT ;
    SNDATA.SIM_PEAKMAG[ifilt]      = NULLFLOAT ;
    SNDATA.SIM_TEMPLATEMAG[ifilt]  = NULLFLOAT ;
    SNDATA.SIM_GALFRAC[ifilt]      = NULLFLOAT ;
    SNDATA.NPRESN[ifilt]                = NULLINT ;
    SNDATA.HOSTGAL_SB_FLUXCAL[ifilt]    = -999.0 ;
    SNDATA.HOSTGAL_SB_FLUXCALERR[ifilt] = -999.0 ;
    SNDATA.HOSTGAL_SB_MAG[ifilt]        = 99.0 ;

    for(igal=0; igal<MXHOSTGAL; igal++ ) {
      SNDATA.HOSTGAL_MAG[igal][ifilt]        = 999.0     ;
      SNDATA.HOSTGAL_MAGERR[igal][ifilt]     = 999.0     ;
    }
    SNDATA.SIM_EXPOSURE_TIME[ifilt]     = 1.0  ;
  }

  // xxx proc_rate 100/sec

  SNDATA.PIXSIZE     = NULLFLOAT ;
  SNDATA.NXPIX       = -9 ;  
  SNDATA.NYPIX       = -9 ;  

  SNDATA.SUBSAMPLE_INDEX = -9 ;


  //  -------------------------------------------
  // epoch info

  SNDATA.HAS_TEXPOSE = false;

  // avoid wasting time with loop over huge MXEPOCH; use NEP_LOCAL
  int MXEP_LOCAL = NEP_LAST;
  if ( MXEP_LOCAL < 5 ) { MXEP_LOCAL = 5; }

  for ( i_epoch = 0; i_epoch < MXEP_LOCAL; i_epoch++ ) {

    SNDATA.SEARCH_RUN[i_epoch]   = NULLINT ;
    SNDATA.TEMPLATE_RUN[i_epoch] = NULLINT ;

    SNDATA.MJD[i_epoch]          = (double)NULLFLOAT ;
    SNDATA.AIRMASS[i_epoch]      = NULLFLOAT;
    SNDATA.RA[i_epoch]           = 9999999.0 ;
    SNDATA.DEC[i_epoch]          = 9999999.0 ;

    SNDATA.DETNUM[i_epoch]   = NULLINT ; // Mar 15 2021
    SNDATA.IMGNUM[i_epoch]   = NULLINT ; // Oct 13 2021 

    // Mar 28 2021: replace 'NULL' with 'VOID' because pandas 
    //  gets confused with NULL
    sprintf ( SNDATA.FIELDNAME[i_epoch], FIELD_NONAME );

    SNDATA.IDTEL[i_epoch] = NULLINT ;

    SNDATA.FILTINDX[i_epoch]       = NULLINT ;
    SNDATA.SEARCH_FIELD[i_epoch]   = NULLINT ;
    SNDATA.TEMPLATE_FIELD[i_epoch] = NULLINT ;

    SNDATA.GAIN[i_epoch]           = NULLFLOAT ;
    SNDATA.READNOISE[i_epoch]      = NULLFLOAT ;

    SNDATA.XPIX[i_epoch]         = NULLFLOAT ;
    SNDATA.YPIX[i_epoch]         = NULLFLOAT ;
    SNDATA.EDGEDIST[i_epoch]     = NULLFLOAT ;

    SNDATA.SKY_SIG[i_epoch]      = NULLFLOAT ;
    SNDATA.SKY_SIG_T[i_epoch]    = 0.0       ; // Mar 26 2021
    SNDATA.PSF_SIG1[i_epoch]     = NULLFLOAT ;
    SNDATA.PSF_SIG2[i_epoch]     = 0.0 ;
    SNDATA.PSF_RATIO[i_epoch]    = 0.0 ;
    SNDATA.PSF_NEA[i_epoch]      = NULLFLOAT ;

    SNDATA.FLUXCAL[i_epoch]         = NULLFLOAT ;
    SNDATA.FLUXCAL_ERRTOT[i_epoch]  = NULLFLOAT ;

    SNDATA.MAG[i_epoch]           = NULLFLOAT ;
    SNDATA.MAG_ERR[i_epoch]       = NULLFLOAT ;

    SNDATA.SKYSUB_ERR[i_epoch]    = NULLFLOAT ;
    SNDATA.GALSUB_ERR[i_epoch]    = NULLFLOAT ;

    SNDATA.ZEROPT[i_epoch]         = NULLFLOAT ;
    SNDATA.ZEROPT_ERR[i_epoch]     = 0.0; 
    SNDATA.ZEROPT_SIG[i_epoch]     = 0.0; 
    SNDATA.TEXPOSE[i_epoch]        = 0.0 ;
    
    SNDATA.PHOTFLAG[i_epoch]       = 0   ;
    SNDATA.PHOTPROB[i_epoch]       = 0.0 ;

    SNDATA.SIMEPOCH_MAG[i_epoch] = 99.0 ;

    SNDATA.SIMEPOCH_WARPCOLNAM[i_epoch][0] = 0 ;
    SNDATA.SIMEPOCH_KCORNAM[i_epoch][0]    = 0 ;
    SNDATA.SIMEPOCH_MAGSMEAR[i_epoch]      = 0.0 ;

    SNDATA.dRA[i_epoch]     = 0.0 ;
    SNDATA.dDEC[i_epoch]    = 0.0 ;
    SNDATA.AIRMASS[i_epoch] = 0.0 ;
    SNDATA.SIMEPOCH_DCR_dRA[i_epoch]  = 0.0 ;
    SNDATA.SIMEPOCH_DCR_dDEC[i_epoch] = 0.0 ;
    SNDATA.SIMEPOCH_DCR_dMAG[i_epoch] = 0.0 ;

  }  //  end i_epoch init loop


  if ( LDMP ) { printf(" 3. xxx %s: done  \n", fnam); fflush(stdout); }

  return SUCCESS ;

}   // end of init_SNDATA_EVENT


void get_SNDATA_HOSTGAL_PREFIX(int igal, char *PREFIX,char *PREFIXz) {

  char fnam[] = "get_SNDATA_HOSTGAL_PREFIX";   (void)fnam;
  // ---------- BEGIN -----------

  // For input igal, return PREFIX and PREFIXz for data varnames related to HOSTs.
  if ( igal == 0 ) 
    { sprintf(PREFIX,"HOSTGAL"); }
  else
    { sprintf(PREFIX,"HOSTGAL%d", igal+1); } // e.g. HOSTGAL2, HOSTGAL3 ...


  // e.g. PREFIX = HOSTGAL  -> PREFIXz = HOSTGALz
  //      PREFIX = HOSTGAL2 -> PREFIXz = HOSTGAL2z
  sprintf(PREFIXz, "%sz", PREFIX); 
  return;

} // end get_SNDATA_HOSTGAL_PREFIX


void init_SNDATA_HOSTGALz(HOSTGALz_DEF *HOSTGALz, int igal, int MXBIN, 
			  char *SUFFIX_z, char *SUFFIX_val, char *SUFFIX_val2 ) {
  int j;
  char PREFIX[20], PREFIXz[22] ;
  int  SAY_HELLO = 0 ;
  char fnam[] = "init_SNDATA_HOSTGALz" ;

  // ------------ BEGIN ----------


  get_SNDATA_HOSTGAL_PREFIX(igal, PREFIX, PREFIXz); // HOSTGAL or HOSTGAL2 ...

  if ( SAY_HELLO ) 
    { printf(" xxx %s: hello for igal=%d  SUFFIX_z=%s  PREFIX=%s  PREFIXz=%s \n",
	     fnam, igal, SUFFIX_z, PREFIX, PREFIXz ); fflush(stdout); }

  HOSTGALz->MXZ = MXBIN;
  sprintf(HOSTGALz->VARNAME_NZ,  "%s_NBIN_%s", PREFIXz, SUFFIX_z);
  sprintf(HOSTGALz->VARNAME_Z,   "%s_%s",      PREFIXz, SUFFIX_z);
  sprintf(HOSTGALz->VARNAME_VAL, "%s_%s",      PREFIXz, SUFFIX_val);

  HOSTGALz->USE_VAL2 = ( strlen(SUFFIX_val2) > 0 ) ;
  if ( HOSTGALz->USE_VAL2 ) 
    { sprintf(HOSTGALz->VARNAME_VAL2, "%s_%s",  PREFIXz, SUFFIX_val2); }
  else 
    { HOSTGALz->VARNAME_VAL2[0] = 0 ; }

  // if ( DEBUG_HOSTGALz > 0 ) { return; } // xxx REMOVE .xyz

  HOSTGALz->NZ = 0;   // <== causes corrupt data when called from init_SNDATA_EVENT .xyz

  int NBLOC = MXBIN; // _HOSTGALz;  
  for (j=0; j < NBLOC ; j++ ) {
    HOSTGALz->Z_LIST[j]    = -9.0 ;
    HOSTGALz->VAL_LIST[j]  = -9.0 ;
    HOSTGALz->VAL2_LIST[j] = -9.0 ;  
  }

  return;

} // end init_SNDATA_HOSTGALz

void dump_SNDATA_HOSTGALz(HOSTGALz_DEF *HOSTGALz, int igal, char *callFun) {

  // Created Apri 2026
  // Generic dump utility for HOSTGALz object.

  int iz, NZ = HOSTGALz->NZ;
  char *VARNAME_z    = HOSTGALz->VARNAME_Z;
  char *VARNAME_val  = HOSTGALz->VARNAME_VAL;
  char *VARNAME_val2 = HOSTGALz->VARNAME_VAL2;
  char fnam[200];
  concat_callfun_plus_fnam(callFun, "dump_SNDATA_HOSTGALz", fnam); 

  // -------- BEGIN ----------

  printf("\n");
  printf(" xxx ------------------------------------------------------------------- \n");
  printf(" xxx %s : \n", fnam );
  printf(" xxx    SNID=%s  igal=%d  GALID=%lld    NZ=%d\n", 
	 SNDATA.CCID, igal, SNDATA.HOSTGAL_OBJID[igal], NZ );
  printf(" xxx    HOSTGALz VARNAME(z,val,val2) is '%s'  '%s'  '%s \n", 
	 VARNAME_z,  VARNAME_val, VARNAME_val2 );
  for (iz=0; iz < NZ; iz++ ) {
    if ( iz > MXBIN_HOSTGALz_QUANTILE ) { break; }
    printf(" xxx       iz=%2d  z=%7.4f  val=%8.3f \n", 
	   iz, HOSTGALz->Z_LIST[iz], HOSTGALz->VAL_LIST[iz] );
  }

  printf(" xxx DONE with %s\n", fnam );

  fflush(stdout);
  return;

} // end dump_SNDATA_HOSTGALz
 
bool ISVAR_HOSTGALz(char *VARNAME) {

  // Created Jun 26 2026
  // Return true if HOSTGALz, HOSTGAL2z, etc ... is in VARNAME
  // First draft here is hard-wired, but should find a more robust way

  char fnam[] = "ISVAR_HOSTGALz" ;  (void)fnam;
  // --------- BEGIN --------------
  if ( strstr(VARNAME,"HOSTGALz" ) != NULL ) { return true; }
  if ( strstr(VARNAME,"HOSTGAL2z") != NULL ) { return true; }
  if ( strstr(VARNAME,"HOSTGAL3z") != NULL ) { return true; }

  return false;

} // end ISVAR_HOSTGALz


int NZ_HOSTGALz(int MXBIN, float *Z_LIST, char *CCID) {  

  // Return number of Z_LIST redshifts that are >=0
  // Inputs:
  //   MXBIN  : max number of bins allowed
  //   Z_LIST : list of MXBIN redshifts (many can have -9 value)
  //   CCID   : current CID; for diagnostics only
  //
  int  iz, NZ = 0 ; 
  int  LDMP = 0 ;
  char fnam[] = "NZ_HOSTGALz";  (void)fnam;

  // ------------ BEGIN ------------- 

  if ( LDMP ) { printf(" xxx %s:  -------- CID = %s ------------ \n", fnam, CCID); }

  for(iz=0; iz < MXBIN; iz++ ) { 
    if ( LDMP ) 
      { printf(" xxx %s: iz=%d  z=%f \n", fnam, iz, Z_LIST[iz]); fflush(stdout); }
    if ( Z_LIST[iz] >= 0.0 ) { NZ++; }  else { break; }
  }  
  return NZ;  
} // end NZ_HOSTGALz


void compute_implicit_percentiles(int NBIN_TOT, int NBIN_VALID, double *PCT_LIST) {

  // Created Apr 21 2026
  // Compute and store NBIN_VALID quantile percentages;
  // e.g., NBIN_VALID=11 -> store 0, 10, 20 ... 90, 100.
  // If NBIN_TOT > NBIN_VALID, pad remaining PCT_LIST values with -9.

  double XN_VALID = (double)NBIN_VALID;
  double qbin = 100.0/(XN_VALID - 1.0); // equal percentile bin size
  double pct;
  int q;
 
 for(q=0; q < NBIN_TOT; q++ ) {
   if ( q < NBIN_VALID ) 
     { pct = qbin*(double)q; } 
   else 
     { pct = -9.0; }

   PCT_LIST[q] = pct;
  }
 
  return;
} // end compute_implicit_percentiles

// =================================================
void init_GENSPEC_GLOBAL(void) {
  int ispec;
  //  char fnam[] = "init_GENSPEC_GLOBAL";
  // -------- BEGIN ---------
  
  GENSPEC.NMJD_PROC = 0 ;
  GENSPEC.USE_WARP  = 0 ;
  for(ispec=0; ispec < MXSPECTRA; ispec++ )  { 
    GENSPEC.NBLAM_VALID[ispec] = 0;
    GENSPEC.SKIP[ispec]        = false;
    GENSPEC.TEXPOSE_LIST[ispec] = 0.0 ;
    sprintf(GENSPEC.INSTRUMENT_LIST[ispec], "UNKNOWN");
  } 
  return;
} // end init_GENSPEC_GLOBAL

void init_GENSPEC_EVENT(int ispec, int NBLAM) {

  //  char fnam[] = "init_GENSPEC_EVENT";

  // --------- BEGIN -----------
  
  if  ( ispec < 0 ) { init_GENSPEC_GLOBAL(); return; } 
  
  GENSPEC.NBLAM_VALID[ispec] = NBLAM;

  if ( GENSPEC.IS_MALLOC[ispec] ) { malloc_GENSPEC(-1, ispec, 0); }

  // always re-malloc in case NBLAM changes
  malloc_GENSPEC(+1, ispec, NBLAM);
  
  // Jul 1 2021: init wave-dependent arrays in case they aren't filled

   int ilam;
  for(ilam=0; ilam < NBLAM; ilam++ ) {    
    GENSPEC.FLAM_LIST[ispec][ilam]     = -9.0 ;
    GENSPEC.FLAMERR_LIST[ispec][ilam]  = -9.0 ;
    GENSPEC.FLAMWARP_LIST[ispec][ilam] =  1.0 ;
    GENSPEC.GENFLAM_LIST[ispec][ilam]  = -9.0 ;
    GENSPEC.GENMAG_LIST[ispec][ilam]   = -9.0 ;
  }

} // end init_GENSPEC_EVENT


// ============================
void malloc_GENSPEC(int opt, int ispec, int NBLAM) {

  // Created Oct 2023
  // opt = -1 --> free GENSPEC
  // opt =  0 --> one-time init of IS_MALLOC[ispec] = false
  // opt = +1 --> malloc with length NBLAM
  //
  // The GENSPEC malloc is tricky because arrays need to be re-malloced
  // each event because real data has different size spectra arrays.

  int i;
  //  char fnam[] = "malloc_GENSPEC" ;

  // --------- BEGIN ------------

  if ( opt == 0 ) {

    for(i=0; i < MXSPEC; i++ ) 
      { GENSPEC.IS_MALLOC[i] = false; }
  }
  else if ( opt < 0 ) {

    free(GENSPEC.LAMMIN_LIST[ispec])  ;
    free(GENSPEC.LAMMAX_LIST[ispec])  ;
    free(GENSPEC.LAMAVG_LIST[ispec])  ;
    free(GENSPEC.FLAM_LIST[ispec])    ;
    free(GENSPEC.FLAMERR_LIST[ispec]) ;
    free(GENSPEC.FLAMWARP_LIST[ispec]) ; // Apr 2 2021
    free(GENSPEC.GENFLAM_LIST[ispec]) ;
    free(GENSPEC.GENMAG_LIST[ispec])  ;
    GENSPEC.IS_MALLOC[ispec] = false;
  }
  else if ( opt > 0 ) {
    int MEMD = (NBLAM+100) * sizeof(double); 

    GENSPEC.LAMMIN_LIST[ispec]   = (double*) malloc(MEMD);
    GENSPEC.LAMMAX_LIST[ispec]   = (double*) malloc(MEMD);
    GENSPEC.LAMAVG_LIST[ispec]   = (double*) malloc(MEMD);
    GENSPEC.FLAM_LIST[ispec]     = (double*) malloc(MEMD);
    GENSPEC.FLAMERR_LIST[ispec]  = (double*) malloc(MEMD);
    GENSPEC.FLAMWARP_LIST[ispec] = (double*) malloc(MEMD);
    GENSPEC.GENFLAM_LIST[ispec]  = (double*) malloc(MEMD);
    GENSPEC.GENMAG_LIST[ispec]   = (double*) malloc(MEMD);    
    GENSPEC.IS_MALLOC[ispec]     = true;
  }

  return ;

} // end malloc_GENSPEC



// xxxxxxxx temp hacky thing for debug xxxxxxxxxxxx
void print_IS_MALLOC(char *callFun, int ispec, int NBLAM) {
  if ( DEBUG_RDSPEC == 0 ) { return; }
  printf(" xxx %-20s: set IS_MALLOC[ispec=%d] = %d for NBLAM=%d \n",
	 callFun, ispec, GENSPEC.IS_MALLOC[ispec], NBLAM); 
  fflush(stdout);
}
// xxxxxxxxxxxxxx

// =====================================
void set_SNDATA_FILTER(char *filter_list) {
  // Created Feb 15 2021
  // Restore SNDATA_FILTER struct using input *filter_list (e..g, 'ugriz')
  // This function should be called after reading FILTERS arg
  // from data file.
  int NFILT = strlen(filter_list);
  int ifilt, ifilt_obs;
  char cfilt[2];

  set_FILTERSTRING(FILTERSTRING);
  SNDATA_FILTER.NDEF = NFILT;
  sprintf(SNDATA_FILTER.LIST, "%s", filter_list);
  for(ifilt=0; ifilt < NFILT; ifilt++ ) {
    sprintf(cfilt, "%c", filter_list[ifilt] );
    ifilt_obs = INTFILTER(cfilt);
    SNDATA_FILTER.MAP[ifilt] = ifilt_obs; 
  }
  return ;
} // end set_SNDATA_FILTER

// ******************************************************
int  fluxcal_SNDATA ( int iepoch, double zp_fluxcal, char *magfun, int opt ) {


  /*********
    fill SNDATA.FLUXCAL[iepoch][ifilt] 
               and
         SNDATA.FLUXCAL_ERRTOT[iepoch][ifilt] 


   = FLUX * 10**{-0.4*ZP}    if  magfun = "log10"

   = SINH (  )               if  magfun = "asinh"


  Inputs:
     iepoch : epoch index for SNDATA.XXX arrays
     zp_fluxcal : fluxcal  -> mag zp
     magfun : log10 or asinh
     opt    : 0 or 1 -> add ZP_sig uncertainty
                   2 -> do not add ZP_sig term (error added earlier)

           HISTORY 
        ~~~~~~~~~~~~
  Sep 5 2016: magfun = asinh is now obsolete

  Jan 3 2018: check for saturation
  Jan 23 2020: 
    pass opt argument to control use of ZP_sig in flux uncertainty.
   
  Jul 17 2025: pass zp_fluxcal

  *********/

  double mag, mag_err, mag_tmp, ZP, ZP_scale, ZP_sig;
  double flux, flux_err, fluxcal, fluxcal_err, ferrp, ferrm;
  double tmperr, arg, sqerrtmp, relerr;
  int VALID_MAGFUN, IFILT, LTMP;
  char fnam[] = "fluxcal_SNDATA" ;

  // ------------- BEGIN ----------------

  VALID_MAGFUN = 0;

  ZP        = SNDATA.ZEROPT[iepoch];
  ZP_sig    = SNDATA.ZEROPT_SIG[iepoch];
  flux      = SNDATA.FLUX[iepoch];
  flux_err  = SNDATA.FLUX_ERRTOT[iepoch];
  IFILT     = SNDATA.FILTINDX[iepoch]; // absolute obs filter indx

  fluxcal     = NULLDOUBLE ;
  fluxcal_err = NULLDOUBLE ;

  mag = 99.0 ; mag_err=99.0 ;

  // make some idiot checks

  if ( flux_err <   0.  ) { return ERROR; }

  // Jan 2018 : for saturated epoch, set fluxcal = flux
  if ( SNDATA.NPE_ABOVE_SAT[iepoch] > 0 ) {
    SNDATA.FLUXCAL[iepoch]        = flux ;
    SNDATA.FLUXCAL_ERRTOT[iepoch] = flux_err ;
    return(SUCCESS) ;
  }

  // for asinh mags, get calibrated flux from mag

  if ( strcmp(magfun,"asinh") == 0 ) {

    VALID_MAGFUN = 1 ;

    fluxcal = asinhinv ( mag, zp_fluxcal, IFILT ) ;

    mag_tmp = mag - mag_err ;
    ferrp  = asinhinv ( mag_tmp, zp_fluxcal, IFILT) - fluxcal;

    mag_tmp    = mag+mag_err ;
    ferrm      = fluxcal - asinhinv ( mag_tmp, zp_fluxcal, IFILT ) ;

    fluxcal_err = (ferrp+ferrm)/2.0;

    if ( fluxcal_err > 10000. ) { fluxcal_err = 9999. ; }

    // xxxxxxxxxxxxxx dump + and - errors for test
    double mjd ;
    mjd = SNDATA.MJD[iepoch] ;
    LTMP = 0;  if ( fabs(mjd - 53626.37 ) < 0.1 ) { LTMP = 1; }
    if ( LTMP == -9 ) {
      printf(" MJD=%9.3f  magerr=%5.2f  "
	     "fluxerr(%c) = avg(+%5.1f -%5.1f) = %5.1f\n",
	     mjd, mag_err, FILTERSTRING[IFILT],  ferrp, ferrm, fluxcal_err );
    }
    // xxxxxxxxxxxx

  }

  // for log10 mag, get calibrated flux from FLUXCAL

  if ( strcmp(magfun,"log10") == 0 ) {
    VALID_MAGFUN = 1 ;
    arg      = -0.4 * (ZP - zp_fluxcal) ;
    ZP_scale = pow(TEN,arg) ;
 
    if ( flux_err >= 0.0 && ZP > 10.0 ) {

      fluxcal     = flux     * ZP_scale ;
      fluxcal_err = flux_err * ZP_scale ;

      if (opt <= 1 ) {
	// add ZP_sig uncertainty here for FLUXCAL; 
	// note that flux in ADU does not have this ZP error.
	relerr      = powf(TEN,0.4*ZP_sig) - 1.0 ;
	tmperr      = fluxcal * relerr ;
	sqerrtmp    = fluxcal_err*fluxcal_err + tmperr*tmperr ;
	fluxcal_err = sqrt(sqerrtmp) ;
      }

    }
  }

  if ( VALID_MAGFUN == 0 ) {
    sprintf(c1err,"Invalid mag function: %s ", magfun );
    errmsg(SEV_FATAL, 0, fnam, c1err, BLANK_STRING );
  }


  // load structure

  SNDATA.FLUXCAL[iepoch]        = fluxcal ;
  SNDATA.FLUXCAL_ERRTOT[iepoch] = fluxcal_err ;

  if ( IFILT == -666 ) 
    printf("Ep=%d flt=%d, ZP = %f +- %f, fluxcal=%f +- %f \n",
	   iepoch, IFILT, ZP, ZP_sig, fluxcal, fluxcal_err );


  return(SUCCESS) ;

}  // end of  fluxcal_SNDATA



// ******************************************* 
double asinhinv(double mag, double zp_fluxcal, int ifilt) {

  // Invert SDSS mag to get calibrated flux.
  // Jul 17 2025: pass zp_fluxcal as argument


  // define SDSS softening parameter vs. filter
  double bb[6]     = {0.0, 1.4e-10, 0.9e-10, 1.2e-10, 1.8e-10, 7.4e-10};
  double arg, b, fluxCal, magoff, fluxScale;

    // ------------ BEGIN ------------

  magoff  = -2.5/log(10.0);
  b       = bb[ifilt];
  arg     = mag/magoff - log(b);

  fluxScale = pow(TEN,0.4*zp_fluxcal);
  fluxCal   = fluxScale * (2*b) * sinh(arg);

  // xxx delete Mar 2013:  fluxcal = FLUXCAL_SCALE * 2*b * sinh(arg);
 
  return fluxCal;

} // end of asinhinv



// *****************************************
int PARSE_FILTLIST (char *filtlist_string, int *filtlist_array ) {

  // June 27 2008
  // parse input string 'filtlist_string' and return integer-array
  // "filtlist_array" of absolute filter indices.
  // Function arg is the number of filters.
  // 
  // Note that filters can be comma-separated:
  //  e.g.,   ugri and u,g,r,i return same integer list.
  //
  // Jun 22 2021: allow comma sep list ; refactor to use INTFILTER func.
  //

  int  LENLIST = strlen(FILTERSTRING);
  char fnam[] = "PARSE_FILTLIST";

  int NF_USER ;
  int ifilt_user,  ifilt_match;
  char cfilt_user[2],  **cfilt_list ;
  char filtlist_local[MXFILTINDX];

  //------------- BEGIN ----------

  filtlist_local[0] = 0 ;

  if ( strstr(filtlist_string,COMMA) != NULL )  {
    // e.g., g,r,i,z
    parse_commaSepList(fnam, filtlist_string, MXFILTINDX, 10,
		       &NF_USER, &cfilt_list); // <== returned
    for(ifilt_user=0; ifilt_user<NF_USER; ifilt_user++ ) {
      if ( strlen(cfilt_list[ifilt_user]) > 1 ) {
	sprintf(c1err,"Invalid band = '%s' in comma-sep list '%s' ", 
		cfilt_list[ifilt_user], filtlist_string );
	sprintf(c2err,"Must use single char band between commas.");
	errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
      }
      strcat(filtlist_local,cfilt_list[ifilt_user]); 
      free(cfilt_list[ifilt_user]);
    }
    free(cfilt_list);
  }
  else {
    // e.g., griz
    NF_USER = strlen(filtlist_string);
    sprintf(filtlist_local,"%s", filtlist_string);
  }
  // - - - - 

  if ( NF_USER >= LENLIST ) {
    sprintf(c1err,"%d filters is too many (> %d)", NF_USER, LENLIST);
    sprintf(c2err,"Check filter list  '%s' ", filtlist_string);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
  }

  // loop over all user-defined filters to make sure
  // that they are all defined in FILTERSTRING.

  for ( ifilt_user = 0 ; ifilt_user < NF_USER; ifilt_user++ ) {
    sprintf(cfilt_user, "%c", filtlist_local[ifilt_user] ) ;
    ifilt_match = INTFILTER(cfilt_user);

    if ( ifilt_match < 0 ) {
      sprintf(c1err,"User-defined filter '%s' is not defined.", cfilt_user);
      sprintf(c2err,"Check filter list  %s' ", filtlist_string);
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
    }

    filtlist_array[ifilt_user] = ifilt_match ;
  } // end ifilt_user

  return NF_USER ;

}  // end of function PARSE_FILTLIST


// ************************************************
void checkArrayBound(int i, int MIN, int MAX, 
		     char *varName, char *comment, char *callFun) {

  // One-line call to check array bound.
  // Abort if index 'i' is outside index range MIN to MAX.
  // *varName, *comment and *fun are used to construct 
  // error message. Note that *fun is the name of the calling function.
  //

  static char fnam_local[] = "checkArrayBound";
  char fnam[200] ;
  // ------------------ BEGIN ---------------
  if ( (i >= MIN) && (i <= MAX) ) { return ; }
  concat_callfun_plus_fnam(callFun, fnam_local, fnam);
  sprintf(c1err,"%s = %d is outside valid range %d - %d \n", varName ,i, MIN, MAX);
  sprintf(c2err,"%s", comment);
  errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
  
  return;
} // end of checkArrayBound

void  checkArrayBound_(int *i, int *MIN, int *MAX, 
		       char *varName, char *comment, char *funName) {
  checkArrayBound(*i,*MIN,*MAX, varName, comment, funName) ;
}


// ******************************************************
void read_VARNAMES_KEYS(FILE *fp, int MXVAR, int NVAR_SKIP, char *callFun, 
			int *NVAR, int *NKEY,
			int *UNIQUE, char **VARNAMES ) {

  // Mar 2019
  // Read file (*fp) and return information about "VARNAMES: <varList>"
  // Checks for multiple VARNAMES keys that can appear in some maps.
  //
  // Inputs
  //   fp      : file pointer to read
  //    MXVAR  : max number of variables to return after VARNAMES keys.
  //    NVAR_SKIP : number of variables to skip:
  //          postive  -> remove from end of list
  //          negative -> remove from start of list
  //  *callFun : name of calling function; for error message only
  //
  // Output:
  //   *NVAR     : total number of variables after all VARNAMES keys
  //   *NKEY     : total number of VARNAMES keys found
  //   *UNIQUE   : for each variable, 1=> unique, 0=> duplicate from previous
  //  **VARNAMES : list of all variables (0 to *NVAR-1)
  //
  // Jun 12 2020: new option for NVAR_SKIP < 0 -> skip first var(s).
  // Jul 13 2020: avoid storing duplicate var names
  // Mar 27 2026: skip contents after commentchar

  int  NVAR_STORE = 0, NKEY_LOCAL = 0 ;
  int  FOUND_VARNAMES, ivar, ivar_start, ivar_end, ivar2, NVAR_TMP ;
  int  IVAR_EXIST, LDMP = 0 ;
  char c_get[60], LINE[100], tmpName[60], *fg = NULL ;

  char fnam[200] ;
  concat_callfun_plus_fnam(callFun, "read_VARNAMES_KEYS", fnam);

  // -------------- BEGIN ------------

  if ( LDMP ) { printf(" xxx %s: ---------- DUMP ------------ \n", fnam);  }

  while( (fscanf(fp, "%s", c_get )) != EOF) {

    if ( commentchar(c_get) ) { fg=fgets(LINE, 100, fp); continue; } // Mar 2026

    FOUND_VARNAMES = ( strcmp(c_get,"VARNAMES:")==0 ) ;
    if ( FOUND_VARNAMES ) {
      NKEY_LOCAL++ ;
      fg = fgets(LINE, 100, fp ); // scoop up varnames
      NVAR_TMP  = store_PARSE_WORDS(MSKOPT_PARSE_WORDS_STRING,LINE, fnam);
      
      ivar_start = 0; ivar_end = NVAR_TMP;
      if ( NVAR_SKIP < 0 ) { ivar_start -= NVAR_SKIP; }
      if ( NVAR_SKIP > 0 ) { ivar_end   -= NVAR_SKIP; }

      if(LDMP) 	{ 
	printf(" xxx %s: NVAR_TMP=%d ivar[start,end]=%d,%d \n", 
	       fnam, NVAR_TMP, ivar_start, ivar_end);  fflush(stdout);
      }
		       
      for ( ivar=ivar_start; ivar < ivar_end; ivar++ ) {
	get_PARSE_WORD(0, ivar, tmpName, fnam );
	IVAR_EXIST = ivar_matchList(tmpName, NVAR_STORE, VARNAMES );
	if ( LDMP ) {
	  printf(" xxx %s: ivar=%d(%s) EXIST=%d  \n",
		 fnam, ivar, tmpName, IVAR_EXIST );
	}
	if ( NVAR_STORE < MXVAR  &&   IVAR_EXIST < 0 ) {
	  if(LDMP) {
	    printf(" xxx %s: \t LOAD VARNAMES[%d] = %s \n",
		   fnam, NVAR_STORE, tmpName); fflush(stdout);
	  }
	  sprintf(VARNAMES[NVAR_STORE], "%s", tmpName);
	  NVAR_STORE++ ; // summed overal all VARNAMES
	}

      }
    } // end FOUND_VARNAMES
  } // end while    



  if ( NVAR_STORE >= MXVAR ) {
    sprintf(c1err,"NVAR_STORE=%d exceeds MXVAR=%d", NVAR_STORE, MXVAR);
    sprintf(c2err,"VARNAMES[0]=%s", VARNAMES[0] );
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
  }

  // ------------------------------------
  // load output args
  *NVAR = NVAR_STORE ;
  *NKEY = NKEY_LOCAL ;

  // check which VARNAMES are unique
  char *NAME, *NAME2 ;
  for(ivar=0; ivar < NVAR_STORE; ivar++ ) {
    UNIQUE[ivar] = 1;
    NAME = VARNAMES[ivar] ;

    // loop over previous VARNAMES to check for duplicate
    for(ivar2=0; ivar2 < ivar; ivar2++ ) {
      NAME2 = VARNAMES[ivar2];
      if ( strcmp(NAME,NAME2) == 0 ) { UNIQUE[ivar]=0; } // duplicate
    }
  }

  (void)fg;

  return ;

} // end read_VARNAMES_KEYS

void read_YAML_VALS(char *fileName, char *keystring_list, char *key_stop, char *callFun, 
		    double *val_list ) {

  // Created Mar 2023 by R.Kessler
  // Open and read yaml file (fileName), read list of comma-sep keys
  // specified by keystring_list, and return list of double-precision values
  // in val_list. CallFun is for error messages.
  //
  // May 6 2026: stop reading when key_stop is reached (avoid reading very long file)

  int n_key, k ;
  char **key_list, c_get[MXWORDLINE_PARSE_WORDS];
  FILE *fp;

  char fnam[200] ;
  concat_callfun_plus_fnam(callFun, "read_YAML_VALS", fnam);

  // --------------- BEGIN -----------

  // parse keystring_list to get array of keys in key_list
  parse_commaSepList(callFun, keystring_list, 20,80, 
		     &n_key, &key_list);

  /* xxx
  printf(" xxx %s: keystring_list = %s \n", fnam, keystring_list );
  printf(" xxx %s: file = '%s' \n", fnam, fileName);
  printf(" xxx %s: n_key = %d \n", fnam, n_key);
  xxxxx */

  // add colon for each key, and init val_list
  for(k=0; k < n_key; k++ ) {
    if ( strstr(key_list[k],COLON) == NULL ) { strcat(key_list[k],COLON); }
    val_list[k] = -999.0 ;
  }

  // add colon for key_stop (if not already included)
  if ( strstr(key_stop,COLON) == NULL ) { strcat(key_stop,COLON) ; }

  fp = fopen(fileName,"rt");
  check_file_pointer(fp, fileName, "rt", fnam);

  int n_key_found = 0, fs ; (void)fs ;
  while( (fscanf(fp, "%s", c_get)) != EOF) {
    if ( strcmp(c_get,key_stop) == 0 ) { break; }
    for(k=0; k < n_key; k++ ) {
      if ( strcmp(key_list[k],c_get) == 0 ) {
	fs = fscanf(fp, "%le", &val_list[k] ) ;	
	//  printf(" xxx load %s (%d) = %f \n",  key_list[k], k, val_list[k]);
	fflush(stdout);
	n_key_found++ ;
      }
    } 
    if ( n_key_found == n_key ) { break; }
  }

  fclose(fp);
  for( k=0; k < n_key; k++ ) { free(key_list[k]) ; }
  free(key_list);
      
  return ;

} // end read_YAML_VALS


void read_yaml_vals__(char *fileName, char *key_list, char *key_stop, char *callFun,  
		      double *val_list ) {
  read_YAML_VALS(fileName, key_list, key_stop, callFun, val_list);
}


// **********************
void check_uniform_bins(int NBIN,double *VAL_ARRAY, char *comment_forAbort) {

  // July 2016: abort on non-uniform bin in *VAL array

  int i, j ;
  double VAL, VAL_LAST, DIF, DIF_LAST ;
  char fnam[] = "check_uniform_bins" ;

  // ------------ BEGIN ------------
  
  VAL_LAST = DIF_LAST = 0.0 ;
  for(i=0; i < NBIN; i++ ) {

    VAL = VAL_ARRAY[i];
    DIF = VAL - VAL_LAST ;

    if ( i > 1 && DIF != DIF_LAST ) {
      print_preAbort_banner(fnam);
      printf(" abort comment: %s \n", comment_forAbort);
      for(j=i-2; j < i+3; j++ ) {
	if ( j<0 || j >= NBIN ) { continue ; }
	printf("\t VAL_ARRAY[%d] = %f  (DIF=%f) \n", 
	       j, VAL_ARRAY[j], VAL_ARRAY[j]-VAL_ARRAY[j-1] );
      }
      sprintf(c1err,"Detected non-uniform grid (%s)", comment_forAbort);
      sprintf(c2err,"DIF=%f but DIF_LAST=%f", DIF, DIF_LAST);
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
    }

    VAL_LAST = VAL;
    DIF_LAST = DIF ;
  }
  
  return ;

} // end check_uniform_bins

// ******************************************************
void  check_magUndefined(double mag, char *varName, char *callFun) {

  // Created Jun 23 2016
  static char fnam_local[] = "check_magUndefined";
  char fnam[200] ;

  if ( mag == MAG_UNDEFINED ) {
    concat_callfun_plus_fnam(callFun, fnam_local, fnam);
    sprintf(c1err,"Undefined %s = %f", varName, mag);
    sprintf(c2err," " );
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );   
  }
}  // end check_magUndefined


// ******************************************************
void checkval_I(char *varname, int nval, int *iptr, int imin, int imax, char *callFun ) {

  // check that all iptr values are between imin and imax;
  // if not then abort. 
  // Jan 11 2017: isnan(ival) -> isnan ( float)ival )

  int i;
  int  ival ;

  static char fnam_local[] = "checkval_I";
  char fnam[200] ;

  // ----------------- BEGIN -----------------

  for ( i = 0; i < nval;  i++ ) {
    ival = iptr[i];
    
    if ( isnan( (float)ival ) ) {
      concat_callfun_plus_fnam(callFun, fnam_local, fnam);
      sprintf(c1err,"%s(item %d) = nan", varname, i );
      sprintf(c2err,"Expected  %i < %s < %i", imin, varname, imax );
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
    }

    if ( ival < imin || ival > imax  ) {
      concat_callfun_plus_fnam(callFun, fnam_local, fnam);
      sprintf(c1err,"%s(item %d) = %d fails bounds-check", varname, i, ival );
      sprintf(c2err,"Expected  %d < %s < %d", imin, varname, imax );
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
    }
  }

  return;
}  // end of checkval_I


void checkval_i__(char *varname, int *nval, int *iptr, int *imin, int *imax, char *callFun ) {
  checkval_I(varname, *nval, iptr, *imin, *imax, callFun) ;
}


// ******************************************************
void checkval_F(char *varname, int nval, float *fptr, float fmin, float fmax, char *callFun) {

  // check that all fptr values are between fmin and fmax;
  // if not then abort. 
  // Nov 2013: check for nan and rename function checkval -> checkval_F
  // May 27 2014: isnanf -> isnan (recommended by S. Rodney)

  int i;
  float val ;

  static char fnam_local[] = "checkval_F";
  char fnam[200] ;

  // ----------------- BEGIN -----------------

  for ( i = 0; i < nval;  i++ ) {
    val = fptr[i] ;
    
    if ( isnan(val) ) {
      concat_callfun_plus_fnam(callFun, fnam_local, fnam);
      sprintf(c1err,"%s(item %d) = nan", varname, i );
      sprintf(c2err,"Expected  %f < %s < %f", fmin, varname, fmax );
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
    }

    if ( val < fmin || val > fmax  ) {
      concat_callfun_plus_fnam(callFun, fnam_local, fnam);
      sprintf(c1err,"%s(item %d) = %f fails bounds-check", varname, i, val );
      sprintf(c2err,"Expected  %f < %s < %f", fmin, varname, fmax );
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
    }
  }

  return;

}  // end of checkval_F

// ******************************************************
void checkval_D(char *varname, int nval, 
		double *dptr, double dmin, double dmax, char *callFun ) {

  // check that all fptr values are between fmin and fmax;
  // if not then abort. 
  // Nov 2013: check for nan and rename function checkval -> checkval_F

  int i;
  double val ;

  static char fnam_local[] = "checkval_D";
  char fnam[200] ;

  // ----------------- BEGIN -----------------

  for ( i = 0; i < nval;  i++ ) {
    val = dptr[i];
    
    if ( isnan(val) ) {
      concat_callfun_plus_fnam(callFun, fnam_local, fnam);
      sprintf(c1err,"%s(item %d) = nan", varname, i );
      sprintf(c2err,"Expected  %f < %s < %f", dmin, varname, dmax );
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
    }

    if ( val < dmin || val > dmax  ) {
      concat_callfun_plus_fnam(callFun, fnam_local, fnam);
      sprintf(c1err,"%s(item %d) = %f fails bounds-check", varname, i, val );
      sprintf(c2err,"Expected  %f < %s < %f", dmin, varname, dmax );
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err ); 
    }
  }

  return;
}  // end of checkval_D

// ********************************
int landolt_ini__(int *opt, float *mag, float *kshift) {  
  // fortran wrapper
  int istat;
  istat = Landolt_ini(*opt, mag, kshift);
  return istat;
}

// ********************************
int Landolt_ini(
		int opt                // (I) BD17 or Vega
		,float *mag            // (I) primary mag  to store
		,float *kshift         // (I) shift k's for systematics
		) {

  // Read Landolt transformation parameters from file
  // and store primary mags in global var.
  // Landolt UBVRI,BX <=> 012345
  //
  // Jan 2, 2009: allow k_i values up to 1.0 instead of 0.1
  //              to allow for filter-adjustment tests that
  //              have larger color-transformations

  int   ifilt, k ;
  float kval, kerr,  magtmp ;
  char c_get[40], c_tmp[60], c_k[6], kfile[MXPATHLEN], kfile_full[2*MXPATHLEN+20]  ;
  FILE *fp;
  char fnam[] = "Landolt_ini" ;

  // --------- BEGIN -------------

  print_banner("INIT  BESSELL <=> LANDOLT  TRANSFORMATIONS" );

  // init color terms to crazy value.

  for ( k=0; k <= 4 ; k++ ) {
    LANDOLT_COLOR_VALUE[k] = 0.0 ;
    LANDOLT_COLOR_ERROR[k] = 0.0 ;
  }

  // store mag in global array

  printf("   UBVRI,BX offsets: ");
  for ( ifilt=0; ifilt < NFILT_LANDOLT; ifilt++ ) {
    magtmp  = mag[ifilt] ;
    LANDOLT_MAGPRIMARY[ifilt] = (double)magtmp ;
    printf(" %7.3f", magtmp );
  }
  printf("\n\n"); fflush(stdout);

  if ( opt == 0 ) 
    { goto PRINT_COLOR_TERMS ; }
  else if ( opt < 4 ) 
    { sprintf(kfile, "LANDOLT_COLOR_TERMS_BD17.DAT" ); }
  else
    { sprintf(kfile, "LANDOLT_COLOR_TERMS_VEGA.DAT" ); }


  // read color terms from file
  // First try opening file in user dir ;
  // if not there than open official file in $SNDATA_ROOT.

  sprintf(c_tmp,"Ready to read Landolt color terms from");

  if ( (fp = fopen(kfile, "rt")) != NULL ) {
    printf("   %s user k-file: \n   %s \n", c_tmp, kfile );
    goto READ_KFILE ;
  }

  sprintf( PATH_SNDATA_ROOT, "%s", getenv("SNDATA_ROOT") );
  sprintf(kfile_full,"%s/filters/Landolt/%s",  PATH_SNDATA_ROOT, kfile );

  if ( (fp = fopen(kfile_full, "rt"))==NULL ) {
    sprintf(c1err,"Cannot open Landolt color file:" );
    strncpy(c2err, kfile_full, 180); c2err[180] = '\0' ;
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
    fclose(fp); 
  }

  printf("   %s default k-file: \n   %s \n", c_tmp, kfile_full );

 READ_KFILE:

  while( fscanf(fp,"%s", c_get )!= EOF ) {

    for ( k=0; k <= 4; k++ ) {
      sprintf(c_k, "k%d:", k );
      if ( strcmp(c_get,c_k) == 0 ) {

	readfloat(fp, 1, &kval );
	LANDOLT_COLOR_VALUE[k] = (double)kval + *(kshift+k);

	readchar(fp, c_tmp);  // skip over '+-' symbol

	readfloat(fp, 1, &kerr );
	LANDOLT_COLOR_ERROR[k] = (double)kerr ;

      }
    }
  } // end of fscanf loop


  fclose(fp);


  // print color terms k0 - k4

 PRINT_COLOR_TERMS:

  for ( k=0; k <=4 ; k++ ) {
    kval = LANDOLT_COLOR_VALUE[k] ;
    kerr = LANDOLT_COLOR_ERROR[k] ;

    printf("\t   k%d = %6.3f +- %6.3f \n", k, kval, kerr ) ;

    if ( fabsf(kval) > 1.0 ) {
      sprintf(c1err,"k%d has invalid value above", k);
      errmsg(SEV_FATAL, 0, fnam, c1err, BLANK_STRING );
    }
  }

  printf("\t   U(reported) -> [UX - BX + B]_(synthetic) \n");


  return SUCCESS;

}  // end 


/**********************************************
  SALT-II color correction formula
**********************************************/


// ********************************
// fortran wrapper
int landolt_convert__(int *opt, double *mag_in, double *mag_out) {
  int istat ;
  istat = Landolt_convert(*opt, mag_in, mag_out);
  return istat ;
}

// ********************************
int Landolt_convert(int opt, double *mag_in, double *mag_out) {

  /*****
   Created Mar 11, 2007 by R.Kessler

   opt = +1 : *mag_in  = synthetic Bessell UBVRI,BX
              *mag_out = reported  Landolt UBVRI 

   opt = -1 : *mag_in  = reported  Landolt UBVRI, BX-B
              *mag_out = synthetic Bessell UBVRI, BX

         (but note that reported U is (UX - BX + B)_synth

  ******/

  int ifilt;
  double k0, k1, k2, k3, k4 ;

  int off_U  = 0 ;
  int off_B  = 1 ;
  int off_V  = 2 ;
  int off_R  = 3 ;
  int off_I  = 4 ;
  int off_BX = 5 ;

  double del, delref;
  double DEL_V, DEL_BV, DEL_UBX, DEL_VR, DEL_RI;
  double Vout, Utmp, DEL_BXB ;

  // ------------ BEGIN ----------------

  // init *mag_out
  for ( ifilt=0; ifilt < NFILT_LANDOLT ; ifilt++ ) 
    { mag_out[ifilt] = -99.0 ;  }

  k0 = LANDOLT_COLOR_VALUE[0] ;
  k1 = LANDOLT_COLOR_VALUE[1] ;
  k2 = LANDOLT_COLOR_VALUE[2] ;
  k3 = LANDOLT_COLOR_VALUE[3] ;
  k4 = LANDOLT_COLOR_VALUE[4] ;

  // apply magdif array

  if ( opt > 0 ) {  // convert Bessell -> Landolt
    del    = mag_in[off_B]  - mag_in[off_V];
    delref = LANDOLT_MAGPRIMARY[off_B] - LANDOLT_MAGPRIMARY[off_V] ;
    DEL_V  = k0*(del-delref);
    DEL_BV = k1 * (del-delref);

    del     = mag_in[off_U]  - mag_in[off_BX];
    delref  = LANDOLT_MAGPRIMARY[off_U] - LANDOLT_MAGPRIMARY[off_BX] ;
    DEL_UBX = k2 * (del-delref);

    del     = mag_in[off_V]  - mag_in[off_R];
    delref  = LANDOLT_MAGPRIMARY[off_V] - LANDOLT_MAGPRIMARY[off_R] ;
    DEL_VR  = k3 * (del-delref);

    del     = mag_in[off_R]    - mag_in[off_I];
    delref  = LANDOLT_MAGPRIMARY[off_R] - LANDOLT_MAGPRIMARY[off_I] ;
    DEL_RI  = k4 * (del-delref);

    mag_out[off_V] = mag_in[off_V] + DEL_V ;
    mag_out[off_B] = mag_in[off_B] + DEL_V + DEL_BV ;
    mag_out[off_R] = mag_in[off_R] + DEL_V - DEL_VR ;
    mag_out[off_I] = mag_in[off_I] + DEL_V - DEL_VR - DEL_RI ;

    mag_out[off_U] = mag_in[off_U] - mag_in[off_BX] + mag_in[off_B]
				  + DEL_V + DEL_BV + DEL_UBX ;
  } 

  else if ( opt < 0 ) {  // convert Landolt -> Bessell

    del    = mag_in[off_B]       - mag_in[off_V] ;
    delref = LANDOLT_MAGPRIMARY[off_B] - LANDOLT_MAGPRIMARY[off_V] ;
    DEL_BV = (del + k1*delref) / ( 1. + k1 ) ;  // (B-V)_Bess
    DEL_V  = k0 * (delref - DEL_BV );  // V_Bess - V_Land

    del    = mag_in[off_V]  - mag_in[off_R] ;
    delref = LANDOLT_MAGPRIMARY[off_V] - LANDOLT_MAGPRIMARY[off_R] ;
    DEL_VR = (del + k3*delref) / ( 1. + k3 ) ;  // (V-R)_Bess

    del    = mag_in[off_R]    - mag_in[off_I] ;
    delref = LANDOLT_MAGPRIMARY[off_R] - LANDOLT_MAGPRIMARY[off_I] ;
    DEL_RI = (del + k4*delref) / ( 1. + k4 ) ;  // (R-I)_Bess

    del    = mag_in[off_U]   - mag_in[off_B] ;
    delref = LANDOLT_MAGPRIMARY[off_U] - LANDOLT_MAGPRIMARY[off_B] ;
    DEL_UBX = (del + k2*delref) / ( 1. + k2 );   // (UX-BX)_Bess

    Vout = *(mag_in  + off_V) + DEL_V ;
    mag_out[off_V] = Vout ;
    mag_out[off_B] = Vout + DEL_BV ;
    mag_out[off_R] = Vout - DEL_VR ;
    mag_out[off_I] = mag_out[off_R] - DEL_RI ;

    Utmp = DEL_UBX + mag_out[off_B] ;  // reported U = UX-BX+B

    // to get synthetic U, add synthetic BX-B

    DEL_BXB = mag_in[off_BX] ;
    mag_out[off_U] = Utmp + DEL_BXB ;

    // BX = (BX-B)_in + B_out
    mag_out[off_BX] = DEL_BXB + mag_out[off_B];
  }

  return SUCCESS ; // add Aug 7 2014 to avoid compile warning.

}  // end of function Landolt_convert



// *************************************
float edgedist ( float X, float Y, int NXPIX, int NYPIX ) {

  float XX, YY, DX, DY, DMIN;

  XX = (float)NXPIX - X;
  YY = (float)NYPIX - Y;      

  // take min by brute force since fminf does not work ???
  if ( X < XX ) DX = X; else DX = XX;
  if ( Y < YY ) DY = Y; else DY = YY;

  if ( DX < DY ) DMIN = DX; else DMIN = DY;

  return DMIN ;

} // end of edgedist


// ==================================
void find_pathfile(char *fileName, char *PATH_LIST, char *FILENAME, char *funCall){

  // Created Sep 28 2020
  // For input *fileName, check if it exists in CWD, or in any
  // path in (space-separated) PATH_LIST.
  // Return FILENAME that includes full path (if needed).
  // Abort if file not found.
  //
  // Apr 29 2026: use malloc_strlist

  // ------------ BEGIN ----------------

#define MXPATH_CHECK 4

  struct stat statbuf, statbuf_gz;
  bool FOUNDIT = false;
  int  jstat=0, jstat_gz=0, ipath, NPATH ;
  float fmem = 0.0 ;  (void)fmem;
  char *path, **PATH, sepKey[] = " ";  
  char  tmpName[MXPATHLEN], tmpName_gz[MXPATHLEN+10] ;
  char fnam[] = "find_pathfile";
  // ------------- BEGIN -----------

  fmem = malloc_strlist(+1, MXPATH_CHECK, MXPATHLEN, &PATH ); 

  splitString(PATH_LIST, sepKey, fnam, MXPATH_CHECK,
	       &NPATH, &PATH[1] ); // <== returned

  NPATH++;  // add +1 for 0th element = no path
 
  for ( ipath=0; ipath < NPATH; ipath++ ) {
    path = PATH[ipath] ;
    if ( strlen(path) == 0 ) 
      { sprintf(tmpName,"%s", fileName); }
    else
      { sprintf(tmpName,"%s/%s", path, fileName); }

    sprintf(tmpName_gz, "%s.gz", tmpName);
    jstat    = stat(tmpName,    &statbuf);    // returns 0 if file exists
    jstat_gz = stat(tmpName_gz, &statbuf_gz); // returns 0 if file exists

    if ( jstat==0 || jstat_gz==0 ) 
      { FOUNDIT = true ;   sprintf(FILENAME, "%s", tmpName);  break; }

  } // end ipath
  
  // - - - - - - - - - - 
  if ( !FOUNDIT ) {
    print_preAbort_banner(fnam);
    printf("   Called by function %s \n", funCall);
    printf("   jstat=%d jstat_gz=%d \n", jstat, jstat_gz);
    for ( ipath=1; ipath < NPATH; ipath++ ) 
      { printf("   File not in path: %s \n", PATH[ipath] ); }
    sprintf(c1err,"Could not find file in paths listed above:");
    sprintf(c2err,"fileName = '%s'", fileName);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);   
  }

  //  debugexit(fnam);

  // free memory
  fmem = malloc_strlist(-1, MXPATH_CHECK, MXPATHLEN, &PATH );


  return;
} // end find_pathfile

// ==================================
FILE *open_TEXTgz(char *FILENAME, const char *mode, int OPTMASK_NOFILE,
		  int *GZIPFLAG, char *callFun ) {

  // Dec 1 2017:
  // Shell to call fopen.
  // If mode is read, then check for gzipped file.
  // If both gzip and unzip file exist, wait 5 sec and
  // try again ... if both still exist then ABORT.
  // Return GZIPFLAG=1 if gzip file is opened
  //
  // Input OPTMASK_NOFILE:
  //    == 0  --> return if no file is found
  //    += 1  --> abort if no file is found
  //    += 2  --> try again after 5 seconds (allow for disk glitch)
  //
  // Mar 6 2019: replace zcat with 'gunzip -c' so that it works on Mac.
  // Dec 17 2021: add logic to wait 5 sec if file and file.gz both exist.
  //
  // Sep 16 2024:
  //  + pass OPTMASK_NOFILE
  //  + pass calling function *callFun for error or warning messages.
  //  + if 0 files found for full path (has leading slash), try again in 5 sec.
  //
  // Oct 29 2025: return fp=NULL if OPTMASK_NOFILE=0

  bool NOFILE_ABORT      = (OPTMASK_NOFILE & 1) > 0;
  bool NOFILE_TRY_AGAIN  = (OPTMASK_NOFILE & 2) > 0;
  bool NOFILE_RETURN     = (OPTMASK_NOFILE == 0 ) ; // return fp=NULL

  FILE *fp ;
  struct stat statbuf ;
  int istat_gzip, istat_unzip, LEN, N_ITER=0;
  char gzipFile[MXPATHLEN], unzipFile[MXPATHLEN];
  char cmd_zcat[2*MXPATHLEN] ;

  char fnam[200] ;
  concat_callfun_plus_fnam(callFun, "open_TEXTgz", fnam);
  // -------------- BEGIN ------------

 START:

  N_ITER++ ;
  *GZIPFLAG = 0 ;

  // for reading, check for gz file
  if ( strstr(mode,"r") != NULL ) {

    if ( strstr(FILENAME,".gz") != NULL )  { 
      // .gz file name passed as argument
      LEN = strlen(FILENAME);
      sprintf(gzipFile,   "%s", FILENAME); 
      sprintf(unzipFile,  "%s", FILENAME);
      unzipFile[LEN-3] = 0 ; // remove .gz extension
    } 
    else {
      // check for .gz file if not given
      sprintf(gzipFile,  "%s.gz", FILENAME);
      sprintf(unzipFile, "%s",    FILENAME);
    } 

    istat_gzip  = stat(gzipFile,  &statbuf) ;
    istat_unzip = stat(unzipFile, &statbuf) ;

    //    printf(" xxx ------------------------------- \n");
    //    printf(" xxx istat=%3d for '%s' \n", istat_gzip,  gzipFile);
    //    printf(" xxx istat=%3d for '%s' \n", istat_unzip, unzipFile);

    bool FOUND_2FILES = ( istat_gzip == 0  &&  istat_unzip == 0 );
    bool FOUND_0FILES = ( istat_gzip != 0  &&  istat_unzip != 0 );    

    if ( FOUND_2FILES && N_ITER==1 ) { 
      printf("\n WARNING(%s): Found gzip and unzip file for \n"
	     "\t %s\n"
	     "\t ... callFun=%s ... try again in 5 sec ... \n",
	     fnam, unzipFile, callFun);
      fflush(stdout);      sleep(5.0);       goto START;    
    }

    if ( FOUND_0FILES && N_ITER == 1 && NOFILE_TRY_AGAIN ) {
      printf("\n WARNING(%s): Could not find gzip or unzip file:  \n"
	     "\t %s\n"
	     "\t (callFun=%s   istat_gzip = %d    istat_unzip=%d)\n"
	     "\t ... try again in 5 sec ... \n",
	     fnam, unzipFile, callFun, istat_gzip, istat_unzip);
      fflush(stdout);      sleep(5.0);       goto START;    
    }
    
    
    if ( FOUND_2FILES ) {
      print_preAbort_banner(fnam);
      printf("  Found %s \n", gzipFile );
      printf("  Found %s \n", unzipFile );
      sprintf(c1err, "Found gzipped and unzipped file."); 
      sprintf(c2err, "Cannot open both files.");
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
    }

    if ( FOUND_0FILES && NOFILE_ABORT ) {
      sprintf(c1err, "Cannot open unzip or gzip file for:");
      sprintf(c2err, "%.*s", MXCHAR_MSGERR, unzipFile);
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
    }
    
    if ( FOUND_0FILES && NOFILE_RETURN ) { return(NULL);  } // Oct 29 2025

    if ( istat_gzip == 0 ) {
      sprintf(cmd_zcat, "gunzip -c %s", gzipFile);
      fp = popen(cmd_zcat,"r");
      *GZIPFLAG = 1 ;
      return(fp);
    }
  }

  // if we get here, do regular text open
  fp = fopen(FILENAME,mode);

  return(fp);

} // end open_TEXTgz

void rewind_and_purge(FILE *fp) {

  // Created Feb 24 2026 (for SALT2mu/D2D)

  rewind(fp);  // rewind to top of file

  int fd = fileno(fp);
  int istat = ftruncate(fd, 0); // delete contents of file, but do not close it
  (void)istat;
}

// =====================================
FILE *snana_rewind(FILE *fp, char *FILENAME, int GZIPFLAG) {

  // Dec 6 2026: return FILE pointer; caller MUST use returned pointer
  // (for gzip file, fp is re-opened and old fp is invalid).

  int gzipFlag ;
  char fnam[] = "snana_rewind" ;

  // --------------- BEGIN ----------------

  //  printf(" xxx %s: rewind %s \n", fnam, FILENAME); fflush(stdout);

  if ( GZIPFLAG == 0 ) {
    rewind(fp);
  }
  else {
    // cannot rewind popen for gz file; must close and re-open
    int istat = pclose(fp);
    if ( istat == -1 ) {
      sprintf(c1err,"pclose Error = -1 for file=");
      sprintf(c2err,"%s", FILENAME);
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
    }
    fp = open_TEXTgz(FILENAME, "rt", 0, &gzipFlag, fnam );
    if ( fp == NULL ) {
      sprintf(c1err,"Could not re-open file after pclose:");
      sprintf(c2err,"%s", FILENAME);
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
    }
  }

  return fp ;

} // end snana_rewind

// =====================================
void snana_close(FILE *fp, char *FILENAME, int GZIPFLAG) {

  // Created Jul 3 2026
  char fnam[] = "snana_close" ;

  // --------------- BEGIN ----------------

  if ( GZIPFLAG == 0 ) {
    printf("   CLOSE regular text file: %s \n", FILENAME);
    fclose(fp);
  }
  else {
    // close gzipped file
    int istat = pclose(fp);
    printf("   CLOSE gzipped text file (istat=%d): %s \n", istat, FILENAME);

    if ( istat == -1 ) {
      sprintf(c1err,"pclose Error = -1 for file=");
      sprintf(c2err,"%s", FILENAME);
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
    }
  }

  fflush(stdout);

  return;

} // end snana_close


// *************************************************
FILE *snana_openTextFile (int OPTMASK, char *PATH_LIST, char *fileName, 
			  char *fullName, int *gzipFlag, char *callFun  ) {

  /* ----------------------------------------------
    Shell to open text file for reading.
    First search local directory; if file not found
    then search paths in [space-separated] PATH_LIST.
    The search priority is
      + current pwd
      + 1st path in PATH_LIST
      + 2nd path in PATH_LIST
    There is no warning or error if file exists in 
    multiple directories.

    This allows user to easily over-ride default
    with private version.

   Inputs
     + OPTMASK :
         += 1 -> verbose mode
         += 2 -> abort if DOCUMENTATION is not first string in file
         += 4 -> don't check for DOCUMENTATION

     + PATH_LIST   : optional space-separated list of paths to check
     + fileName    : name of file to option
   Outputs
     + fullName : full name of file, including path
     + gzipFlag : 1 if gzipped, 0 otherwise

   Function returns file pointer.

   Dec 29 2017: use open_TEXTgz to allow reading gzipped files.
   Jan 11 2018: add gzipFile output arg
   Mar 20 2019: padd vboseFlag to print comment to stdout
   Feb 01 2020: SNPATH -> PATH_LIST (space separated)
   Aug 26 2020: change vboseflag to more generic OPTMASK
   May 20 2021: OPTMASK +=4 -> don't check for DOCANA

  ----------------------------------------------- */

#define TEXTMODE_read "rt"
#define MXPATH_CHECK 4

  bool VBOSE          = ( (OPTMASK & OPENMASK_VERBOSE)        > 0 ) ;
  bool REQUIRE_DOCANA = ( (OPTMASK & OPENMASK_REQUIRE_DOCANA) > 0 ) ;
  bool IGNORE_DOCANA  = ( (OPTMASK & OPENMASK_IGNORE_DOCANA)  > 0 ) ;
  int ipath, NPATH ;
  bool IS_OPEN = false ;
  char **PATH, sepKey[]= " " ; 
  float fmem;  (void)fmem;
  FILE *fp ;

  char fnam[200];
  concat_callfun_plus_fnam(callFun, "snana_openTextFile", fnam);

  // --------------- BEGIN ----------------

  // First try current working directory

  sprintf(fullName, "%s", fileName );

  fp = open_TEXTgz(fullName,TEXTMODE_read, 0, gzipFlag, fnam );
  if ( fp != NULL ) {       
    if ( VBOSE )  { printf("\t Opened : %s \n", fullName ); }
    goto DONE ;
  } 

  // if we get here, try paths in PATH_LIST

  fmem = malloc_strlist(+1, MXPATH_CHECK, MXPATHLEN, &PATH );

  splitString(PATH_LIST, sepKey, fnam, MXPATH_CHECK,
	       &NPATH, PATH ); // <== returned

  for(ipath=0; ipath < NPATH; ipath++ ) {
    if ( IS_OPEN ) { continue ; }

    sprintf(fullName, "%s/%s", PATH[ipath],  fileName );
    fp = open_TEXTgz(fullName,TEXTMODE_read, 0, gzipFlag, fnam );

    if ( fp != NULL ) {
      IS_OPEN = true ;
      if ( VBOSE ) { printf("\t Opened : %s \n", fullName ); }
    }

  } // end ipath

  // free memory
  fmem = malloc_strlist(-1, MXPATH_CHECK, MXPATHLEN, &PATH );

 DONE:


  if  ( fp != NULL  && !IGNORE_DOCANA ) { 
    bool FOUND_DOCANA ;
    FOUND_DOCANA = check_openFile_docana(REQUIRE_DOCANA,fp,fullName); 

    // if we didn't find DOCANA key (and didn't abort), then need to
    // rewind in case that first alread-read key is needed later.
    // Note that rewind doesn't work for gzip files (?)
    if ( !FOUND_DOCANA && *gzipFlag == 0 ) 
      { fp = snana_rewind(fp, fullName, *gzipFlag); }
  }

  // return pointer regardless of status
  return fp ;

}  // end of snana_openTextFile

// ******************************************************
bool key_in_file(char *fileName, char *key, int nwd_check) {

  // Created Jun 2021
  // Return true of *key exists in *fileName, 
  // and it is among fist nwd_check words.

  int gzipFlag, nwd_read=0;
  bool found_key = false ;
  char c_get[MXPATHLEN];
  FILE *fp;
  char fnam[] = "key_in_file" ;
  
  // ------------- BEGIN -----------

  fp  = open_TEXTgz(fileName, "rt", 0, &gzipFlag, fnam);

  while( fscanf(fp,"%s", c_get )!= EOF ) {
    if ( strcmp(c_get,key) == 0 ) { found_key=true; break; }
    nwd_read++ ;
    if ( nwd_read > nwd_check ) { break; }
  }

  if ( gzipFlag ) { pclose(fp); }    else  { fclose(fp); }

  return found_key ;

} // end key_in_file

// ===============================================
int colnum_in_table(char *fileName, char *varName) {

  // Created Jun 25 2021
  // if "VARNAMES:" key exists among first nwd_check words,
  // search for *varname and return column number colnum, 
  // where colnum=0 for CID.
  //
  // ERROR codes:
  //   colnum = -1 => file does not exist
  //   colnun = -2 => VARNAMES key does not exist
  //   colnum = -3 => VARNAMES key exists, but *varname not found.
  //

  int colnum = -1;
  int nwd_check = 1000; // stop checking after this many words
  int gzipFlag, nvar, ivar, nwd_read=0;
  char KEY[] = "VARNAMES:" ;
  char c_get[MXPATHLEN], VARNAME_STRING[MXPATHLEN], *fg;
  FILE *fp;

  char fnam[] = "colnum_in_table" ;

  // ------------ BEGIN --------------

  fp  = open_TEXTgz(fileName, "rt", 0, &gzipFlag, fnam);

  colnum = -1;
  if ( !fp ) { return(colnum); }

  colnum = -2;
  while( fscanf(fp,"%s", c_get )!= EOF ) {

    if ( strcmp(c_get,KEY) == 0 ) { 
      colnum = -3;
      fg = fgets(VARNAME_STRING, MXPATHLEN, fp);
      (void)fg;

      nvar = store_PARSE_WORDS(MSKOPT_PARSE_WORDS_STRING,VARNAME_STRING, fnam);
      for(ivar=0; ivar < nvar; ivar++ ) {
	get_PARSE_WORD(0, ivar, c_get, fnam );
	if ( strcmp(varName,c_get) == 0 ) { colnum = ivar; }
      }
      break; 
    }

    nwd_read++ ;
    if ( nwd_read > nwd_check ) { break; }
  }

  if ( gzipFlag ) { pclose(fp); }  else  { fclose(fp); }


  return colnum ;

} // end colnum_in_table



// *************************************
bool check_openFile_docana(bool REQUIRE_DOCANA, FILE *fp, char *fileName) {
  // Created Aug 26 2020
  // For already open file (fp), abort if first word in file is not 
  // a DOCANA key.
  // A separate abort function is available to both C and fortran.
  //
  // Return FOUND_DOCANA logical
  //
  // Nov 18 2021; use fgets instead of fscanf
  // Nov 23 2021: back to simpler fscanf 
  
  int fs; (void)fs;
  char key[60] ;
  bool FOUND_DOCANA ;
  //  char fnam[] = "check_openFile_docana";
  // ------------- BEGIN --------

  fs = fscanf(fp,"%s",key); 
  FOUND_DOCANA = (strcmp(key,KEYNAME_DOCANA_REQUIRED) == 0 );

  if ( !FOUND_DOCANA ) 
    { react_missing_docana(REQUIRE_DOCANA,fileName); }

  return FOUND_DOCANA ;

} // end check_openFile_docana



// *************************************
void check_file_docana(int optmask, char *fileName) {

  // Created Aug 26 2020
  // Open and read first line of fileName; if not DOCANA key 
  // then abort or give warning based on input optmask.
  // A separate abort function is available to both C and fortran.
  //
  // Input 
  //    optmask & 1 -> abort if no DOCANA; else give warning.
  //
  // Sep 14 2022: key[60] -> key[300] to avoid overwrite of memory

  int MSKOPT   = MSKOPT_PARSE_WORDS_FILE + MSKOPT_PARSE_WORDS_FIRSTLINE ;
  bool REQUIRE = ( (optmask & 1) > 0 ) ;
  bool FOUND_DOCANA = false ;
  int  langFlag=0, iwd, NWD;
  char key[300];
  char fnam[] = "check_file_docana";
  // ------------- BEGIN --------

  NWD = store_PARSE_WORDS(MSKOPT, fileName, fnam );

  for(iwd=0; iwd < NWD; iwd++ ) {
    get_PARSE_WORD(langFlag, iwd, key, fnam);
    if ( strcmp(key,KEYNAME_DOCANA_REQUIRED)==0 ) 
      { FOUND_DOCANA = true; }
  }

  if ( !FOUND_DOCANA )  { react_missing_docana(REQUIRE,fileName); }

  return;
} // end check_file_docana

void abort_bad_input(char *key, char *word, int iArg, char *callFun) {
  sprintf(c1err,"Could not read arg[%d] = '%s'", iArg, word);
  sprintf(c2err,"for KEY = %s (check N_arg after input key)", key );
  errmsg(SEV_FATAL, 0, callFun, c1err, c2err ) ;
} // end abort_bad_input

void abort_on_string_tooLong(char *string, int MXLEN, char *PARNAME_MXLEN, char *callFun) {

  int len = strlen(string);

  char fnam[200];
  concat_callfun_plus_fnam(callFun, "abort_on_string_tooLong", fnam);

  // --------- BEGIN ---------
  if ( len  >= MXLEN ) {
    sprintf(c1err,"len(%s)=%d exceeds %s=%d",
	    string, len, PARNAME_MXLEN, MXLEN);
    sprintf(c2err,"Check %s in SNANA code.", PARNAME_MXLEN );
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ) ;
  }
  
} // end abort_on_string_tooLong

void react_missing_docana(bool REQUIRE_DOCANA, char *fileName) {
  // Calling function has already determined that DOCANA is missing;
  // here, either abort or give warning based on REQUIRE_DOCANA.
  // 
  bool GIVE_WARNING = !REQUIRE_DOCANA ;
  char fnam[] = "react_missing_docana" ;

  if ( REQUIRE_DOCANA ) { print_preAbort_banner(fnam); }

  // always print this stuff on missing DOCANA
  printf("\n");

  if ( GIVE_WARNING ) 
    { printf("\t ***** DOCANA WARNING ******* \n"); }
  printf("  Missing required '%s'  key in \n", KEYNAME_DOCANA_REQUIRED);
  printf("    %s \n", fileName);
  printf("  See DOCANA examples with linux command: \n");
  printf("    grep -R DOCUMENTATION_END $SNDATA_ROOT \n") ;
  printf("  File must begin with 'DOCUMENTATION:' key\n");
  printf("\n");

  if( REQUIRE_DOCANA ) {
    sprintf(c1err,"See DOCANA error above. Must add DOCUMENTATION block to");
    sprintf(c2err,"%.*s", MXCHAR_MSGERR, fileName );
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err ) ;
  }

}   // end react_missing_docana

void react_missing_docana__(bool *REQUIRE_DOCANA, char *fileName) 
{ react_missing_docana(*REQUIRE_DOCANA,fileName); }
void check_file_docana__(int *optmask, char *fileName) 
{ check_file_docana(*optmask, fileName); }


// **********************************
void abort_docana_tooLong(char *fileName, char *callFun) {
  sprintf(c1err,"Could not find %s",  KEYNAME2_DOCANA_REQUIRED);
  sprintf(c2err,"in %s", fileName );
  errmsg(SEV_FATAL, 0, callFun, c1err, c2err ) ;
} // end abort_docana_tooLong

// *****************************************************
void abort_openTextFile(char *keyName, char *PATH_LIST,
                        char *fileName, char *funCall) {

  // if *snana_openTextFile returns NULL pointer, call this
  // function to print error info and abort. Main thing is
  // to print out all directories that were checked from
  // current dir and PATH_LIST.
  //
  // Apr 29 2026: use malloc_strlist

  int NPATH, ipath;
  char **PATH, *BUF, sepKey[] = " " ;
  float fmem;  (void)fmem;

  char fnam[200];
  concat_callfun_plus_fnam(funCall, "abort_openTextFile", fnam);

  // -------------- BEGIN ----------------
  print_preAbort_banner(fnam);

  fmem = malloc_strlist(+1, MXPATH_CHECK, MXPATHLEN, &PATH );


  // first path is current working dir
  BUF = getcwd(PATH[0],MXPATHLEN);  (void)BUF;

  // split string to get other paths
  splitString(PATH_LIST, sepKey, fnam, MXPATH_CHECK,
	      &NPATH, &PATH[1] ); // <== returned
  
  printf("\n  The following paths were checked for input file read from"
	 "\n  %s: %s \n", keyName, fileName);
  for(ipath=0; ipath <= NPATH; ipath++ ) 
    { printf("     %s \n", PATH[ipath] );   }

  sprintf(c1err,"Could not find '%s' input file:", keyName );
  sprintf(c2err,"%s  (see preAbort info above)", fileName);
  errmsg(SEV_FATAL, 0, fnam, c1err, c2err );

  // free memory
  fmem = malloc_strlist(-1, MXPATH_CHECK, MXPATHLEN, &PATH );  
  return ;

} // end abort_openTextFile

// ***************************
int INTFILTER ( char *cfilt ) {

  // returns absolute filter index  for string *cfilt
  // Oct 29 2019: use last char of cfilt to work with arbitrary string

  // Apr 2026: compare chars directly (no sprintf/strcmp) for speed

  int  len = strlen(cfilt);
  int  itmp;
  char c1;
  //---------- BEGIN ----------------

  if ( len == 0 ) { return(0); }   // avoid reading cfilt[-1]

  c1 = cfilt[len-1];
  for ( itmp=0; itmp < MXFILTINDX; itmp++ ) {
    if ( FILTERSTRING[itmp] == c1 ) { return(itmp); }
  }

  return(0);
} // end of INTFILTER



// *****************************************************
int wr_filtband_int ( 
		     FILE *fp        // write to this  *fp
		     ,char *keyword  //keyword before integers
		     ,int NINT       // number of integers to write
		     ,int *iptr      // pointer to first integer
		     ,char *comment  // comment after integers
		     ,int opt        // 0=> header format; 1=> BAND format
		     ) {

  int i;

  // ------------- BEGIN -----------

  if ( opt == 1 ) {
    fprintf(fp,"  %16s  ", keyword);

    for ( i = 0; i < NINT ; i++ ) 
      fprintf(fp, "%8d ", *(iptr+i) );
  }
  else {
    fprintf(fp,"%s  ", keyword);

    for ( i = 0; i < NINT ; i++ ) 
      fprintf(fp, "%4d ", *(iptr+i) );
  }

  fprintf(fp," %s \n" , comment ) ;

  return(0); // added Aug 7 2014 to avoid compile warning

} // end of wr_filtband_int


// *****************************************************
int wr_filtband_float(
		      FILE *fp 
		      ,char *keyword  // keyword
		      ,int NFLOAT     // number of floats to write
		      ,float *fptr    // point to 1st float
		      ,char *comment  // comment after floats
		      ,int idec       // number of digits after decimal
     ) {

  int i;

  // ---------------- BEGIN --------------


  if ( idec > 0 ) 
    fprintf(fp,"  %16s  ", keyword  ) ;  // for epoch
  else
    fprintf(fp,"%20s", keyword  ) ;  // for header

  for ( i=0; i<NFLOAT; i++ ) {
    if ( idec == 2 ) 
      fprintf(fp,"%8.2f ", *(fptr+i) );
    else if ( idec == 3 ) 
      fprintf(fp,"%8.3f ", *(fptr+i) );
    else if ( idec == 4 ) 
      fprintf(fp,"%8.4f ", *(fptr+i) );
    else if ( idec == 5 ) 
      fprintf(fp,"%8.5f ", *(fptr+i) );

    else if ( idec < 0  ) 
      fprintf(fp,"%6.1f ", *(fptr+i) );
  }

  fprintf(fp," %s \n" , comment ) ;

  return(0); // add Aug 7 2014 to avoid compile warnings.

} // end of wr_filtband_float


void check_malloc_pointer(void *ptr, char *varname, char *callFun) {

  // Created Aug 4 by R.Kessler after Claude nagged me about not checking 
  // malloc pointers.

  static char fnam_local[] = "check_malloc_pointer";
  char fnam[200];

  if ( ptr == NULL ) {
    concat_callfun_plus_fnam(callFun, fnam_local, fnam);
    sprintf(c1err,"Invalid malloc pointer for varname = '%s'", varname);
    sprintf(c2err,"Check function %s", callFun);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err); 
  }
  return;

} // end check_malloc_pointer

void check_file_pointer(FILE *fp, char *file_name, char *mode, char *callFun) {

  // Created Jul 26 by R.Kessler after Claude nagged me about not checking 
  // file pointers following some of the fopen calls.
  
  static char fnam_local[] = "check_file_pointer";
  char fnam[200];

  if ( fp == NULL ) {
    concat_callfun_plus_fnam(callFun, fnam_local, fnam);
    sprintf(c1err,"Unable to open file with mode = %s", mode);
    sprintf(c2err,"Check '%s'", file_name);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err); 
  }
  return;

} // end check_file_pointer

// *********************************************************
void check_EOF(FILE *fp, char *file_name, char *fun_name, int nline_read) {

  // Created Dec 3 2021 by R.Kessler
  // if feof(fp) is True, return with no comment.
  // if !feof(fp), abort on error that EOF was not reached.
  // Initial motivation is to better identify file-read
  // errors on cori.

  int ieof = feof(fp);
  int ierr = ferror(fp);
  char fnam[] = "check_EOF" ;

  // ---------- BEGIN -----------

  if ( ierr == 0 ) { return; }

  print_preAbort_banner(fnam);
  printf("   EOF failed for: \n");
  printf("    file name: %s\n", file_name);
  printf("    from function: %s\n", fun_name);
  printf("    after reading %d lines. \n", nline_read);

  printf("    feof(fp)   = %d \n", ieof );
  printf("    ferror(fp) = %d \n", ierr );

  sprintf(c1err,"File reading ended without reaching EOF;");
  sprintf(c2err,"Check file-system or if file was altered during read.");
  errmsg(SEV_FATAL, 0, fnam, c1err, c2err); 

  return;

} // end check_EOF


// ***********************************
void check_argv(void) {

  // ABORT if there are un-used command-line args
  // (to catch mis-typed commands)

  int NBAD, i ;
  char fnam[] = "check_argv";

  // ----------- BEGIN ---------

  NBAD = 0;
  for ( i = 1 ; i < NARGV_LIST; i++ ) {
    if ( USE_ARGV_LIST[i] == 0 ) {
      NBAD++ ;
      if ( NBAD == 1 ) printf("  CHECK_ARGV ERRORS: \n" );

      printf(" \t ERROR: detected un-used command-line arg: %s \n", 
	     ARGV_LIST[i]);
    }
  }

  if ( NBAD > 0 ) {
    sprintf(c1err,"%d invalid/unknown command line arg(s)", NBAD);
    sprintf(c2err,"Check all %d command-line args", NARGV_LIST );
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
  }

} // end check_argv

void check_arg_len(char *keyName, char *arg, int MXLEN) {
  char fnam[] = "check_arg_len";
  int LEN = strlen(arg);
  if ( LEN >= MXLEN ) {
    sprintf(c1err,"len(%s) = %d exceeds bound of %d", keyName, LEN, MXLEN);
    sprintf(c2err,"Shorten arg, or increase array bound.");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
  }
} // end check_argLen
 
// *******************************************************
void parse_err ( char *inFile, int NEWMJD, char *keyword ) {
  // print standard error message for parsing.
  // errmsg called with ABORT flag !
  char fnam[] = "parse_err" ;
  sprintf(c1err,"Problem parsing %s", inFile );
  sprintf(c2err,"Check NEWMJD-Epoch %d, keyword '%s' ", NEWMJD, keyword);
  errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
}

// *********************************************************
void  legacyInput_abort(char *callFun, char *type, char *legacyName, char *newName) {

  // Inputs:
  //   callFun      : name of calling function
  //   type         ; description of what is obsolete; e.g. "key" or "arg"
  //   legacyName   : name of thing (key or arg) that is obsolete
  //   newName      : if null, there is no replacement; else tell user to use this name
  //
  // May 2025: add *type input = "key" or "arg" or "whatever is obsolete

  //  char fnam[] = "legacyInput_abort" ;

  // ----------- BEGIN ----------

  if ( strlen(newName) > 0 ) {
    sprintf(c1err,"Legacy %s = '%s' is no longer valid.", type, legacyName);
    sprintf(c2err,"Use %s = '%s' instead .", type, newName );
    errmsg(SEV_FATAL, 0, callFun, c1err, c2err );
  }
  else {
    sprintf(c1err,"Legacy %s '%s' is no longer valid.", type, legacyName);
    sprintf(c2err,"Remove %s from file .", type  );
    errmsg(SEV_FATAL, 0, callFun, c1err, c2err );
  }

} // end legacyInpu_abort

// *********************************************************
void missingKey_ABORT(char *key, char *file, char *callFun) {
  // created Jan 2014
  char fnam[] = "missingKey_ABORT";
  sprintf(c1err,"%s could not find KEY='%s'", callFun, key);
  sprintf(c2err,"in file = %s", file);
  errmsg(SEV_FATAL, 0, fnam, c1err, c2err );

} // end of missingKey_ABORT

void tabs_ABORT(int NTAB, char *fileName, char *callFun) {
  char fnam[200];
  concat_callfun_plus_fnam(callFun, "tabs_ABORT", fnam);

  if ( NTAB > 0 ) {
    sprintf(c1err,"Found %d invalid tabs in file ", NTAB);
    sprintf(c2err,"%s", fileName);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }
} // end tabs_ABORT


void  concat_callfun_plus_fnam(char *callFun,char *fnam, char *fnam_concat)
{ sprintf(fnam_concat,"%s->%s", callFun, fnam); }


// ************************************************
void errmsg(
       int isev            /* (I) severity flag */
      ,int iprompt         /* (I) 1=>prompt user to continue */
      ,char *fnam          /* (I) name of function calling errmsg */
      ,char *msg1          /* (I) message to print           */
      ,char *msg2          /* (I) 2nd msg to print ("" => no 2nd msg) */
          ) 
/*************************************
   Created Jan 30, 2004  by R.S. Kessler.

   ABSTRACT:
      Print error message(s), and count no. of errors.
      Abort program if isevere == SEV_ABORT
        
   Dec 17 2019: re-structure a bit to prep for fortran use

*************************************/
{
  char c_severe[40];  // char string for serverity 
        /* ------- begin function execution ------- */
   switch ( isev )
     {
        case SEV_INFO  : sprintf(c_severe,"INFO");     break;
        case SEV_WARN  : sprintf(c_severe,"WARNING");  break;
        case SEV_ERROR : sprintf(c_severe,"ERROR");    break;
        case SEV_FATAL : sprintf(c_severe,"FATAL ERROR ABORT");  break;
     }
   if ( isev == SEV_FATAL ) {  madend(stdout,0); }
   // print severity and name of function
   printf(" %s called by %s\n", c_severe, fnam);
   // print each message
   if( strlen(msg1) > 0 ) { printf("   %s\n", msg1 ); }
   if( strlen(msg2) > 0 ) { printf("   %s\n", msg2 ); }
   printf("\n");   fflush(stdout);
   if( isev == SEV_FATAL ) { exit(EXIT_ERRCODE); }
   return ;

}   /* end of function "errmsg" */

void errmsg_( int *isev,int *iprompt, char *fnam, char *msg1, char *msg2 ) 
{  errmsg(*isev, *iprompt, fnam, msg1, msg2); }


// ************************************************
void errlog(
	    FILE *fp      // FP or stdout
	    ,int isev     // (I) severity flag
	    ,char *fnam   // (I) name of function calling errmsg
	    ,char *msg1   // (I) message to print 
	    ,char *msg2   // (I) 2nd msg to print
          ) 
/*************************************
   Created Jun 2021

   Same ass errmsg, except:
    + here fp is an argument to enable sending message to log file
    + remove obolete iprompt argument.

*************************************/
{
  char c_severe[40];  // char string for serverity 
  // ------- begin function execution ------- 
   switch ( isev )
     {
        case SEV_INFO  : sprintf(c_severe,"INFO");     break;
        case SEV_WARN  : sprintf(c_severe,"WARNING");  break;
        case SEV_ERROR : sprintf(c_severe,"ERROR");    break;
        case SEV_FATAL : sprintf(c_severe,"FATAL ERROR ABORT");  break;
     }
   if ( isev == SEV_FATAL ) {  madend(fp,0); }
   // print severity and name of function
   fprintf(fp, " %s called by %s\n", c_severe, fnam);
   // print each message
   if( strlen(msg1) > 0 ) { fprintf(fp,"   %s\n", msg1 ); }
   if( strlen(msg2) > 0 ) { fprintf(fp,"   %s\n", msg2 ); }
   fprintf(fp,"\n");   fflush(stdout);
   if( isev == SEV_FATAL ) { exit(EXIT_ERRCODE); }
   return ;

}   // end of function "errlog"

// ************************************************
void madend(FILE *fp, int flag) {

   char cmsg[40] = { "ABORT program on Fatal Error." };

   //   printf("\n");   printf("\n");
   fprintf(fp, "\n   `|```````|`    ");
   fprintf(fp, "\n   <| o\\ /o |>    ");
   fprintf(fp, "\n    | ' ; ' |     ");
   fprintf(fp, "\n    |  ___  |     %s ", cmsg);
   fprintf(fp, "\n    | |' '| |     ");
   fprintf(fp, "\n    | `---' |     ");
   fprintf(fp, "\n    \\_______/    ");
   fprintf(fp, "\n");

   fprintf(fp,"\n");   
   fflush(fp);

   if ( flag == 1 ) { exit(EXIT_ERRCODE); }

}    //  end of madend  


// ************************************************
void happyend(void) {
   fflush(stdout);
   printf("\n Program stopping gracefully. Bye. \n");
   exit(0);
}


void  print_preAbort_banner(char *fnam) {  
  printf("\n\n");
  printf("# ================================================ \n");
  printf("  PRE-ABORT DUMP from function %s : \n", fnam); 
  fflush(stdout);
}

void  print_preabort_banner__(char *fnam) 
{  print_preAbort_banner(fnam); }
 

// *************************************************
int read_genpoly(char *KEYNAME, char **WORDS, int order_legacy, 
		 GENPOLY_DEF *POLY) {

  // Created Sep 30 2020
  // Parse polynomial as either comma-sep or space sep; e.g,
  //
  //   1.01,0.3,0.04   # 2nd order, command sep
  //      or
  //   1.01 0.3 0.04   # same, but space sparated -> legacy
  //
  //   Comma sep can have any order, while space-sep is
  //   restricted to order_legacy passed as argument.
  //
  // Dec 21 2021: increase char arrays from len=60 to 200
  // Jun 27 2022: call init_GENPOLY(POLY)

  int  MEMD, nread, j, N=0;
  double *zpoly_legacy ;
  char first_word[200], cpoly[200] ;
  char fnam[] = "read_genpoly" ;

  // -------------- BEGIN -----------

  /*
  printf(" xxx %s: WORDS = %s %s %s   order=%d \n",
	 fnam, WORDS[0], WORDS[1], WORDS[2], order_legacy );
  */

  init_GENPOLY(POLY);

  sscanf(WORDS[N], "%s", first_word); N++ ;

  // if there is a comma, read comma-sep poly coefficients in one read
  if ( strstr(first_word,COMMA) ) {
    sprintf(cpoly, "%s", first_word);
  }
  else {
    // read zpoly_legacy as space-separated, and check that each
    // each coeff is indeed float and not a string
    cpoly[0] = 0;
    MEMD = (order_legacy+2)*sizeof(double);
    zpoly_legacy = (double*) malloc(MEMD);

    nread = sscanf(first_word, "%le", &zpoly_legacy[0]);
    catVarList_with_comma(cpoly,first_word); 

    for(j=1; j <= order_legacy; j++ ) { 
      nread = sscanf(WORDS[N], "%le", &zpoly_legacy[j] ); 
      if ( nread != 1 ) { abort_bad_input(KEYNAME,WORDS[N],j,fnam); }
      catVarList_with_comma(cpoly,WORDS[N]); 
      N++ ;
    }

    free(zpoly_legacy);
  }

  // parse POLY struct
  parse_GENPOLY(cpoly, KEYNAME, POLY, fnam);

  return N ;

} // end read_genpoly

// ************************************************
void readint(FILE *fp, int nint, int *list)   
/*****
   Created 7-feb-95 by R.Kessler

   ABSTRACT: 
     Read "nint" integers from configuration file, 
     and put in array "list." 

  Apr 2019: abort on reading string
*****/
{
    char c_get[80];
    int  i, itmp, istat, scanStat ;
    char fnam[] = "readint";

    for ( i=0; i<nint; i++) {
      scanStat = fscanf(fp,"%s",c_get);         // read next string 
      (void)scanStat;

      itmp     = NOINT  ;
      istat    = sscanf ( c_get, "%d", &itmp );
      (void)istat ;

      if ( itmp == NOINT ) {
	sprintf(c1err,"Could not read int from string='%s' ; ", c_get);
	sprintf(c2err,"reading item %d of %d items.", i+1, nint);
	errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
      }
      list[i] = itmp; // xxxx atoi(c_get);       // convert to int   
     }

}  // end of function "readint" 


// ************************************************
void readlong(FILE *fp, int nint, long long *list)   
/*****
   Created Feb 2015 by R.Kessler

   ABSTRACT: 
     Read "nint" long long integers from configuration file, 
     and put in array "list." 
*****/
{
    int  i, scanStat ;

    for ( i=0; i<nint; i++)
      {  scanStat = fscanf(fp,"%lld", &list[i] );  }

    (void)scanStat;

}  // end of function "readlong" 




// ************************************************
void readfloat(FILE *fp, int nint, float *list)   
/************* 
   Created 22-JAN-96 by A. Roodman
   From READINT

   ABSTRACT: 
     Read "nint" floats from configuration file, 
     and put in array "list." 

   April 2019: abort reading string by mistake.

***************/
{
    char c_get[80];
    int  i, scanStat, fstat ;
    float ftmp;
    char fnam[] = "readfloat";

    for ( i=0; i<nint; i++) {
      scanStat = fscanf(fp,"%s",c_get);         // read next string 
      (void)scanStat;

      ftmp     = NOFLOAT  ;
      fstat    = sscanf ( c_get, "%f", &ftmp );
      (void)fstat;
      if ( ftmp == NOFLOAT ) {
	sprintf(c1err,"Could not read float from string='%s' ; ", c_get);
	sprintf(c2err,"reading item %d of %d items.", i+1, nint);
	errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
      }
      list[i] = ftmp;
    }

}  // end of function "readfloat"


// ************************************************
void readdouble(FILE *fp, int nint, double *list)   
/************* 
   Feb 2009 R.Kessler
   ABSTRACT: 
     Read "nint" doubles from configuration file, 
     and put in array "list." 

  Apr 2019: abort reading string by mistake.

***************/
{
    char c_get[80];
    int  i,scanStat, dstat ;
    double dtmp;
    char fnam[] = "readdouble";

    for ( i=0; i<nint; i++) {
      scanStat = fscanf(fp,"%s",c_get);         // read next string 
      (void)scanStat;

      dtmp     = NODOUBLE ;
      dstat    = sscanf ( c_get, "%le", &dtmp );
      (void)dstat;

      if ( dtmp == NODOUBLE ) {
	sprintf(c1err,"Could not read double from string='%s' ; ", c_get);
	sprintf(c2err,"reading item %d of %d items.", i+1, nint);
	errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
      }

      list[i] = dtmp;
    }

}  // end of function "readdouble"




// ************************************************
void readchar(FILE *fp, char *clist)    
/*****
   Created 7-feb-95 by R.Kessler
   ABSTRACT: 
     Read next char. string from configuration file, 
     and put in the array "clist". 

******/
{
  int scanStat ;
  char fnam[] = "readchar";
  scanStat = fscanf(fp,"%s",clist);   // read next string 
  (void)scanStat;

  if ( clist[0] == '\t' ) {
    sprintf(c1err,"Invalid tab read in string '%s'", clist);
    sprintf(c2err,"Check file being read.");
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err );
  }

}  // end of function "readchar"


// ******************************************************
void print_full_command(FILE *fp, int argc, char** argv) {

  // print full command and also print snana version
  // that includes github tag+commit info

  int i;
  char snana_version[60];

  fprintf(fp,"\n Full command: ");
  for ( i=0; i < argc; i++ ) {  fprintf(fp,"%s ", argv[i] );  }
  fprintf(fp, "\n\n");

  get_SNANA_VERSION(snana_version);
  fprintf(fp," SNANA_VERSION: %s\n", snana_version);

  fprintf(fp,"\n\n");  
  fflush(fp);
}

// ************************************************
void print_banner (const char *banner ) {
  printf("\n ********************************************"
	 "********************** \n");
  printf("   %s  \n" , banner );   fflush(stdout);
}
void fprint_banner (FILE *FP, const char *banner ) {
  fprintf(FP, "\n ********************************************"
	 "********************** \n");
  fprintf(FP, "   %s  \n" , banner );   fflush(FP);
}

void debugexit(char *string) {
  printf("\n xxx DEBUG EXIT: %s \n", string);
  fflush(stdout);
  exit(1);
}


// ***************************************
void print_debug_malloc(int opt, char *fnam) {

  // print debug statement if |opt| > 1
  char what[12];

  if ( abs(opt) <= 1 ) { return; }
  if ( opt > 0 )
    { sprintf(what,"alloc"); }
  else
    { sprintf(what,"free"); }
  
  printf(" DEBUG_MALLOC-%s for %s\n", what, fnam);
  fflush(stdout);

}  // end print_debug_malloc  


float malloc_shortint2D(int opt, int LEN1, int LEN2, short int ***array2D ) {
  // Created Sep 2021
  // Malloc array2D[LEN1][LEN2]  (intended for LEN1=NSN, LEN2=NCLPAR)
  float f_MEMTOT = 0.0 ;
  long long MEMTOT=0, i1 ;
  int MEM1 = LEN1 * sizeof(short int*); 
  int MEM2 = LEN2 * sizeof(short int);
  char fnam[] = "malloc_shortint2D";
  // ----------- BEGIN -------------

  print_debug_malloc(opt,fnam);

  if ( opt > 0 ) {

    *array2D = (short int**) malloc(MEM1) ; MEMTOT += MEM1;
    for(i1=0; i1< LEN1; i1++ ) {
      (*array2D)[i1] = (short int*) malloc(MEM2) ; MEMTOT += MEM2;
    }

    f_MEMTOT = (float)(MEMTOT)/1.0E6;
    return(f_MEMTOT);
  } 
  else {  
    for(i1=0; i1 < LEN1; i1++ ) { free((*array2D)[i1]); }
    free(array2D[i1]) ;    
  }

  return(f_MEMTOT);
} // end malloc_shortint2D

float malloc_double2D(int opt, int LEN1, int LEN2, double ***array2D ) {
  // Created Jun 11 2019
  // Malloc array2D[LEN1][LEN2]  (intended for LEN1=NSN, LEN2=NCLPAR)
  // Functions return MB of memory allocated

  float f_MEMTOT = 0.0 ;
  long long MEMTOT=0, i1 ;
  int MEM1 = LEN1 * sizeof(double*); 
  int MEM2 = LEN2 * sizeof(double);
  char fnam[] = "malloc_double2D";

  // ----------- BEGIN -------------

  print_debug_malloc(opt,fnam);

  if ( opt > 0 ) {

    *array2D = (double**) malloc(MEM1) ; MEMTOT += MEM1;
    check_malloc_pointer(*array2D, "*array2D", fnam);

    for(i1=0; i1< LEN1; i1++ ) {
      (*array2D)[i1] = (double*) malloc(MEM2) ; MEMTOT += MEM2;
    }

    f_MEMTOT = (float)(MEMTOT)/1.0E6;
    return(f_MEMTOT);
  } 
  else {  
    for(i1=0; i1 < LEN1; i1++ ) 
      { free((*array2D)[i1]); }
    free(*array2D) ;    
  }


  return(f_MEMTOT);
}


float malloc_double2D_contiguous(int opt, int LEN1, int LEN2, double ***array2D ) {
  // GN - Nov 22 - modified version of malloc_double2D that ensures the entire 2D array is 
  // contiguous - the other version ensures that each row is contiguous but different rows 
  // are not contigous with each other
  float f_MEMTOT = 0.0 ;
  long long MEMTOT=0, i1 ;
  int MEM1 = LEN1 * sizeof(double *); 
  int MEM2 = LEN2 * sizeof(double);
  // ----------- BEGIN -------------

  if ( opt > 0 ) {
    // create 1D array of the total required length
    double *mem = malloc(LEN1 * LEN2 * sizeof(double));
    // create array of of double pointers 
    double **new = malloc(LEN1 * sizeof(double*)); 
    MEMTOT += MEM1;
    new[0] = mem; // point first double ptr to 1D array
    for(i1=1; i1< LEN1; i1++ ) {
      new[i1] = new[i1-1] + LEN2; // fix subsequent rows to be contiguous 
      MEMTOT += MEM2;
    }
    array2D[0] = new; //finally point array2D to this 
    f_MEMTOT = (float)(MEMTOT)/1.0E6;
    return(f_MEMTOT);
  } 
  else {  
    // I think it's possible to just free(array2D) now 
    for(i1=0; i1 < LEN1; i1++ ) { free((*array2D)[i1]); }
    free(array2D[i1]) ;    
  }
  return(f_MEMTOT);
}


float malloc_double3D(int opt, int LEN1, int LEN2, int LEN3, 
		      double ****array3D ) {
  // Created Jun 11 2019
  // Malloc array3D[LEN1][LEN2][LEN3] 
  //   (intended for LEN1=NSN, LEN2=MXa, LEN3=MXb)
  // Functions return MB of memory allocated

  float f_MEMTOT = 0.0 ;
  int MEMTOT=0, i1, i2 ;
  int MEM1 = LEN1 * sizeof(double**); 
  int MEM2 = LEN2 * sizeof(double*);
  int MEM3 = LEN3 * sizeof(double);
  char fnam[] = "malloc_double3D";
  // ----------- BEGIN -------------

  print_debug_malloc(opt,fnam);

  if ( opt > 0 ) {

    *array3D = (double***) malloc(MEM1) ; MEMTOT+=MEM1;
    for(i1=0; i1<LEN1; i1++ ) {
      (*array3D)[i1] = (double**) malloc(MEM2) ; MEMTOT+=MEM2;
      for(i2=0; i2<LEN2; i2++ ) {
	(*array3D)[i1][i2] = (double*) malloc(MEM3); MEMTOT+=MEM3;
      }
    }

    f_MEMTOT = (float)(MEMTOT)/1.0E6;
    return(f_MEMTOT);
  } 
  else {  
    for(i1=0; i1<MEM1; i1++ ) {
      for(i2=0; i2<LEN2; i2++ ) {  free( (*array3D)[i1][i2]); }
      free( (*array3D)[i1]) ;
    }
    free(array3D);
  }


  return(f_MEMTOT);

} // end malloc_double3D


float malloc_float3D(int opt, int LEN1, int LEN2, int LEN3, 
		      float ****array3D ) {
  // Created Jan 2021
  // Malloc array3D[LEN1][LEN2][LEN3] 

  float f_MEMTOT = 0.0 ;
  int MEMTOT=0, i1, i2 ;
  int MEM1 = LEN1 * sizeof(float**); 
  int MEM2 = LEN2 * sizeof(float*);
  int MEM3 = LEN3 * sizeof(float);
  char fnam[] = "malloc_float3D";
  // ----------- BEGIN -------------

  print_debug_malloc(opt,fnam);

  if ( opt > 0 ) {

    *array3D = (float***) malloc(MEM1) ; MEMTOT+=MEM1;
    check_malloc_pointer(*array3D, "*array3D", fnam);

    for(i1=0; i1<LEN1; i1++ ) {
      (*array3D)[i1] = (float**) malloc(MEM2) ; MEMTOT+=MEM2;
      for(i2=0; i2<LEN2; i2++ ) {
	(*array3D)[i1][i2] = (float*) malloc(MEM3); MEMTOT+=MEM3;
      }
    }

    f_MEMTOT = (float)(MEMTOT)/1.0E6;
    return(f_MEMTOT);
  } 
  else {  
    for(i1=0; i1<MEM1; i1++ ) {
      for(i2=0; i2<LEN2; i2++ ) {  free( (*array3D)[i1][i2]); }
      free( (*array3D)[i1]) ;
    }
    free(array3D);
  }


  return(f_MEMTOT);

} // end malloc_float3D


float malloc_double4D(int opt, int LEN1, int LEN2, int LEN3, int LEN4,
		      double *****array4D ) {
  // Created July 2019
  // Malloc array3D[LEN1][LEN2][LEN3][LEN4] 
  //   (intended for LEN1=NSN, LEN2=MXa, LEN3=MXb, LEN4=MXg)
  // Functions return MB of memory allocated

  float f_MEMTOT = 0.0 ;
  int MEMTOT=0, i1, i2, i3 ;
  int MEM1 = LEN1 * sizeof(double***); 
  int MEM2 = LEN2 * sizeof(double**);
  int MEM3 = LEN3 * sizeof(double*);
  int MEM4 = LEN4 * sizeof(double);
  char fnam[] = "malloc_double4D";

  // ----------- BEGIN -------------

  print_debug_malloc(opt,fnam);

  if ( opt > 0 ) {

    *array4D = (double****) malloc(MEM1) ; MEMTOT+=MEM1;
    for(i1=0; i1<LEN1; i1++ ) {
      (*array4D)[i1] = (double***) malloc(MEM2) ; MEMTOT+=MEM2;
      for(i2=0; i2<LEN2; i2++ ) {
	(*array4D)[i1][i2] = (double**) malloc(MEM3); MEMTOT+=MEM3;
	for(i3=0; i3<LEN3; i3++ ) {
	  (*array4D)[i1][i2][i3] = (double*) malloc(MEM4); MEMTOT+=MEM4;
	}
      }
    }

    f_MEMTOT = (float)(MEMTOT)/1.0E6;
    return(f_MEMTOT);
  } 
  else {  
    for(i1=0; i1<MEM1; i1++ ) {
      for(i2=0; i2<LEN2; i2++ ) {
	for(i3=0; i3<LEN3; i3++ ) {
	  free( (*array4D)[i1][i2][i3] ); 
	}
	free( (*array4D)[i1][i2]); 
      }
      free( (*array4D)[i1]) ;
    }
    free(array4D);
  }


  return(f_MEMTOT);

}   // end malloc_double4D


float malloc_shortint4D(int opt, int LEN1, int LEN2, int LEN3, int LEN4,
			short int *****array4D ) {
  // Created Sep 2021
  // Malloc array3D[LEN1][LEN2][LEN3][LEN4] 
  //   (intended for LEN1=NSN, LEN2=MXa, LEN3=MXb, LEN4=MXg)

  float f_MEMTOT = 0.0 ;
  int MEMTOT=0, i1, i2, i3 ;
  int MEM1 = LEN1 * sizeof(short int***); 
  int MEM2 = LEN2 * sizeof(short int**);
  int MEM3 = LEN3 * sizeof(short int*);
  int MEM4 = LEN4 * sizeof(short int);
  char fnam[] = "malloc_shortint4D";

  // ----------- BEGIN -------------

  print_debug_malloc(opt,fnam);

  if ( opt > 0 ) {

    *array4D = (short int****) malloc(MEM1) ; MEMTOT+=MEM1;
    for(i1=0; i1<LEN1; i1++ ) {
      (*array4D)[i1] = (short int***) malloc(MEM2) ; MEMTOT+=MEM2;
      for(i2=0; i2<LEN2; i2++ ) {
	(*array4D)[i1][i2] = (short int**) malloc(MEM3); MEMTOT+=MEM3;
	for(i3=0; i3<LEN3; i3++ ) {
	  (*array4D)[i1][i2][i3] = (short int*) malloc(MEM4); MEMTOT+=MEM4;
	}
      }
    }

    f_MEMTOT = (float)(MEMTOT)/1.0E6;
    return(f_MEMTOT);
  } 
  else {  
    for(i1=0; i1<MEM1; i1++ ) {
      for(i2=0; i2<LEN2; i2++ ) {
	for(i3=0; i3<LEN3; i3++ ) {
	  free( (*array4D)[i1][i2][i3] ); 
	}
	free( (*array4D)[i1][i2]); 
      }
      free( (*array4D)[i1]) ;
    }
    free(array4D);
  }


  return(f_MEMTOT);

}   // end malloc_shortint4D


float malloc_strlist(int opt, int LEN1, int LEN2, char ***strlist ) {

  // Created Mar 27 2027
  // malloc strlist char array of LEN1 elements, each of length LEN2,
  // and set each element to ""
  // Functions return MB of memory allocated
  
  int i;
  float f_MEMTOT = 0.0 ;
  int MEM1    = LEN1 * sizeof(char*) ; 
  int MEM2    = LEN2 * sizeof(char);
  char fnam[] = "malloc_strlist";

  // ----------- BEGIN ---------------
  print_debug_malloc(opt,fnam);
  //  printf(" xxx %s: LEN1=%d  LEN2=%d \n", fnam, LEN1, LEN2 );

  if ( opt > 0 ) {
    *strlist = (char**) malloc( MEM1 );
    for(i=0; i < LEN1; i++ ) { 
      (*strlist)[i] = (char*) malloc( MEM2 );
      (*strlist)[i][0] = 0; // Apr 29 2026
    }
    f_MEMTOT += (float)MEM2 ;
  }
  else {
    for(i=0; i < LEN1; i++ ) { free( (*strlist)[i] ); }
    free( *strlist );
  }
  

  return f_MEMTOT/1.0E6;


} // end malloc_strlist
