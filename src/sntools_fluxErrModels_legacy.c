// **************************************************
// **************************************************
// **************************************************
//
//  Created Feb 12 2018 (SNANA v10_58j)
//
//  Catenate sntools_fluxErrModels.c  sntools_imageNoiseModels.c
//  into 'legacy' models, to eventually be replaced by more
//  general set of maps. Current code is a mess because different
//  pieces are in different places.
//
// **************************************************
// **************************************************
// **************************************************

#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <string.h>
#include <time.h>
#include <math.h>

#include "sntools.h"
#include "sntools_fluxErrModels_legacy.h"




// ===================================
//    sntools_fluxErrModels.c
// ===================================


/**************************************

  Oct 2015 R.Kessler

  Detailed model of flux error correction after simulation
  computes error based on ZP, PSF, SKYSIG. These routines
  are based on comparing sim-errors to data or to fakes
  passed through the same image pipeline as data.

  To ensure simlib syncing, the name of the simlib file
  is passed as the primary 'option' key. An additional 
  integer OPT flag is also passed to allow for systematic 
  variations.

  Oct 25 2017: update from Dillon Brout to work with DES_SMP

*********************************************************/



void init_fluxErrModel_legacy(char *SIMLIB_FILENAME, int OPTFLAG) {

  char fnam[] = "init_fluxErrModel_legacy" ;

  // -------------- BEGIN ---------------

  // must have OPTFLAG > 0 to continue
  if ( OPTFLAG <= 0 ) { return ; }

  sprintf(BANNER,"%s for %s and OPTFLAG=%d \n",
	  fnam, SIMLIB_FILENAME, OPTFLAG);

  print_banner(BANNER);

  // store arguments in global
  sprintf(FLUXERRMODEL.SIMLIB_FILENAME,"%s", SIMLIB_FILENAME);
  FLUXERRMODEL.OPTFLAG = OPTFLAG ;

}  // end of init_fluxErrModels_legacy



// =======================================================
double scale_fluxErrModel_legacy(char *BAND, char *FIELD, double MJD,
				 double ZP, double SKYSIG, double PSF) {

  // return scale to apply to simulated error.
  // In snlc_sim,   FLUXERR *= scale_fluxErrModel

  char fnam[] = "scale_fluxErrModel_legacy";
  char *ptrFile = FLUXERRMODEL.SIMLIB_FILENAME ;
  double scale ;

  // -------------- BEGIN ---------------

  // store inputs in global
  sprintf(FLUXERRMODEL.BAND,  "%s", BAND);
  sprintf(FLUXERRMODEL.FIELD, "%s", FIELD);
  FLUXERRMODEL.IBAND   = INTFILTER(FLUXERRMODEL.BAND);
  FLUXERRMODEL.MJD     = MJD ;  // days
  FLUXERRMODEL.ZP      = ZP ;
  FLUXERRMODEL.SKYSIG  = SKYSIG ;  // ADU per pixel
  FLUXERRMODEL.PSF     = PSF ;     // sigma, pixels

  scale = 0.0 ;

  if ( strstr(ptrFile,"DES_DIFFIMG") != NULL ) {
    scale =  scale_fluxErr_DES_DIFFIMG();
  }
  else if ( strstr(ptrFile,"DES_SMP") != NULL ) {
    scale = scale_fluxErr_DES_SMP();
  }
  else {    
    sprintf(c1err,"Unrecognized SIMLIB_FILENAME");
    errmsg(SEV_FATAL, 0, fnam, c1err, ptrFile ); 
  }

  return scale ;

} // end of scale_fluxErrModel_legacy


// ==========================================
double scale_fluxErr_DES_DIFFIMG(void) {

  // Nov 2015
  // Scale snana-sim errors for DES-DIffImg photometry,
  // a.k.a "force photo".

  int ISDEEP;
  int  IBAND  = FLUXERRMODEL.IBAND;
  char *FIELD = FLUXERRMODEL.FIELD; 
  double PSF  = FLUXERRMODEL.PSF ; // sigma, pixels 
  double SCALE ;

  // PAW > test#errfudge year=1+Y2 deep=0
  // PAW > test#errfudge year=1+Y2 deep=1

  double scale_psfCor[2][6][5] =  
    { // [isdeep][ifiltobs][polyCoeff]
      {
	{0.0,      0.0,       0.0,     0.0,       0.0}, // unused
	{1.0,      0.0,       0.0,       0,         0},          // u, shallow
	{4.53181, -4.33347,  1.9626,   -0.385538,  0.0280264},  // g
	{3.70768, -3.44778,  1.61242,  -0.326832,  0.0245651},  // r
	{2.31471, -1.67548,  0.773386, -0.1527,    0.0112755},  // i
	{1.60241, -0.829311, 0.417534, -0.0892309, 0.00715445}, // z
      },
      //
      {
	{0.0,     0.0,        0, 0, 0},   // unused
	{1.0,     0.0,        0, 0, 0},   // u, deep
	{1.08856, 0.0290076,  0, 0, 0},   // g
	{1.06293, 0.020909,   0, 0, 0},   // r
	{1.03998, 0.0442453,  0, 0, 0},   // i
	{1.17307, 0.00649704, 0, 0, 0}    // z
      }
    } ;

  int i;
  double ppow[5] ;
    
  // --------------- BEGIN ---------------

  // determine DEEP or shallow field
  ISDEEP = 0 ;
  if ( strcmp(FIELD,"X3") == 0 ) { ISDEEP = 1; }
  if ( strcmp(FIELD,"C3") == 0 ) { ISDEEP = 1; }

  ppow[0]  =  1.0;
  ppow[1]  =  PSF;
  ppow[2]  =  PSF*PSF ;
  ppow[3]  =  PSF*PSF*PSF ;
  ppow[4]  =  ppow[2] * ppow[2] ;   

  SCALE = 0.0 ;
  for(i = 0; i < 5; i++ ) {
    SCALE += ppow[i] * scale_psfCor[ISDEEP][IBAND][i];
  }

  // Mar 7 2016: scale shallow field errors by another 10% ;
  //             Reason is not understood.
  //  if ( ISDEEP == 0 ) {  SCALE *= 1.1 ;  }


  /*
  printf(" xxx BAND=%s(%d) FIELD=%s ISDEEP=%d   PSF=%.3f  SCALE=%.2f \n",
	 BAND, IBAND, FIELD, ISDEEP, PSF, SCALE); // xxxxxx
  */

  return SCALE ;

} // end scale_fluxErr_DES_DIFFIMG


// ==========================================
double scale_fluxErr_DES_SMP(void) {

  // Oct 2017 - Dillon Brout
  // Scale snana-sim errors for DES-SMP photometry,
  

  int ISDEEP;
  int  IBAND  = FLUXERRMODEL.IBAND;
  char *FIELD = FLUXERRMODEL.FIELD;
  double PSF  = FLUXERRMODEL.PSF ; // sigma, pixels
  double SCALE ;

  
  // define scale on 1/ERROR
  double scale_psfCor[2][6][5] =
    { // [isdeep][ifiltobs][polyCoeff]
      {
	{0.0,      0.0,       0.0,     0.0,       0.0}, // unused
	{1.0,      0.0,       0.0,       0,         0},          // u, shallow
	{0.0607565362076, -0.544855960539, 1.64207510476, -0.523081799288,  0},  // g
	{0.034007152959, -0.279534495415, 0.798301326773, 0.309383698661,  0},  // r
	{-0.0731411268374, 0.535407222377, -1.19447182689, 1.86355683887, 0},  // i
	{0.0458880745923, -0.312013858808, 0.74115602632, 0.472181059646, 0}, // z
      },
      //
      {
	{0.0,     0.0,        0, 0, 0},   // unused
	{1.0,     0.0,        0, 0, 0},   // u, deep
	{-0.0546075051192, 0.240486543405, 0.136561715417, 0.223413716625, 0},   // g
	{0.149078822923, -1.20998524892, 3.25822786077, -1.76253852481, 0},   // r
	{0.047048994048, -0.360533841825, 0.991150247057, 0.205524045574, 0},   // i
	{-0.19138434084, 1.35164735143, -2.79634068599, 2.94513446907, 0}    // z
      }
    } ;
  
  int i;
  double ppow[5] ;
    
  // --------------- BEGIN ---------------
  
  // determine DEEP or shallow field
  ISDEEP = 0 ;
  if ( strcmp(FIELD,"X3") == 0 ) { ISDEEP = 1; }
  if ( strcmp(FIELD,"C3") == 0 ) { ISDEEP = 1; }
  
  ppow[0]  =  PSF*PSF*PSF ;
  ppow[1]  =  PSF*PSF;
  ppow[2]  =  PSF ;
  ppow[3]  =  1.0 ;
  ppow[4]  =  ppow[2] * ppow[2] ;
  
  SCALE = 0.0 ;
  for(i = 0; i < 5; i++ ) {
    SCALE += ppow[i] * scale_psfCor[ISDEEP][IBAND][i];
  }


  return (1./SCALE) ;
    
} // end scale_fluxErr_DES_SMP
