/*******************************
  Created Feb 12 2018

  legacy fluxErr models from  
    sntools_fluxErrModels.h  sntools_imageNoiseModels.h

  
********************************/

// ==================================================
// ============ sntools_fluxErrModels.h =============
// ==================================================

struct {

  char SIMLIB_FILENAME[400];
  int  OPTFLAG;           // = INPUTS.FUDGEOPT_FLUXERR ;

  char   BAND[4], FIELD[40];
  int    IBAND;
  double MJD, ZP, SKYSIG, PSF ;

} FLUXERRMODEL ;


// function prototypes

void init_fluxErrModel_legacy(char *SIMLIB_FILENAME, int OPTFLAG);

double scale_fluxErrModel_legacy(char *BAND, char *FIELD, double MJD, 
				 double ZP, double SKYSIG, double PSF);
double scale_fluxErr_DES_DIFFIMG(void);
double scale_fluxErr_DES_SMP(void);
