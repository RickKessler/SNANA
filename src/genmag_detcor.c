/* detcor_map.c -- see detcor_map.h
 *
 *
 * MAIN PURPOSE
 *   A detector efficiency correction (detcor) that depends only on
 *   wavelngth, but NOT on filter. Thus eff(detcor) in filter-overlap
 *   regions is the same for each overlap band.
 *
 *   An external code tabulates the multiplicative correction factor
 *   vs. wavelength and vs. a detector property (p);
 *       R(lambda; p) = T(p) / T(p0)
 *   on a grid of wavelengths and detcor property (long-format rows).
 *   The function here load that grid into memory once (READ_DETCOR_MAP),
 *   and during program execution GET_DETCOR_RATIO() interpolates R(lambda)
 *   [linear interp] for any p-value.
 *
 *   Dec 2026: optional DETNUM column -> one map (and one property-vs-MJD
 *   table) per detector, e.g. per Roman SCA; every lookup takes the
 *   observation's DETNUM. Without DETNUM, one map serves all detectors.
 *
 *   This correction can be used by SNANA sim to model the effect,
 *   and also by LC fit to correct for it (if survey team does not
 *   apply such a correction).
 *
 *   Initial motivation is to correct Roman detector efficiency (and thus
 *   filter transmission) for p = ice thickness (in sim), where the correction
 *   grid is produced by handshaker.
 *
 * Out-of-range: p is clamped to the map range; R=1 outside the WAVE range.
 *
 * Units: wavelength in Angstrom
 *
 * user interface functions
 *   READ_DETCOR_MAP          read map file into DETCOR_SEDMODEL[] (call once):
 *   GET_DETCOR_RATIO         R at every map wavelength for one property value
 *   READ_DETCOR_MJD          read property-vs-MJD file (call once)
 *   GET_PROP_DETCOR          property value at N (DETNUM, MJD) pairs (linear interp)
 *   IDET_DETCOR_MAP          map index of a DETNUM
 *
 * local utility functions:
 *   free_detcor_map          release the memory READ_DETCOR_MAP allocated
 *   weights_detcor_map       property bin + interpolation weight
 *   interp_detcor_ratio      R at one wavelength and property value
 *   apply_detcor_to_filter   detector-corrected transmission on any filter grid
 */
#include "sntools.h"
#include "sntools_table.h"
#include "genmag_detcor.h"

// ======================================================
static int cmp_double_detcor(const void *a, const void *b) {
  double da = *(const double*)a, db = *(const double*)b;
  return (da > db) - (da < db);
}

// ======================================================
static int unique_sorted_detcor(int N, double *vals, double *uniq) {
  // Copy vals[N] into uniq, sort ascending, drop duplicates.
  // Returns number of unique values; uniq must hold N elements.
  int i, NU = 0 ;
  for(i=0; i < N; i++ ) { uniq[i] = vals[i]; }
  qsort(uniq, N, sizeof(double), cmp_double_detcor);
  for(i=0; i < N; i++ ) {
    if ( NU == 0 || uniq[i] != uniq[NU-1] ) { uniq[NU++] = uniq[i]; }
  }
  return NU ;
}

// ======================================================
static int exact_index_detcor(double val, int N, double *list) {
  // Binary search for val in ascending list[N]; return index or -1.
  int lo = 0, hi = N-1, mid ;
  while ( lo <= hi ) {
    mid = (lo + hi) / 2 ;
    if      ( list[mid] < val ) { lo = mid + 1; }
    else if ( list[mid] > val ) { hi = mid - 1; }
    else                        { return mid ;  }
  }
  return -1 ;
}

// ======================================================
static void index_detcor(int NROW, double *det_row, DETCOR_INDEX_DEF *index,
			 char *fileName) {

  // Dec 2026
  // Fill *index from the DETNUM column values det_row[NROW]
  // (det_row = NULL: no DETNUM column -> one detector-independent map).

  int    irow, idet, detnum, NDET ;
  double *uniq ;
  char   fnam[] = "index_detcor" ;

  memset(index, 0, sizeof(*index));
  for(detnum=0; detnum <= MXDETNUM_DETCOR; detnum++ ) { index->IDET[detnum] = -1; }

  if ( det_row == NULL ) {
    index->NDET = 1 ;  index->USE_DETNUM = 0 ;  index->DETNUM_LIST[0] = -1 ;
    return ;
  }

  for(irow=0; irow < NROW; irow++ ) {
    detnum = (int)det_row[irow] ;
    if ( det_row[irow] != (double)detnum || detnum < 0 || detnum > MXDETNUM_DETCOR ) {
      sprintf(c1err,"Invalid DETNUM=%g in row %d (need integer 0..%d)",
	      det_row[irow], irow+1, MXDETNUM_DETCOR);
      sprintf(c2err,"Check %s", fileName);
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
    }
  }

  uniq = (double*) malloc(NROW * sizeof(double));
  NDET = unique_sorted_detcor(NROW, det_row, uniq);
  if ( NDET > MXDET_DETCOR ) {
    sprintf(c1err,"Found %d detectors (DETNUM values); MXDET_DETCOR=%d", NDET, MXDET_DETCOR);
    sprintf(c2err,"Check %s", fileName);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
  }
  for(idet=0; idet < NDET; idet++ ) {
    detnum = (int)uniq[idet] ;
    index->DETNUM_LIST[idet] = detnum ;
    index->IDET[detnum]      = idet ;
  }
  free(uniq);
  index->NDET = NDET ;  index->USE_DETNUM = 1 ;

} // end index_detcor

// ======================================================
static int idet_detcor(DETCOR_INDEX_DEF *index, int detnum, char *what) {

  // Dec 2026
  // Map index of detnum in *index: 0 for a detector-independent file;
  // otherwise abort if detnum has no map (e.g. the SIMLIB gives no DETNUM).

  char fnam[] = "idet_detcor" ;

  if ( !index->USE_DETNUM ) { return 0; }

  if ( detnum < 0 || detnum > MXDETNUM_DETCOR || index->IDET[detnum] < 0 ) {
    sprintf(c1err,"No %s for DETNUM=%d (file has %d detectors, DETNUM %d to %d)",
	    what, detnum, index->NDET, index->DETNUM_LIST[0],
	    index->DETNUM_LIST[index->NDET-1]);
    sprintf(c2err,"%s", (detnum < 0 ?
	    "SIMLIB must give each obs a detector: IDEXPT(DETNUM)" :
	    "Add this DETNUM to the DETCOR file") );
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
  }
  return index->IDET[detnum] ;

} // end idet_detcor

// ======================================================
int IDET_DETCOR_MAP(int detnum) {
  return idet_detcor(&DETCOR_SEDMODEL_INDEX, detnum, "DETCOR map");
}

// ======================================================
static void fill_detcor_map(DETCOR_MAP_DEF *map, int NROW,
			    double *wave_row, double *prop_row, double *ratio_row) {

  // Build one map's grid from its NROW rows (the original body of
  // READ_DETCOR_MAP, now applied per detector).
  //   1. Builds sorted unique WAVE and property lists.
  //   2. Checks NWAVE*NPROP == NROW, then places each row in the grid and
  //      aborts on a duplicate (WAVE,property) pair -> grid is complete.

  int    NWAVE, NPROP, irow, iw, ip ;
  double *uniq ;
  char   **filled ;
  char   *column_name = map->COLUMN_NAME, *fileName = map->FILENAME ;
  char   cdet[40] ;
  char   fnam[] = "fill_detcor_map" ;

  if ( map->DETNUM >= 0 ) { sprintf(cdet,"DETNUM=%d", map->DETNUM); }
  else                    { sprintf(cdet,"all detectors"); }

  if ( NROW < 2 ) {
    sprintf(c1err,"Found NROW=%d rows for %s; need at least 2", NROW, cdet);
    sprintf(c2err,"Check DETCOR file %s", fileName);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
  }

  // unique sorted WAVE and property grids
  uniq  = (double*) malloc(NROW * sizeof(double));

  NWAVE = unique_sorted_detcor(NROW, wave_row, uniq);
  map->WAVE = (double*) malloc(NWAVE * sizeof(double));
  for(iw=0; iw < NWAVE; iw++ ) { map->WAVE[iw] = uniq[iw]; }

  NPROP = unique_sorted_detcor(NROW, prop_row, uniq);
  if ( NPROP > MXPROP_DETCOR ) {
    sprintf(c1err,"Found %d unique %s values for %s; MXPROP_DETCOR=%d",
	    NPROP, column_name, cdet, MXPROP_DETCOR);
    sprintf(c2err,"in %s", fileName);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
  }
  for(ip=0; ip < NPROP; ip++ ) { map->PROP[ip] = uniq[ip]; }
  free(uniq);

  if ( NWAVE < 2 ) {
    sprintf(c1err,"Found NWAVE=%d unique wavelengths for %s; need at least 2",
	    NWAVE, cdet);
    sprintf(c2err,"Check DETCOR file %s", fileName);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
  }

  if ( NWAVE*NPROP != NROW ) {
    sprintf(c1err,"%s: NWAVE(%d) x N%s(%d) = %d, but NROW=%d -> incomplete grid",
	    cdet, NWAVE, column_name, NPROP, NWAVE*NPROP, NROW);
    sprintf(c2err,"Check DETCOR file %s", fileName);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
  }

  // place each row in RATIO[ip][iw]; flag duplicates
  filled = (char**) malloc(NPROP * sizeof(char*));
  for(ip=0; ip < NPROP; ip++ ) {
    map->RATIO[ip] = (double*) malloc(NWAVE * sizeof(double));
    filled[ip]     = (char*)   calloc(NWAVE, sizeof(char));
  }

  for(irow=0; irow < NROW; irow++ ) {
    iw = exact_index_detcor(wave_row[irow], NWAVE, map->WAVE);
    ip = exact_index_detcor(prop_row[irow], NPROP, map->PROP);
    if ( filled[ip][iw] ) {
      sprintf(c1err,"Duplicate row for %s WAVE=%.2f %s=%g",
	      cdet, wave_row[irow], column_name, prop_row[irow]);
      sprintf(c2err,"Check DETCOR file %s", fileName);
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
    }
    map->RATIO[ip][iw] = ratio_row[irow];
    filled[ip][iw]     = 1 ;
  }

  map->NWAVE = NWAVE ;
  map->NPROP = NPROP ;

  for(ip=0; ip < NPROP; ip++ ) { free(filled[ip]); }
  free(filled);

} // end fill_detcor_map


// ======================================================
void READ_DETCOR_MAP(char *fileName, char *column_name, char *ratio_name) {

  // PURPOSE:
  //   Load a LONG-format detcor map from disk into memory, so every later
  //   call (interp_detcor_ratio, GET_DETCOR_RATIO, apply_detcor_to_filter)
  //   works from memory without touching the file again. Call once per map.
  //
  // INPUTS:
  //   fileName    : path to the map, an SNANA text table, e.g.
  //                    VARNAMES: ROW [DETNUM] WAVE ICE_THICKNESS RATIO_MODEL1 ...
  //                    ROW: 1 [1] 4800.00 0.0 1.000000 ...
  //                 One row per (DETNUM, WAVE, property); rows in any order,
  //                 but for each DETNUM they must fill a complete grid.
  //   column_name : name of property column; e.g., "ICE_THICKNESS"
  //   ratio_name  : name of ratio column to use; e.g., "RATIO_MODEL1"
  //
  // OUTPUTS (globals; arrays are malloc'ed here):
  //   DETCOR_SEDMODEL_INDEX : detectors in the file (NDET=1, USE_DETNUM=0
  //                           without a DETNUM column)
  //   DETCOR_SEDMODEL[idet] : per detector FILENAME, DETNUM, COLUMN_NAME,
  //                           RATIO_NAME, NWAVE, WAVE[], NPROP, PROP[],
  //                           RATIO[ip][iw] = R(WAVE[iw]; PROP[ip])
  //
  // Release memory with free_detcor_map().

  // Nov 30 2026 : No map arg; uses global DETCOR_SEDMODEL
  // Dec 2026    : optional DETNUM column -> one map per detector

  int    NROW, NROW_READ, IFILETYPE, irow, idet, n, IVAR_DET ;
  int    OPT_VARDEF = 2 ;  // abort if column is missing
  double *wave_row, *prop_row, *ratio_row, *det_row ;
  double *w_sel, *p_sel, *r_sel ;
  char   TBLNAME[] = "DETCOR" ;
  char   fnam[]    = "READ_DETCOR_MAP" ;
  DETCOR_INDEX_DEF *index = &DETCOR_SEDMODEL_INDEX ;

  // ------------ BEGIN -------------

  TABLEFILE_INIT();
  NROW      = SNTABLE_NEVT(fileName, TBLNAME);
  IFILETYPE = TABLEFILE_OPEN(fileName, "read", fnam);
  SNTABLE_READPREP(IFILETYPE, TBLNAME);

  if ( NROW < 2 ) {
    sprintf(c1err,"Found NROW=%d rows; need at least 2", NROW);
    sprintf(c2err,"Check DETCOR file %s", fileName);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
  }

  // read the needed columns, row by row as stored in the file
  wave_row  = (double*) malloc(NROW * sizeof(double));
  prop_row  = (double*) malloc(NROW * sizeof(double));
  ratio_row = (double*) malloc(NROW * sizeof(double));
  det_row   = (double*) malloc(NROW * sizeof(double));
  SNTABLE_READPREP_VARDEF("WAVE",      wave_row,  NROW, OPT_VARDEF);
  SNTABLE_READPREP_VARDEF(column_name, prop_row,  NROW, OPT_VARDEF);
  SNTABLE_READPREP_VARDEF(ratio_name,  ratio_row, NROW, OPT_VARDEF);
  IVAR_DET = SNTABLE_READPREP_VARDEF("DETNUM", det_row, NROW, 0); // optional

  NROW_READ = SNTABLE_READ_EXEC(0);  // also closes the file
  if ( NROW_READ != NROW ) {
    sprintf(c1err,"Read %d rows, but SNTABLE_NEVT counted %d", NROW_READ, NROW);
    sprintf(c2err,"Check DETCOR file %s", fileName);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
  }

  index_detcor(NROW, (IVAR_DET >= 0 ? det_row : NULL), index, fileName);

  w_sel = (double*) malloc(NROW * sizeof(double));
  p_sel = (double*) malloc(NROW * sizeof(double));
  r_sel = (double*) malloc(NROW * sizeof(double));

  for(idet=0; idet < index->NDET; idet++ ) {
    DETCOR_MAP_DEF *map = &DETCOR_SEDMODEL[idet] ;
    memset(map, 0, sizeof(*map));
    snprintf(map->FILENAME, sizeof(map->FILENAME), "%s", fileName);
    map->DETNUM      = index->DETNUM_LIST[idet] ;
    map->COLUMN_NAME = (char*) malloc( strlen(column_name) + 1 );
    sprintf(map->COLUMN_NAME, "%s", column_name);
    map->RATIO_NAME  = (char*) malloc( strlen(ratio_name) + 1 );
    sprintf(map->RATIO_NAME, "%s", ratio_name);

    n = 0 ;
    for(irow=0; irow < NROW; irow++ ) {
      if ( index->USE_DETNUM && (int)det_row[irow] != map->DETNUM ) { continue; }
      w_sel[n] = wave_row[irow];  p_sel[n] = prop_row[irow];  r_sel[n] = ratio_row[irow];
      n++ ;
    }
    fill_detcor_map(map, n, w_sel, p_sel, r_sel);
  }

  free(w_sel); free(p_sel); free(r_sel);
  free(wave_row); free(prop_row); free(ratio_row); free(det_row);

  if ( index->USE_DETNUM ) {
    printf("\t Loaded DETCOR map %s: %d detectors (DETNUM %d to %d), ratio column %s\n",
	   fileName, index->NDET, index->DETNUM_LIST[0],
	   index->DETNUM_LIST[index->NDET-1], ratio_name);
  }
  else {
    printf("\t Loaded DETCOR map %s (all detectors), ratio column %s\n",
	   fileName, ratio_name);
  }
  for(idet=0; idet < index->NDET; idet++ ) {   // first and last detector
    DETCOR_MAP_DEF *map = &DETCOR_SEDMODEL[idet] ;
    if ( idet > 0 && idet < index->NDET-1 ) { continue; }
    printf("\t    DETNUM=%3d: NWAVE=%d (%.1f-%.1f A), N%s=%d (%g-%g)\n",
	   map->DETNUM, map->NWAVE, map->WAVE[0], map->WAVE[map->NWAVE-1],
	   column_name, map->NPROP, map->PROP[0], map->PROP[map->NPROP-1]);
  }
  fflush(stdout);

  return ;

} // end READ_DETCOR_MAP


// ======================================================
void free_detcor_map(void) {

  // PURPOSE:
  //   Release the memory READ_DETCOR_MAP allocated, so a map can be
  //   re-read or discarded without leaking.
  //
  // OUTPUTS:
  //   every map's WAVE, RATIO[ip] arrays and name strings freed; the
  //   structs and the index are then zeroed, so it is safe to call
  //   READ_DETCOR_MAP again.

  int ip, idet;
  for(idet=0; idet < DETCOR_SEDMODEL_INDEX.NDET; idet++ ) {
    DETCOR_MAP_DEF *map = &DETCOR_SEDMODEL[idet] ;
    free(map->WAVE);
    for(ip=0; ip < map->NPROP; ip++ ) { free(map->RATIO[ip]); }
    free(map->COLUMN_NAME);
    free(map->RATIO_NAME);
    memset(map, 0, sizeof(*map));
  }
  memset(&DETCOR_SEDMODEL_INDEX, 0, sizeof(DETCOR_SEDMODEL_INDEX));
}


// ===================================================================
static void weights_detcor_map(DETCOR_MAP_DEF *map, double prop,
			       int *iprop, double *w) {

  // PURPOSE (internal helper, not in detcor_map.h):
  //   Find which two property columns of *map bracket the requested
  //   property, and how far between them it is, so callers can interpolate
  //   linearly:
  //       R = (1-w) * RATIO[iprop] + w * RATIO[iprop+1]
  //
  // INPUTS:
  //   map  : the detector's map
  //   prop : requested property value, e.g. ice thickness [nm]. Values below PROP[0] or above
  //           PROP[NPROP-1] are clamped to that end of the map (no
  //           extrapolation).
  //
  // OUTPUTS:
  //   *iprop : index of the lower bracketing column, 0 .. NPROP-2
  //             (0 for a single-property map)
  //   *w      : weight of the upper column, 0 .. 1
  //             (0 for a single-property map)

  int    NPROP = map->NPROP ;
  double *PROP = map->PROP ;
  int    it ;
  char   fnam[] = "weights_detcor_map" ;

  if ( NPROP == 1 ) { *iprop = 0; *w = 0.0; return; }

  if ( prop < PROP[0]        ) { prop = PROP[0];        }
  if ( prop > PROP[NPROP-1] ) { prop = PROP[NPROP-1]; }

  it = quickBinSearch(prop, NPROP, PROP, "DETCOR property", fnam);
  if ( it > NPROP-2 ) { it = NPROP-2; }

  *iprop = it ;
  *w      = (prop - PROP[it]) / (PROP[it+1] - PROP[it]) ;

} // end weights_detcor_map


// ======================================================
double interp_detcor_ratio(int detnum, double prop, double wave) {

  // PURPOSE:
  //   Return the detcor multiplier R at one arbitrary wavelength and
  //   property on detector detnum. This is the basic lookup the other
  //   functions build on.
  //
  // INPUTS:
  //   detnum : detector (ignored for a detector-independent map)
  //   prop   : property value, e.g. ice thickness [nm] (clamped to the map's property range)
  //   wave   : wavelength [A]; does not need to be on the map's WAVE grid
  //
  // OUTPUT (return value):
  //   R(wave; prop) = T(prop)/T(p0) at that wavelength.
  //   Returns exactly 1.0 (no detcor effect) if wave is outside the map's
  //   WAVE range.

  DETCOR_MAP_DEF *map = &DETCOR_SEDMODEL[IDET_DETCOR_MAP(detnum)] ;
  int    NWAVE = map->NWAVE, it ;
  double w, R0, R1 ;
  char   fnam[] = "interp_detcor_ratio" ;

  if ( wave < map->WAVE[0] || wave > map->WAVE[NWAVE-1] ) { return 1.0 ; }

  weights_detcor_map(map, prop, &it, &w);
  R0 = interp_1DFUN(OPT_INTERP_LINEAR, wave, NWAVE, map->WAVE,
		    map->RATIO[it], fnam);
  if ( map->NPROP == 1 ) { return R0 ; }
  R1 = interp_1DFUN(OPT_INTERP_LINEAR, wave, NWAVE, map->WAVE,
		    map->RATIO[it+1], fnam);
  return (1.0-w)*R0 + w*R1 ;

} // end interp_detcor_ratio


// ======================================================
void GET_DETCOR_RATIO(int detnum, double prop, double *ratio_out) {

  // PURPOSE:
  //   Return the whole multiplier curve R(lambda) for one property, on
  //   detnum's map wavelength grid (no wavelength interpolation).
  //
  // INPUTS:
  //   detnum   : detector (ignored for a detector-independent map)
  //   prop     : property value, e.g. ice thickness [nm] (clamped to the map's property range)
  //
  // OUTPUTS:
  //   ratio_out : caller-allocated array of length DETCOR_SEDMODEL[idet].NWAVE;
  //               ratio_out[iw] = R(WAVE[iw]; prop)

  DETCOR_MAP_DEF *map = &DETCOR_SEDMODEL[IDET_DETCOR_MAP(detnum)] ;
  int    it, it1, iw ;
  double w ;

  weights_detcor_map(map, prop, &it, &w);
  it1 = ( map->NPROP > 1 ) ? it+1 : it ;
  for(iw=0; iw < map->NWAVE; iw++ )
    { ratio_out[iw] = (1.0-w)*map->RATIO[it][iw] + w*map->RATIO[it1][iw]; }

} // end GET_DETCOR_RATIO


// ======================================================
void apply_detcor_to_filter(int detnum, double prop, int NLAM, double *lam,
			    double *trans_nom, double *trans_detcor) {

  // PURPOSE:
  //   Make the detector-corrected version of a filter for an observation on
  //   detector detnum with this detcor property:
  //     trans_detcor[ilam] = trans_nom[ilam] * R(lam[ilam]; prop)
  //   Points outside the map's WAVE range keep trans_nom (R = 1).
  //   trans_detcor may be the same array as trans_nom (in-place update).

  int ilam;
  for(ilam=0; ilam < NLAM; ilam++ )
    { trans_detcor[ilam] = trans_nom[ilam] * interp_detcor_ratio(detnum, prop, lam[ilam]); }
}


// ======================================================
void READ_DETCOR_MJD(char *fileName, char *column_name) {

  // PURPOSE:
  //   Load the property-vs-MJD history (e.g., ice thickness vs. MJD) used
  //   to pick the detcor property value for each observation.
  //   Call once
  //
  // INPUTS:
  //   fileName    : SNANA text table, e.g.
  //                    VARNAMES: ROW [DETNUM] MJD ICE_THICKNESS
  //                    ROW: 1 [1] 61000.00000 0.0
  //                 MJD must be strictly ascending within each DETNUM.
  //   column_name : name of property column; same name as in the map
  //                 file, e.g., "ICE_THICKNESS"
  //
  // OUTPUTS (globals; arrays malloc'ed here; release with free_detcor_mjd):
  //   DETCOR_MJD_INDEX, DETCOR_MJD_TABLE[idet]: FILENAME, DETNUM,
  //   COLUMN_NAME, NMJD, MJD[], PROP[]

  int    NROW, NROW_READ, IFILETYPE, i, irow, idet, n, IVAR_DET ;
  int    OPT_VARDEF = 2 ;  // abort if column is missing
  double PMIN, PMAX, *mjd_row, *prop_row, *det_row ;
  char   TBLNAME[] = "DETCOR_MJD" ;
  char   cdet[40] ;
  char   fnam[]    = "READ_DETCOR_MJD" ;
  DETCOR_INDEX_DEF *index = &DETCOR_MJD_INDEX ;

  // ------------ BEGIN -------------

  TABLEFILE_INIT();
  NROW      = SNTABLE_NEVT(fileName, TBLNAME);
  IFILETYPE = TABLEFILE_OPEN(fileName, "read", fnam);
  SNTABLE_READPREP(IFILETYPE, TBLNAME);

  if ( NROW < 2 ) {
    snprintf(c1err, sizeof(c1err), "Found NROW=%d rows; need at least 2", NROW);
    snprintf(c2err, sizeof(c2err), "Check DETCOR MJD file %s", fileName);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
  }

  mjd_row  = (double*) malloc(NROW * sizeof(double));
  prop_row = (double*) malloc(NROW * sizeof(double));
  det_row  = (double*) malloc(NROW * sizeof(double));
  SNTABLE_READPREP_VARDEF("MJD",       mjd_row,  NROW, OPT_VARDEF);
  SNTABLE_READPREP_VARDEF(column_name, prop_row, NROW, OPT_VARDEF);
  IVAR_DET = SNTABLE_READPREP_VARDEF("DETNUM", det_row, NROW, 0); // optional

  NROW_READ = SNTABLE_READ_EXEC(0);  // also closes the file
  if ( NROW_READ != NROW ) {
    snprintf(c1err, sizeof(c1err), "Read %d rows, but SNTABLE_NEVT counted %d",
	     NROW_READ, NROW);
    snprintf(c2err, sizeof(c2err), "Check DETCOR MJD file %s", fileName);
    errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
  }

  index_detcor(NROW, (IVAR_DET >= 0 ? det_row : NULL), index, fileName);

  for(idet=0; idet < index->NDET; idet++ ) {
    DETCOR_MJD_DEF *tab = &DETCOR_MJD_TABLE[idet] ;
    memset(tab, 0, sizeof(*tab));
    snprintf(tab->FILENAME, sizeof(tab->FILENAME), "%s", fileName);
    tab->DETNUM      = index->DETNUM_LIST[idet] ;
    tab->COLUMN_NAME = (char*) malloc( strlen(column_name) + 1 );
    sprintf(tab->COLUMN_NAME, "%s", column_name);
    tab->MJD  = (double*) malloc(NROW * sizeof(double));
    tab->PROP = (double*) malloc(NROW * sizeof(double));

    if ( tab->DETNUM >= 0 ) { sprintf(cdet," DETNUM=%d", tab->DETNUM); }
    else                    { cdet[0] = 0 ; }

    n = 0 ;
    for(irow=0; irow < NROW; irow++ ) {
      if ( index->USE_DETNUM && (int)det_row[irow] != tab->DETNUM ) { continue; }
      tab->MJD[n] = mjd_row[irow];  tab->PROP[n] = prop_row[irow];  n++ ;
    }

    if ( n < 2 ) {
      snprintf(c1err, sizeof(c1err), "Found %d rows for%s; need at least 2", n, cdet);
      snprintf(c2err, sizeof(c2err), "Check DETCOR MJD file %s", fileName);
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
    }

    PMIN = PMAX = tab->PROP[0];
    for(i=1; i < n; i++ ) {
      if ( tab->MJD[i] <= tab->MJD[i-1] ) {
	snprintf(c1err, sizeof(c1err),
		 "MJD not strictly ascending%s at its row %d (%.5f after %.5f)",
		 cdet, i+1, tab->MJD[i], tab->MJD[i-1]);
	snprintf(c2err, sizeof(c2err), "Check DETCOR MJD file %s", fileName);
	errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
      }
      if ( tab->PROP[i] < PMIN ) { PMIN = tab->PROP[i]; }
      if ( tab->PROP[i] > PMAX ) { PMAX = tab->PROP[i]; }
    }
    tab->NMJD = n ;

    if ( idet == 0 || idet == index->NDET-1 ) {
      printf("\t Loaded DETCOR MJD file %s%s: NMJD=%d (MJD %.3f-%.3f), "
	     "%s range %g-%g\n",
	     fileName, cdet, n, tab->MJD[0], tab->MJD[n-1],
	     column_name, PMIN, PMAX);
    }
  }
  if ( index->USE_DETNUM ) {
    printf("\t DETCOR MJD file has %d detectors (DETNUM %d to %d)\n",
	   index->NDET, index->DETNUM_LIST[0], index->DETNUM_LIST[index->NDET-1]);
  }
  fflush(stdout);

  free(mjd_row); free(prop_row); free(det_row);

  return ;

} // end READ_DETCOR_MJD


// ======================================================
void free_detcor_mjd(void) {
 // Release memory from READ_DETCOR_MJD and zero the structs.

  int idet ;
  for(idet=0; idet < DETCOR_MJD_INDEX.NDET; idet++ ) {
    DETCOR_MJD_DEF *tab = &DETCOR_MJD_TABLE[idet] ;
    free(tab->MJD);
    free(tab->PROP);
    free(tab->COLUMN_NAME);
    memset(tab, 0, sizeof(*tab));
  }
  memset(&DETCOR_MJD_INDEX, 0, sizeof(DETCOR_MJD_INDEX));
}


// ======================================================
void GET_PROP_DETCOR(int N, int *DETNUM_list, double *MJD_list, double *prop_list) {

  // Dec 2 2026: replaces GET_DETCOR_PROP(mjd).
  // Dec 2026: + DETNUM_list for per-detector MJD tables.
  // PURPOSE:
  //   Return the detcor property (e.g. ice thickness) at each of N
  //   (DETNUM, MJD) pairs by linear interpolation of that detector's table
  //   from READ_DETCOR_MJD (global DETCOR_MJD_TABLE). DETNUM is ignored
  //   for a detector-independent table (DETNUM_list may then be NULL).
  //   Aborts if any MJD is outside its table's MJD range: the MJD file
  //   must cover every observation.
  //
  // Inputs : N, DETNUM_list[N], MJD_list[N]
  // Output : prop_list[N] (caller-allocated, size >= N)

  int    i, lo, hi, mid, NMJD, detnum ;
  double *MJD, mjd, w ;
  char   fnam[] = "GET_PROP_DETCOR" ;

  for(i=0; i < N; i++ ) {

    detnum = ( DETNUM_list == NULL ? -1 : DETNUM_list[i] ) ;
    DETCOR_MJD_DEF *tab =
      &DETCOR_MJD_TABLE[idet_detcor(&DETCOR_MJD_INDEX, detnum, "DETCOR MJD table")] ;
    NMJD = tab->NMJD ;  MJD = tab->MJD ;
    mjd  = MJD_list[i] ;

    if ( mjd < MJD[0] || mjd > MJD[NMJD-1] ) {
      snprintf(c1err, sizeof(c1err),
	       "MJD=%.4f outside DETCOR MJD-file range %.4f to %.4f (DETNUM=%d)",
	       mjd, MJD[0], MJD[NMJD-1], tab->DETNUM);
      snprintf(c2err, sizeof(c2err), "Extend MJD range of %.*s", MXCHAR_MSGERR-4, tab->FILENAME);
      errmsg(SEV_FATAL, 0, fnam, c1err, c2err);
    }

    // find lo such that MJD[lo] <= mjd <= MJD[lo+1]
    lo = 0;  hi = NMJD-1 ;
    while ( hi - lo > 1 ) {
      mid = (lo + hi) / 2 ;
      if ( MJD[mid] <= mjd ) { lo = mid; } else { hi = mid; }
    }

    w = (mjd - MJD[lo]) / (MJD[hi] - MJD[lo]) ;
    prop_list[i] = (1.0-w)*tab->PROP[lo] + w*tab->PROP[hi] ;
  }

  return ;

} // end GET_PROP_DETCOR
