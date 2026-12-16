/* detcor_map.h -- detector-correction (detcor) transmission-multiplier map,
 * built on SNANA tools.
 *
 * Map file = SNANA text table in LONG format (one row per wavelength x
 * property value [x detector]), e.g. written by handshaker-icemap:
 *
 *   DOCUMENTATION: ... DOCUMENTATION_END:
 *   VARNAMES: ROW [DETNUM] WAVE ICE_THICKNESS RATIO_MODEL1 [RATIO_MODEL2 ...]
 *   ROW: 1  [1]  4800.00    0.0  1.000000
 *   ROW: 2  [1]  4800.00   10.0  1.016542
 *
 * The property column (e.g. ICE_THICKNESS) and the ratio column
 * (e.g. RATIO_MODEL1) are selected by name from the sim-input key
 *   DETCOR_MJD:  <COLUMN_NAME>  <RATIO_NAME>  <MJD_FILE>  <DETCOR_FILE>
 * so several models can live in one file. Rows may be in any order, but
 * for each detector they must fill a complete (WAVE x property) grid.
 *
 * DETNUM (optional; Dec 2026): with a DETNUM column the file holds one map
 * per detector (e.g. Roman SCA 1..18), each with its own WAVE and property
 * grids, and every lookup takes the observation's DETNUM (from the SIMLIB
 * IDEXPT(DETNUM) syntax). Without a DETNUM column there is one map that
 * applies to every detector, and the DETNUM argument of the lookups is
 * ignored (the original, detector-independent behavior).
 *
 * R(lambda; p) = T(p)/T(p0). The detector-corrected filter is
 *   T_detcor(lambda) = T_nom(lambda) * R(lambda; p),
 * with R linearly interpolated in p (clamped to the map's range) and in
 * wavelength (R = 1 outside the map's WAVE range) -- the same convention as
 * handshaker's ReleasedIceModel.
 */

#ifndef DETCOR_MAP_H
#define DETCOR_MAP_H

#define MXPROP_DETCOR    200
#define MXDET_DETCOR     100   // max number of detector maps (Dec 2026)
#define MXDETNUM_DETCOR 1000   // max DETNUM value (Dec 2026)

typedef struct {
  char    FILENAME[1024];
  int     DETNUM;                  // detector of this map; -1 = all detectors (Dec 2026)
  int     NWAVE, NPROP;
  double *WAVE;                    // [NWAVE] Angstrom, ascending
  double  PROP[MXPROP_DETCOR];     // [NPROP] property values (e.g. ice thickness, nm), ascending
  double *RATIO[MXPROP_DETCOR];    // RATIO[iprop][iwave]
  char   *COLUMN_NAME ;            // property column name in map file; e.g. "ICE_THICKNESS"
  char   *RATIO_NAME ;             // ratio (model) column name;        e.g. "RATIO_THUSHARA"
} DETCOR_MAP_DEF;

/* Property value vs. MJD (e.g., ice thickness history), read from MJD_FILE:
 *
 *   VARNAMES: ROW [DETNUM] MJD ICE_THICKNESS
 *   ROW: 1  [1]  61000.00000    0.0
 *   ROW: 2  [1]  61001.00000   12.0
 *
 * The property column is selected by the same COLUMN_NAME as the map.
 * MJD must be strictly ascending (within each DETNUM); the property is
 * linearly interpolated in MJD, so a sawtooth (e.g. decon cycle) is exact if
 * the file lists its breakpoints. An MJD outside the table range aborts.
 * DETNUM is optional, as for the map.
 */
typedef struct {
  char    FILENAME[1024];
  int     DETNUM;                  // -1 = all detectors (Dec 2026)
  int     NMJD;
  double *MJD;                     // [NMJD] strictly ascending
  double *PROP;                    // [NMJD] property value at each MJD
  char   *COLUMN_NAME ;            // property column name; e.g. "ICE_THICKNESS"
} DETCOR_MJD_DEF;

/* Dec 2026: which of the per-detector maps (tables) a DETNUM uses. */
typedef struct {
  int  NDET ;                          // number of maps (tables); 0 = none read
  int  USE_DETNUM ;                    // 1: file has a DETNUM column; 0: one map for all
  int  DETNUM_LIST[MXDET_DETCOR] ;     // DETNUM of each map, ascending
  int  IDET[MXDETNUM_DETCOR+1] ;       // map index of each DETNUM; -1 = no map
} DETCOR_INDEX_DEF;

DETCOR_MAP_DEF   DETCOR_SEDMODEL[MXDET_DETCOR] ;   // maps, one per detector (Dec 2026)
DETCOR_INDEX_DEF DETCOR_SEDMODEL_INDEX ;
DETCOR_MJD_DEF   DETCOR_MJD_TABLE[MXDET_DETCOR] ;  // property vs. MJD, one per detector
DETCOR_INDEX_DEF DETCOR_MJD_INDEX ;

/* Nov 30 2026: all functions below work on the globals above (maps and
 * property-vs-MJD tables); no map/table pointer is passed.
 * Dec 2026: each lookup takes the observation's DETNUM. */

/* Read long-format map file (allocates). Aborts via errmsg on any problem. */
void   READ_DETCOR_MAP(char *fileName, char *column_name, char *ratio_name);
void   free_detcor_map(void);

/* Read property-vs-MJD file (allocates); free with free_detcor_mjd. */
void   READ_DETCOR_MJD(char *fileName, char *column_name);
void   free_detcor_mjd(void);

/* Map index for DETNUM (0 for a detector-independent map); aborts if the
 * maps are per detector and DETNUM has none. */
int    IDET_DETCOR_MAP(int detnum);

/* Property value at N (DETNUM, MJD) pairs (linear interp in MJD); aborts if
 * an MJD is outside its table's range. */
void GET_PROP_DETCOR(int N, int *DETNUM_list, double *MJD_list, double *prop_list);

/* R(wave; prop) at one wavelength [A] on detector detnum; 1 outside the map's WAVE range. */
double interp_detcor_ratio(int detnum, double prop, double wave_A);

/* R(WAVE[iw]; prop) for all wavelengths of detnum's map -> ratio_out[NWAVE]. */
void   GET_DETCOR_RATIO(int detnum, double prop, double *ratio_out);

/* trans_detcor[i] = trans_nom[i] * R(lam[i]; prop), for any filter grid. */
void   apply_detcor_to_filter(int detnum, double prop, int NLAM,
                              double *lam_A, double *trans_nom, double *trans_detcor);

#endif
