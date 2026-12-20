
/***********************************************************/
/** @file  ionization.c
 * @author ksl
 * @date   May, 2018
 *
 * @brief  Routines used to calculate and update ion densities
 *
 ***********************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "atomic.h"
#include "sirocco.h"

/**********************************************************/
/**
 * @brief
 *
 * @param [in,out] PlasmaPtr  xplasma   The plasma cell to update
 *
 * @return
 *
 * @details
 *
 **********************************************************/

void
update_old_plasma_variables (PlasmaPtr xplasma)
{
  xplasma->derived.dt_e_old = xplasma->derived.dt_e;
  xplasma->derived.dt_e = xplasma->state.t_e - xplasma->state.t_e_old;
  xplasma->state.t_e_old = xplasma->state.t_e;
  xplasma->derived.lum_tot_old = xplasma->derived.lum_tot;
  xplasma->derived.heat_tot_old = xplasma->est.heat_tot;
}


/**********************************************************/
/**
 * @brief      ionization routines for the wind one cell at a time
 *
 * @param [in,out] PlasmaPtr  xplasma   The cell in which the ioniztion is to be calculated
 * @param [in] int  mode   A parameter describing how to calculate the ionization
 * @return     The routine returns status messages dereived from the individual routines
 * used to calculate the abundances.
 *
 * @details
 * This routine, ion_abundances, is the steering routine for
 * all calculations of the abundances
 *
 * ### Notes ###
 *
 * EP 15 Jun 2020: It appears to me that this function can only ever return 0
 * as the functions called in here only return 0.
 *
 **********************************************************/

int
ion_abundances (PlasmaPtr xplasma, int mode)
{
  int ireturn;

  /* whether to use coupled_te mode; one_shot modifies this
     depending on collisional rates, otherwise it's left FALSE */
  xplasma->derived.coupled_te = FALSE;

  if (mode == IONMODE_ML93_FIXTE)
  {
    /* on-the-spot approximation using existing t_e.   This routine does not attempt
       to match heating and cooling in the wind element! */
    if ((ireturn = nebular_concentrations (xplasma, NEBULARMODE_ML93)))
    {
      Error ("ionization_abundances: nebular_concentrations failed to converge\n");
      Error ("ionization_abundances: j %8.2e t_e %8.2e t_r %8.2e w %8.2e\n", xplasma->est.j, xplasma->state.t_e, xplasma->state.w);
    }
  }
  else if (mode == IONMODE_LTE_TR)
  {
    /* LTE using t_r - force Saha equation for all ions including macro atoms */
    int save_macro_ioniz_mode = geo.macro_ioniz_mode;
    geo.macro_ioniz_mode = MACRO_IONIZ_MODE_NO_ESTIMATORS;
    ireturn = nebular_concentrations (xplasma, NEBULARMODE_TR);
    geo.macro_ioniz_mode = save_macro_ioniz_mode;
  }
  else if (mode == IONMODE_LTE_TE)
  {
    /* LTE using t_e - force Saha equation for all ions including macro atoms */
    int save_macro_ioniz_mode = geo.macro_ioniz_mode;
    geo.macro_ioniz_mode = MACRO_IONIZ_MODE_NO_ESTIMATORS;
    ireturn = nebular_concentrations (xplasma, NEBULARMODE_TE);
    geo.macro_ioniz_mode = save_macro_ioniz_mode;
  }
  else if (mode == IONMODE_LTE_ITERATE)
  {
    /* LTE with heating/cooling balance.  The approach is:
       1) Find t_e where heating = cooling, with Saha ionization
       recalculated at each trial temperature AND MC heating scaled
       to reflect the new densities.  This makes heating and cooling
       self-consistent at every trial temperature.
       2) Apply gain damping to the temperature.
       3) Blend the LTE densities with the old densities using gain^2
       to damp the ionization-opacity feedback loop.
       Force Saha equation for all ions including macro atoms. */
    int save_macro_ioniz_mode = geo.macro_ioniz_mode;
    geo.macro_ioniz_mode = MACRO_IONIZ_MODE_NO_ESTIMATORS;

    update_old_plasma_variables (xplasma);

    double te_old = xplasma->state.t_e;
    double gain = xplasma->derived.gain;

    /* Save the current ion densities for blending later */
    double density_old[nions];
    int nion;
    for (nion = 0; nion < nions; nion++)
    {
      density_old[nion] = xplasma->state.density[nion];
    }

    /* Find t_e where heating = cooling with coupled LTE ionization.
       calc_te_lte uses zero_emit_lte which recalculates Saha ionization
       and scales MC heating at each trial temperature. */
    double te_new = calc_te_lte (xplasma, 0.7 * te_old, 1.3 * te_old);

    /* Apply gain damping */
    xplasma->state.t_e = (1 - gain) * te_old + gain * te_new;

    if (xplasma->state.t_e > TMAX)
    {
      xplasma->state.t_e = TMAX;
    }
    if (xplasma->state.t_e < MIN_TEMP)
    {
      xplasma->state.t_e = MIN_TEMP;
    }

    /* Recompute ionization and heating/cooling at the gain-damped temperature */
    nebular_concentrations (xplasma, NEBULARMODE_TE);

    /* Blend the new LTE densities with the old densities.  Because the
       Saha equation is exponentially sensitive to temperature, even modest t_e
       changes produce huge density changes (e.g. He2 shifting by factors of
       1000).  We therefore use a much smaller blending fraction for the
       densities than for the temperature, so the opacities evolve slowly
       and the heating changes smoothly between cycles.  The blending preserves
       total element abundances since both old and new densities individually
       sum to the correct element density. */
    double density_gain = gain * gain;
    if (density_gain < 0.01)
      density_gain = 0.01;
    for (nion = 0; nion < nions; nion++)
    {
      xplasma->state.density[nion] = (1 - density_gain) * density_old[nion] + density_gain * xplasma->state.density[nion];
    }
    xplasma->state.ne = get_ne (xplasma->state.density);

    convergence (xplasma);

    geo.macro_ioniz_mode = save_macro_ioniz_mode;
    ireturn = 0;
  }
  else if (mode == IONMODE_FIXED)
  {                             //  Hardwired concentrations

    ireturn = fix_concentrations (xplasma, 0);
  }
  else if (mode == IONMODE_ML93)
  {
    /* On the spot, setting te to 0.9 t_r before calculating densities */

    xplasma->derived.dt_e_old = xplasma->derived.dt_e;
    xplasma->derived.dt_e = xplasma->state.t_e - xplasma->state.t_e_old;
    xplasma->state.t_e_old = xplasma->state.t_e;
    xplasma->derived.lum_tot_old = xplasma->derived.lum_tot;
    xplasma->derived.heat_tot_old = xplasma->est.heat_tot;
    ireturn = 0;
    xplasma->state.t_e = 0.9 * xplasma->state.t_r;
    if ((ireturn = nebular_concentrations (xplasma, NEBULARMODE_ML93)))
    {
      Error ("ionization_abundances: nebular_concentrations failed to converge\n");
      Error ("ionization_abundances: j %8.2e t_e %8.2e t_r %8.2e w %8.2e\n", xplasma->est.j, xplasma->state.t_e, xplasma->state.w);
    }
    convergence (xplasma);

  }
  else if (mode == IONMODE_MATRIX_BB)
  {

    update_old_plasma_variables (xplasma);
    ireturn = one_shot (xplasma, mode);

    convergence (xplasma);
  }
  else if (mode == IONMODE_MATRIX_SPECTRALMODEL || mode == IONMODE_MATRIX_ESTIMATORS)
  {
/*  spectral_estimators does the work of getting banded W and alpha. Then oneshot gets called. */

    spectral_estimators (xplasma);
    if (modes.pi_rate_table == TRUE)
    {
      pi_rate_table_write (xplasma);
    }
    update_old_plasma_variables (xplasma);
    ireturn = one_shot (xplasma, mode);

    convergence (xplasma);
  }
  else if (mode == IONMODE_MATRIX_MULTISHOT)
  {
/*  This is a new development mode
    spectral_estimators does the work of getting banded W and alpha. Then oneshot gets called. */

    spectral_estimators (xplasma);
    update_old_plasma_variables (xplasma);
    int kkk, jjj;
    double xte[MAX_MULTISHOT + 1];
    double delta[MAX_MULTISHOT + 1];

    for (kkk = 0; kkk < MAX_MULTISHOT; kkk++)
    {
      ireturn = one_shot (xplasma, NEBULARMODE_MATRIX_SPECTRALMODEL);
      xte[kkk] = xplasma->state.t_e;
      if (kkk > 1)
      {
        delta[kkk] = (xte[kkk] - xte[kkk - 1]) / (0.5 * (xte[kkk] + xte[kkk - 1]));
        if (fabs (delta[kkk]) < DELTA_MULTISHOT)
          break;
      }
      else
      {
        delta[kkk] = 1.0;
      }
    }

    for (jjj = 0; jjj < kkk; jjj++)
    {
      Debug ("XXX -- matrix_multishot -- iteration %5d new t_e %10.3e delta %8.3f\n", jjj, xte[jjj], delta[jjj]);
    }

    convergence (xplasma);
  }
  else
  {
    Error ("ion_abundances: Could not calculate abundances for mode %d\n", mode);
    Exit (EXIT_FAILURE);
    exit (EXIT_FAILURE);        // avoids compiler warnings about return being uninitialized
  }

  return (ireturn);

}



/**********************************************************/
/**
 * @brief      checks to see whether a single cell
 * 	is or is not converging
 *
 * @param [in out] PlasmaPtr  xplasma   The cell of interest
 * @return    A number which describes the degree to which
 * the cell is converging
 *
 * @details
 * The routine attempts to determine whether a cell is
 * on the track towards a final solution by checking whether
 * the electron and radiation temperatures are getting
 * smaller with each cycle and whether the difference between
 * heating and cooling is decreasing.
 *
 * The routine returns a number between 0 and 3,
 * depending on the number of convergence checks that
 * are passed.  If all convergence tests are passed
 * then the number returned will be 0.
 *
 * The routine also adjusts the gain which controls how
 * much the electron temperature can change in a cycle.
 *
 * ### Notes ###
 *
 **********************************************************/

#define COUPLED_TE_MIN_FRAC 0.5 /* used by one_shot to decide when to use coupled_te mode */


int
convergence (PlasmaPtr xplasma)
{
  int trcheck, techeck, hccheck, whole_check;
  double min_gain, gain_damp, max_gain, gain_amp, cyc_frac;
  double epsilon;
  double net_heating;           /* this will be H-C */
  double heat_macro_coll, cool_macro_coll;      /* these are the "gross" macro-atom collisional terms */
  double heat_rad_tot, cool_rad_tot;    /* these are the remaining heating and cooling */
  double hc_denom;              /* this is the denominator; heat_rad_tot + cool_rad_tot + net macro_coll term */

  // TODO: are these values optimal?
  min_gain = 0.1;
  gain_damp = 0.7;
  epsilon = 0.05;

  trcheck = techeck = hccheck = CONVERGENCE_CHECK_PASS;
  xplasma->derived.trcheck = xplasma->derived.techeck = xplasma->derived.hccheck = CONVERGENCE_CHECK_PASS;
  // NSH 70g - zero the global variables

  /*
   * Check the convergence of the radiation temperature
   */

  xplasma->derived.converge_t_r =       // Radiation temperature check
    fabs (xplasma->state.t_r_old - xplasma->state.t_r) / (xplasma->state.t_r_old + xplasma->state.t_r);
  if (xplasma->derived.converge_t_r > epsilon)
    xplasma->derived.trcheck = trcheck = CONVERGENCE_CHECK_FAIL;

  /*
   * Check the convergence for electron temperature and heat + cooling rates
   * CHANGES:
   * --------
   * - 110919 nsh modified line below to include the adiabatic cooling in the check that heating equals cooling
   * - 111004 nsh further modification to include DR and compton cooling, now moved out of lum_tot
   * - 130722 added a fabs to the bottom, since it is now conceivable that this could be negative if
   *   cool_adiabatic is large and negative - and hence heating
   * - NSH 130711 - also changed to have fabs on top and bottom, since heating can now be negative!)
   * - NSH 130725 - moved the hc check to be within the if statement about overtemp - we cannot expect hc to
   *   converge if we are hitting the maximum temperature
   */

  if (xplasma->state.t_e < TMAX)
  {
    xplasma->derived.converge_t_e =     // Electron temperature check
      fabs (xplasma->state.t_e_old - xplasma->state.t_e) / (xplasma->state.t_e_old + xplasma->state.t_e);
    if (xplasma->derived.converge_t_e > epsilon)
      xplasma->derived.techeck = techeck = CONVERGENCE_CHECK_FAIL;

    /* Heating and cooling rates check. net_heating is the numerator for our metric */
    net_heating = xplasma->est.heat_tot + xplasma->derived.heat_shock - xplasma->est.cool_tot;

    if (geo.rt_mode == RT_MODE_MACRO)
    {
      /* In macro-atom mode, the gross collisional terms can be much larger than everything else 
         while nearly cancelling, so the convergence check passes when we are really far from 
         true thermal balance. The solution is to still calculate the net rate on the top but on 
         the bottom we have the total radiative heating and cooling plus the net collisional term. 
         This reduces to more or less the old check when the collisional terms are small. */
      heat_macro_coll = xplasma->est.heat_lines_macro + xplasma->est.heat_qrecomb_macro;
      cool_macro_coll = xplasma->derived.cool_lines_macro + xplasma->derived.cool_di_macro;
      heat_rad_tot = xplasma->est.heat_tot + xplasma->derived.heat_shock - heat_macro_coll;
      cool_rad_tot = xplasma->est.cool_tot - cool_macro_coll;
      hc_denom = fabs (heat_rad_tot) + fabs (cool_rad_tot) + fabs (heat_macro_coll - cool_macro_coll);
    }
    else
    {
      hc_denom = fabs (xplasma->est.heat_tot + xplasma->derived.heat_shock + xplasma->est.cool_tot);
    }

    if (hc_denom > 0.0)
    {
      xplasma->derived.converge_hc = fabs (net_heating) / hc_denom;
    }
    else
    {
      xplasma->derived.converge_hc = 0.0;
    }

    if (xplasma->derived.converge_hc > epsilon)
      xplasma->derived.hccheck = hccheck = CONVERGENCE_CHECK_FAIL;
  }
  else                          // If the cell has reached the maximum temperature we mark it as over-limit
  {
    xplasma->derived.techeck = techeck = xplasma->derived.hccheck = hccheck = CONVERGENCE_CHECK_OVER_TEMP;
  }

  /*
   * whole_check is the sum of the temperature checks and the heating check - the higher this is, the more convergence checks have failed.
   */

  xplasma->derived.converge_whole = whole_check = trcheck + techeck + hccheck;

  /*
   * Now we check to see if a cell is converging:
   * Converging is a situation where the change in electron temperature is dropping with time and the cell is
   * oscillating around a temperature. If that is the case, we drop the amount by which the temperature can change in
   * this cycle. Else if the cell is not converging, we increase the amount by which the temperature can change in this
   * cycle.
   */

  /*
   * The cell is converging as the electron temperature is oscillating and the change in temperature is decreasing.
   * For LTE_ITERATE or coupled_te mode, any oscillation triggers damping because the ionization-opacity feedback
   * can cause self-reinforcing oscillations where increasing the gain makes things worse.
   */
  if (xplasma->derived.dt_e_old * xplasma->derived.dt_e < 0
      && (fabs (xplasma->derived.dt_e) < fabs (xplasma->derived.dt_e_old) || geo.ioniz_mode == IONMODE_LTE_ITERATE
          || xplasma->derived.coupled_te == TRUE))
  {
    xplasma->derived.converging = CELL_CONVERGING;

    // TODO: is this optimal for converging cells? See discussion on Bug #631
    xplasma->derived.gain *= gain_damp;
    if (xplasma->derived.gain < min_gain)
      xplasma->derived.gain = min_gain;
  }
  /*
   * The cell is not converging, which means either that the temperature is consistently moving in one direction or
   * that the oscillations of the temperature have increased in the past two cycles.
   */
  else
  {
    /*
     * EP: allow the gain to increase more for the first cyc_frac * cycles to
     * allow the plasma to change temperature more rapidly -- right now this
     * is controlled by some magic numbers and should probably be fine tuned
     * to find the best numbers
     */

    xplasma->derived.converging = CELL_NOT_CONVERGING;

    cyc_frac = 0.5;

    if (geo.wcycle <= floor (cyc_frac * geo.wcycles))
    {
      gain_amp = 1.5;
      max_gain = 0.999;
    }
    else
    {
      gain_amp = 1.1;
      max_gain = 0.8;
    }

    xplasma->derived.gain *= gain_amp;
    if (xplasma->derived.gain > max_gain)
      xplasma->derived.gain = max_gain;
  }

  return (whole_check);
}



/**********************************************************/
/**
 * @brief      The routine summarizes the how well the wind is converging
 * to a solution as a whole
 *
 * @return     Always returns 0
 *
 * @details
 * Basically the routine just looks at the numbers of cells which haave passed/failed
 * the various convergence tests and writes this to the log file
 *
 * ### Notes ###
 *
 * All of the checks are done in the routine convergence, which also uses
 * the checks to set the gain for the the next cycle.  When a value for a
 * check is 0, then a particular convergence check has been passed.
 * Non-zero values represent conditions which resulted in the check being
 * failed, and may be different for different checks.
 *
 **********************************************************/

int
check_convergence (void)
{
  int n;
  int nconverge, nconverging, ntot;
  int nte, ntr, nhc;
  int nmax;
  double xconverge, xconverging;

  nconverge = nconverging = ntot = 0;
  ntr = nte = nhc = nmax = 0;

  for (n = 0; n < NPLASMA; n++)
  {
    if (wmain[plasmamain[n].nwind].inwind == W_ALL_INWIND || modes.partial_cells == PC_INCLUDE)
    {
      ntot++;
      if (plasmamain[n].derived.converge_whole == CONVERGENCE_CHECK_PASS)
        nconverge++;
      if (plasmamain[n].derived.trcheck == CONVERGENCE_CHECK_PASS)
        ntr++;
      if (plasmamain[n].derived.techeck == CONVERGENCE_CHECK_PASS)
        nte++;
      if (plasmamain[n].derived.hccheck == CONVERGENCE_CHECK_PASS)
        nhc++;
      if (plasmamain[n].derived.techeck == CONVERGENCE_CHECK_OVER_TEMP)
        nmax++;
      if (plasmamain[n].derived.converging == CELL_CONVERGING)
        nconverging++;
    }
  }

  xconverge = ((double) nconverge) / ntot;
  xconverging = ((double) nconverging) / ntot;
  geo.fraction_converged = xconverge;

  Log ("!!Check_convergence: %4d (%.3f) converged and %4d (%.3f) converging of %d cells actually in the wind\n",
       nconverge, xconverge, nconverging, xconverging, ntot);
  Log ("!!Check_convergence: t_r %4d t_e(real) %4d t_e(maxed) %4d hc(real) %4d\n", ntr, nte, nmax, nhc);
  Log_flush ();

  return (0);
}



/* An externall pointer reference used by zero_emit.  */
PlasmaPtr xxxplasma;

/* Storage for original MC-phase values used by zero_emit_lte to scale
   heating when densities change during the temperature search */
static double *lte_density_orig = NULL;
static double lte_ne_orig;
static double lte_heat_photo_orig, lte_heat_ff_orig;
static double lte_heat_comp_orig, lte_heat_ind_comp_orig;
static double lte_heat_lines_orig, lte_heat_auger_orig;
static double lte_heat_lines_macro_orig, lte_heat_photo_macro_orig;
static double lte_heat_qrecomb_macro_orig;
static double lte_heat_ch_ex_orig;


/**********************************************************/
/**
 * @brief      calculates new densities of ions in a single element of the wind
 * 	after (usually) having found the
 * 	temperature which matches heating and cooling for the previous
 * 	densities
 *
 * @param [in,out] PlasmaPtr  xplasma   The plasma cell of interest
 * @param [in] int  mode   A switch describing what ionization mode to use in determinging the
 * densities
 * @return     Always returns 0
 *
 * @details
 * This routine attempts to match heating and cooling in the wind element!
 * To do this it calls calc_te.  Based on the returned value of te, the
 * routine then calculates densities for various ions in the cell.  The densities
 * in xplasma are updated.
 *
 * ### Notes ###
 * Special exceptions are made for Zeus; it is not clear why this is necessary
 *
 * In macro-atom mode, cells where macro-atom collisional heating (collisional de-excitation
 * and three-body recombination) is more than COUPLED_TE_MIN_FRAC of the total heating use
 * calc_te_coupled. This mode re-solves the ionization and level populations at each trial
 * temperature. With the populations held fixed these collisional terms cancel the matching
 * cooling at the old temperature and t_e barely moves (see #1152). The -coupled_te switch
 * (modes.coupled_te) forces use of  calc_te_coupled in every cell. 
 * one_shot records whether it used the coupled solve in xplasma->derived.coupled_te, and
 * convergence() damps the gain on any oscillation in those cells.
 *
 * Some of the complication in this routine reflects the fact that we have
 * two sets of definitions, one for IONMODES and one for NEBULARMODES. 
 * The later governs how the routine nebular_concentrations works.
 *
 **********************************************************/

int
one_shot (PlasmaPtr xplasma, int mode)
{
  double te_old, te_new;
  double gain;
  int ions_done = FALSE;
  double heat_coll_tot;

  heat_coll_tot = xplasma->est.heat_lines_macro + xplasma->est.heat_qrecomb_macro;

  /* Use the coupled t_e solve where macro-atom collisional heating dominates (see the notes
     above); modes.coupled_te forces it in all cells */
  if ((geo.rt_mode == RT_MODE_MACRO && xplasma->est.heat_tot > 0.0 &&
       heat_coll_tot > COUPLED_TE_MIN_FRAC * xplasma->est.heat_tot) || modes.coupled_te)
    xplasma->derived.coupled_te = TRUE;
  else
    xplasma->derived.coupled_te = FALSE;

  gain = xplasma->derived.gain;

  te_old = xplasma->state.t_e;

  if (modes.zeus_connect == TRUE || modes.fixed_temp == TRUE)
  {
    // Special handling for rad_hydro where we do not want temperature updated.
    te_new = te_old;
    xxxplasma = xplasma;
    zero_emit (te_old);
    xplasma->derived.coupled_te = FALSE;        /* book-keeping so flag reflects calculation, not used */
  }

  else if (xplasma->derived.coupled_te == TRUE)
  {
    /* Find the temperature where heating and cooling match with the ionization and macro-atom
       level populations re-solved at each trial temperature. calc_te_coupled leaves the cell
       at te_new, so solve again at the gain-damped temperature. See issue #1152. */
    te_new = calc_te_coupled (xplasma, 0.7 * te_old, 1.3 * te_old, mode);
    xplasma->state.t_e = (1 - gain) * te_old + gain * te_new;

    if (xplasma->state.t_e > TMAX)
    {
      xplasma->state.t_e = TMAX;
    }
    zero_emit_coupled (xplasma->state.t_e);
    ions_done = TRUE;
  }
  else                          //Find a new teperature where heating and cooling match
  {
    te_new = calc_te (xplasma, 0.7 * te_old, 1.3 * te_old);     //compute the new t_e - no limits on where it can go
    xplasma->state.t_e = (1 - gain) * te_old + gain * te_new;   /*Allow the temperature to move by a fraction gain towards
                                                                   the equilibrium temperature */

    if (xplasma->state.t_e > TMAX)      //check to see if we have maxed out the temperature.
    {
      xplasma->state.t_e = TMAX;
    }
    zero_emit (xplasma->state.t_e);     //Get the heating and cooling rates correctly for the new temperature
  }


  /* With coupled_te the ion densities have already been computed at the new temperature */
  if (ions_done == FALSE && nebular_concentrations (xplasma, mode))
  {
    Error ("one_shot: nebular_concentrations failed to converge\n");
    Error ("one_shot: j %8.2e t_e %8.2e t_r %8.2e w %8.2e nphot %i\n", xplasma->est.j, xplasma->state.t_e, xplasma->state.t_r,
           xplasma->state.w, xplasma->est.ntot);
  }
  if (xplasma->state.ne < 0 || VERY_BIG < xplasma->state.ne)
  {
    Error ("one_shot: ne = %8.2e out of range\n", xplasma->state.ne);
  }


  return (0);
}


/**********************************************************/
/**
 * @brief  find the electron termperature for a cell where the heating and cooling 
 * would match, assuming that is between tmin and tmax.
 *
 * @param [in] PlasmaPtr  xplasma   A plasma cell in the wind
 * @param [in] double  tmin   A bracketing minimum temperature
 * @param [in] double  tmax   A bracketing mxximum temperature
 * @return     The temperature where heating and cooling match
 *
 * @details
 * The routine iterates to find the temperature in a cell, where heating and cooling are matched.
 *
 * calc_te does not modify any abundances.  It simply takes the current value of the heating in the
 * cell and adjusts the electron temperature to a value that matches the pre-calculated heating.
 *
 * ### Notes ###
 * Ion densities are NOT updated in this process.
 *
 * xxxplasma is just a way to tranmit information to zero_emit
 *
 **********************************************************/

double
calc_te (PlasmaPtr xplasma, double tmin, double tmax)
{
  double z1, z2;
  int ierr = FALSE;


  /* we assign a plasma pointer here to a fixed structure because
   * we need to call zbrent and we cannot pass the xplasma ptr directly
   */

  xxxplasma = xplasma;

  xplasma->state.t_e = tmin;
  z1 = zero_emit (tmin);
  xplasma->state.t_e = tmax;
  z2 = zero_emit (tmax);

  /* The way this works is that if we have a situation where the cooling
   * at tmax and tmin brackets the heating, then we use zbrent to improve
   * the estimated temperature, but if not we chose the best direction
   */

  if ((z1 * z2 < 0.0))
  {                             // Then the interval is bracketed
    xplasma->state.t_e = zero_find (zero_emit2, tmin, tmax, 50., &ierr);
    if (ierr)
    {
      Error ("calc_te: zero_find failed to find a temperature\n");
    }

  }
  else if (z1 < 0.0)
  {
    /* Net cooling at both ends: move to the low T end. We used to choose the end with the smaller
       |H-C|, but this can push a net-cooling cell up to very high T at high density */
    xplasma->state.t_e = tmin;
  }
  else
  {
    xplasma->state.t_e = tmax;
  }
  /* With the new temperature in place for the cell, get the correct value of heat_tot.
     SS June  04 */

  /* At this point we know the temperature that balances heating and cooling
   * within the constraints set by tmin and tmax.
   */


  /* Update heat_tot and heat_lines for macro_bb_heating at the new temperature. 
   * We subtract the current value and then compute at the new temperature and
   * add this back */

  xplasma->est.heat_tot -= xplasma->est.heat_lines_macro;
  xplasma->est.heat_lines -= xplasma->est.heat_lines_macro;

  xplasma->est.heat_lines_macro = macro_bb_heating (xplasma, xplasma->state.t_e);

  xplasma->est.heat_tot += xplasma->est.heat_lines_macro;
  xplasma->est.heat_lines += xplasma->est.heat_lines_macro;

  /* Similarly for macro_atom_bf_heating, for both photoionization 
     and three body recombination components */

  xplasma->est.heat_tot -= xplasma->est.heat_photo_macro;
  xplasma->est.heat_photo -= xplasma->est.heat_photo_macro;
  xplasma->est.heat_tot -= xplasma->est.heat_qrecomb_macro;
  xplasma->est.heat_photo -= xplasma->est.heat_qrecomb_macro;

  xplasma->est.heat_photo_macro = macro_photo_heating (xplasma, xplasma->state.t_e);
  xplasma->est.heat_qrecomb_macro = macro_qrecomb_heating (xplasma, xplasma->state.t_e);

  xplasma->est.heat_tot += xplasma->est.heat_photo_macro;
  xplasma->est.heat_photo += xplasma->est.heat_photo_macro;
  xplasma->est.heat_tot += xplasma->est.heat_qrecomb_macro;
  xplasma->est.heat_photo += xplasma->est.heat_qrecomb_macro;


  return (xplasma->state.t_e);

}




/**********************************************************/
/**
 * @brief      Compute the cooling for a cell given a temperature t, and compare it
 * to the heating seen in the cell in the previous ionization cycle
 *
 * @param [in] double  t   A trial temperature
 * @return     The difference between the recorded heating and the cooling calculated
 * at a specifc temperature.  
 *
 * @details
 * This routine is used in the process of estimating a new temperature for a cell
 * given the
 * heating of the cell in the previous ionization cycle.  When 0 the heating
 * and cooling are matched.
 *
 * For the non-macro atom case heating is calculated as photons go through
 * the wind and is not altered by a change in temperature, however for macro
 * atoms a change in temperature affects the amount of heating as well as the 
 * cooling
 *
 *
 * ### Notes ###
 *
 * This routine is poorly named; what it does is simply calculate the
 * sum the heating that occurred during the current cycle, and calculate
 * the cooling for the input temperature given the current abundances
 * it returns the difference between these two numbers.  It does update
 * t_e in the plasma cell.
 *
 * The abundances of ions in the cell are not modified.  Results are stored
 * in the cell of interest.  This routine is used in connection with a zero
 * finding routine
 *
 * T1he equation now includes a term for non-radiative heating (heat_shock)
 * that was used for FU Ori
 *
 **********************************************************/

double
zero_emit (double t)
{
  double difference;

  /* Original method */
  xxxplasma->state.t_e = t;


  /* Correct heat_tot for the change in temperature. SS June 04. */
  xxxplasma->est.heat_tot -= xxxplasma->est.heat_lines_macro;
  xxxplasma->est.heat_lines -= xxxplasma->est.heat_lines_macro;

  xxxplasma->est.heat_lines_macro = macro_bb_heating (xxxplasma, t);

  xxxplasma->est.heat_tot += xxxplasma->est.heat_lines_macro;
  xxxplasma->est.heat_lines += xxxplasma->est.heat_lines_macro;

  /* Similarly for macro_atom_bf_heating, recompute for both photoionization
     and three body recombination components */

  xxxplasma->est.heat_tot -= xxxplasma->est.heat_photo_macro;
  xxxplasma->est.heat_photo -= xxxplasma->est.heat_photo_macro;
  xxxplasma->est.heat_tot -= xxxplasma->est.heat_qrecomb_macro;
  xxxplasma->est.heat_photo -= xxxplasma->est.heat_qrecomb_macro;

  xxxplasma->est.heat_photo_macro = macro_photo_heating (xxxplasma, t);
  xxxplasma->est.heat_qrecomb_macro = macro_qrecomb_heating (xxxplasma, t);

  xxxplasma->est.heat_tot += xxxplasma->est.heat_photo_macro;
  xxxplasma->est.heat_photo += xxxplasma->est.heat_photo_macro;
  xxxplasma->est.heat_tot += xxxplasma->est.heat_qrecomb_macro;
  xxxplasma->est.heat_photo += xxxplasma->est.heat_qrecomb_macro;


  /* Finished macro atom corrections. Now compute the total cooling and heating - cooling */

  cooling (xxxplasma, t);

  difference = xxxplasma->est.heat_tot + xxxplasma->derived.heat_shock - xxxplasma->est.cool_tot;

  return (difference);
}

/**********************************************************/
/**
 * @brief     A wrapper function used by zero_find as part the 
 * calculation of a new temperature for a plasma cell
 *
 * @param [in] double  t   A trial temperature
 * @param [in] void *params
 * @return     The difference between the recorded heating and the cooling calculated
 * at a specifc temperature.  
 *
 * @details
 *
 * See zero_emit
 *
 * ### Notes ###
 *
 **********************************************************/


double
zero_emit2 (double t, void *params)
{
  return (zero_emit (t));
}


/* Storage used by zero_emit_coupled: the ionization mode, and the parts of the
   heating that were calculated during the MC transport, i.e. everything except the
   macro-atom terms and charge exchange heating, which are recomputed at each trial temperature */
static int coupled_mode;
static double coupled_heat_tot_mc, coupled_heat_lines_mc, coupled_heat_photo_mc;


/**********************************************************/
/**
 * @brief      Calculate heating - cooling for a trial temperature, re-solving
 * the ionization and macro-atom level populations at that temperature.
 *
 * @param [in] double  t   A trial temperature
 * @return     The difference between heating and cooling at temperature t
 *
 * @details
 * In a dense plasma the macro-atom collisional terms (collisional de-excitation
 * and three-body recombination heating, collisional excitation and ionization
 * cooling) are much larger than the radiative terms. If the level populations
 * are held fixed, these terms cancel exactly at the temperature for which the
 * populations were computed, so zero_emit returns a root at the old temperature
 * whatever the radiative heating is (issue #1152). Here the populations are
 * re-solved at each trial temperature, so the collisional terms cancel at every
 * temperature and the root is set by the radiative heating and cooling.
 *
 * The heating calculated in the Monte Carlo transport is held fixed, as in zero_emit. Charge
 * exchange heating is an exception: it is recomputed at each trial temperature and added here.
 *
 **********************************************************/

double
zero_emit_coupled (double t)
{
  xxxplasma->state.t_e = t;

  if (nebular_concentrations (xxxplasma, coupled_mode))
  {
    Error ("zero_emit_coupled: nebular_concentrations failed to converge at t_e %8.2e in cell %d\n", t, xxxplasma->nplasma);
  }

  xxxplasma->est.heat_lines_macro = macro_bb_heating (xxxplasma, t);
  xxxplasma->est.heat_photo_macro = macro_photo_heating (xxxplasma, t);
  xxxplasma->est.heat_qrecomb_macro = macro_qrecomb_heating (xxxplasma, t);

  xxxplasma->est.heat_lines = coupled_heat_lines_mc + xxxplasma->est.heat_lines_macro;
  xxxplasma->est.heat_photo = coupled_heat_photo_mc + xxxplasma->est.heat_photo_macro + xxxplasma->est.heat_qrecomb_macro;
  xxxplasma->est.heat_tot =
    coupled_heat_tot_mc + xxxplasma->est.heat_ch_ex + xxxplasma->est.heat_lines_macro + xxxplasma->est.heat_photo_macro +
    xxxplasma->est.heat_qrecomb_macro;

  cooling (xxxplasma, t);

  return (xxxplasma->est.heat_tot + xxxplasma->derived.heat_shock - xxxplasma->est.cool_tot);
}


/**********************************************************/
/**
 * @brief     A wrapper function for zero_emit_coupled used by zero_find
 *
 * @param [in] double  t   A trial temperature
 * @param [in] void *params   Not used
 * @return     The difference between heating and cooling
 *
 **********************************************************/

double
zero_emit_coupled2 (double t, void *params)
{
  return (zero_emit_coupled (t));
}


/**********************************************************/
/**
 * @brief  Find the electron temperature where heating and cooling match,
 * re-solving the ionization and level populations at each trial temperature
 *
 * @param [in] PlasmaPtr  xplasma   A plasma cell in the wind
 * @param [in] double  tmin   A bracketing minimum temperature
 * @param [in] double  tmax   A bracketing maximum temperature
 * @param [in] int  mode   The nebular mode passed to nebular_concentrations
 * @return     The temperature where heating and cooling match
 *
 * @details
 * This is calc_te with zero_emit_coupled in place of zero_emit. Unlike
 * calc_te, it modifies the ion densities and level populations, which are
 * left at the values for the returned temperature.
 *
 **********************************************************/

double
calc_te_coupled (PlasmaPtr xplasma, double tmin, double tmax, int mode)
{
  double z1, z2;
  int ierr = FALSE;

  xxxplasma = xplasma;
  coupled_mode = mode;

  /* heat_tot already includes heat_ch_ex (see matrix_ion_populations). It is removed from the
     fixed part here because nebular_concentrations recomputes it at each trial temperature,
     and zero_emit_coupled adds the current value back */
  coupled_heat_tot_mc =
    xplasma->est.heat_tot - xplasma->est.heat_ch_ex - xplasma->est.heat_lines_macro - xplasma->est.heat_photo_macro -
    xplasma->est.heat_qrecomb_macro;
  coupled_heat_lines_mc = xplasma->est.heat_lines - xplasma->est.heat_lines_macro;
  coupled_heat_photo_mc = xplasma->est.heat_photo - xplasma->est.heat_photo_macro - xplasma->est.heat_qrecomb_macro;

  z1 = zero_emit_coupled (tmin);
  z2 = zero_emit_coupled (tmax);

  if (z1 * z2 < 0.0)
  {
    xplasma->state.t_e = zero_find (zero_emit_coupled2, tmin, tmax, 50., &ierr);
    if (ierr)
    {
      Error ("calc_te_coupled: zero_find failed to find a temperature\n");
    }
  }
  else if (z1 < 0.0)
  {
    /* Net cooling at both ends: move to the cold end. Choosing the end with the smaller
       |H-C| can walk a net-cooling cell up to very high T at high density */
    xplasma->state.t_e = tmin;
  }
  else
  {
    xplasma->state.t_e = tmax;
  }

  zero_emit_coupled (xplasma->state.t_e);

  return (xplasma->state.t_e);
}


/**********************************************************/
/**
 * @brief      Calculate heating - cooling for a trial temperature,
 * updating LTE ionization at each trial temperature.
 *
 * @param [in] double  t   A trial temperature
 * @return     The difference between heating and cooling at temperature t
 * with LTE ionization calculated at t.
 *
 * @details
 * This is similar to zero_emit, but recalculates LTE ionization at each
 * trial temperature using the Saha equation. This properly couples the
 * temperature and ionization for LTE calculations.
 *
 * The routine assumes geo.macro_ioniz_mode has been set to
 * MACRO_IONIZ_MODE_NO_ESTIMATORS by the caller so that Saha is applied
 * to all ions including macro atoms.
 *
 **********************************************************/

double
zero_emit_lte (double t)
{
  double difference;
  double scaled_heat_photo, scaled_heat_auger;
  double ne_ratio;
  int nion;
  double density_min = 1.e-30;

  xxxplasma->state.t_e = t;

  /* Update ionization to LTE at this trial temperature */
  nebular_concentrations (xxxplasma, NEBULARMODE_TE);

  /* Scale MC-phase heating to reflect the new densities from Saha.
     The MC heating was accumulated with the original densities, but
     the Saha equation has now changed them.  We scale per-ion heating
     by the density ratio and ne-dependent heating by the ne ratio. */

  ne_ratio = (lte_ne_orig > 0) ? xxxplasma->state.ne / lte_ne_orig : 1.0;

  /* Scale per-ion photoionization heating */
  scaled_heat_photo = 0.0;
  for (nion = 0; nion < nions; nion++)
  {
    if (lte_density_orig[nion] > density_min)
    {
      scaled_heat_photo += xxxplasma->est.heat_ion[nion] * xxxplasma->state.density[nion] / lte_density_orig[nion];
    }
    else
    {
      scaled_heat_photo += xxxplasma->est.heat_ion[nion];
    }
  }
  xxxplasma->est.heat_photo = scaled_heat_photo;

  /* Scale per-ion Auger (inner shell) heating */
  scaled_heat_auger = 0.0;
  for (nion = 0; nion < nions; nion++)
  {
    if (lte_density_orig[nion] > density_min)
    {
      scaled_heat_auger += xxxplasma->est.heat_inner_ion[nion] * xxxplasma->state.density[nion] / lte_density_orig[nion];
    }
    else
    {
      scaled_heat_auger += xxxplasma->est.heat_inner_ion[nion];
    }
  }
  xxxplasma->est.heat_auger = scaled_heat_auger;

  /* Scale ne-dependent heating */
  xxxplasma->est.heat_ff = lte_heat_ff_orig * ne_ratio;
  xxxplasma->est.heat_comp = lte_heat_comp_orig * ne_ratio;
  xxxplasma->est.heat_ind_comp = lte_heat_ind_comp_orig * ne_ratio;

  /* Scale non-macro line heating by ne ratio */
  double non_macro_lines = lte_heat_lines_orig - lte_heat_lines_macro_orig;
  xxxplasma->est.heat_lines = non_macro_lines * ne_ratio;

  /* Reconstruct heat_tot from scaled components (without macro yet) */
  xxxplasma->est.heat_tot = xxxplasma->est.heat_photo + xxxplasma->est.heat_auger
    + xxxplasma->est.heat_ff + xxxplasma->est.heat_comp + xxxplasma->est.heat_ind_comp + xxxplasma->est.heat_lines + lte_heat_ch_ex_orig;

  /* Now subtract the original macro contributions (which are included
     in the scaled heat_photo and heat_lines above) and replace with
     freshly computed macro heating at the new temperature and densities */
  /* note that we have to include collisional recombination (qrecomb) */
  xxxplasma->est.heat_photo -= lte_heat_photo_macro_orig;
  xxxplasma->est.heat_photo -= lte_heat_qrecomb_macro_orig;

  xxxplasma->est.heat_photo_macro = macro_photo_heating (xxxplasma, t);
  xxxplasma->est.heat_photo += xxxplasma->est.heat_photo_macro;

  xxxplasma->est.heat_qrecomb_macro = macro_qrecomb_heating (xxxplasma, t);
  xxxplasma->est.heat_photo += xxxplasma->est.heat_qrecomb_macro;

  xxxplasma->est.heat_lines_macro = macro_bb_heating (xxxplasma, t);

  xxxplasma->est.heat_lines += xxxplasma->est.heat_lines_macro;

  /* Reconstruct heat_tot with macro corrections */
  xxxplasma->est.heat_tot = xxxplasma->est.heat_photo + xxxplasma->est.heat_auger
    + xxxplasma->est.heat_ff + xxxplasma->est.heat_comp + xxxplasma->est.heat_ind_comp + xxxplasma->est.heat_lines + lte_heat_ch_ex_orig;

  cooling (xxxplasma, t);

  difference = xxxplasma->est.heat_tot + xxxplasma->derived.heat_shock - xxxplasma->est.cool_tot;

  return (difference);
}

/**********************************************************/
/**
 * @brief     A wrapper function for zero_emit_lte used by zero_find
 *
 * @param [in] double  t   A trial temperature
 * @param [in] void *params   Not used
 * @return     The difference between heating and cooling
 *
 **********************************************************/

double
zero_emit_lte2 (double t, void *params)
{
  return (zero_emit_lte (t));
}


/**********************************************************/
/**
 * @brief  Find the electron temperature for LTE where heating and cooling
 * match, properly coupling temperature and ionization.
 *
 * @param [in] PlasmaPtr  xplasma   A plasma cell in the wind
 * @param [in] double  tmin   A bracketing minimum temperature
 * @param [in] double  tmax   A bracketing maximum temperature
 * @return     The temperature where heating and cooling match with LTE ionization
 *
 * @details
 * This is similar to calc_te, but uses zero_emit_lte which recalculates
 * LTE ionization at each trial temperature. This ensures that the temperature
 * found is self-consistent with LTE ionization.
 *
 * Unlike calc_te, this routine DOES modify ion densities as it searches
 * for the equilibrium temperature.
 *
 **********************************************************/

double
calc_te_lte (PlasmaPtr xplasma, double tmin, double tmax)
{
  double z1, z2;
  double heat1, cool1, heat2, cool2;
  int ierr = FALSE;
  int bracketed = TRUE;

  xxxplasma = xplasma;

  /* Save original MC-phase heating values and ion densities.
     These are used by zero_emit_lte to scale heating when Saha
     ionization changes the densities at each trial temperature. */
  int nion;
  if (lte_density_orig == NULL)
  {
    lte_density_orig = calloc (nions, sizeof (double));
  }
  for (nion = 0; nion < nions; nion++)
  {
    lte_density_orig[nion] = xplasma->state.density[nion];
  }
  lte_ne_orig = xplasma->state.ne;
  lte_heat_photo_orig = xplasma->est.heat_photo;
  lte_heat_ff_orig = xplasma->est.heat_ff;
  lte_heat_comp_orig = xplasma->est.heat_comp;
  lte_heat_ind_comp_orig = xplasma->est.heat_ind_comp;
  lte_heat_lines_orig = xplasma->est.heat_lines;
  lte_heat_auger_orig = xplasma->est.heat_auger;
  lte_heat_lines_macro_orig = xplasma->est.heat_lines_macro;
  lte_heat_photo_macro_orig = xplasma->est.heat_photo_macro;
  lte_heat_qrecomb_macro_orig = xplasma->est.heat_qrecomb_macro;
  lte_heat_ch_ex_orig = xplasma->est.heat_ch_ex;

  /* Evaluate heating-cooling difference at bracket endpoints */
  xplasma->state.t_e = tmin;
  z1 = zero_emit_lte (tmin);
  heat1 = xxxplasma->est.heat_tot;
  cool1 = xxxplasma->est.cool_tot;

  xplasma->state.t_e = tmax;
  z2 = zero_emit_lte (tmax);
  heat2 = xxxplasma->est.heat_tot;
  cool2 = xxxplasma->est.cool_tot;

  if ((z1 * z2 < 0.0))
  {                             // Then the interval is bracketed
    xplasma->state.t_e = zero_find (zero_emit_lte2, tmin, tmax, 50., &ierr);
    if (ierr)
    {
      Error ("calc_te_lte: zero_find failed to find a temperature\n");
    }
  }
  else
  {
    /* Root not bracketed. This indicates a fundamental mismatch between the
       heating (from MC phase) and what LTE cooling can provide. */
    bracketed = FALSE;

    Error ("calc_te_lte: Root not bracketed for cell %d\n", xplasma->nplasma);
    Error ("calc_te_lte:   At tmin=%.0f K: heat=%.2e cool=%.2e diff=%.2e\n", tmin, heat1, cool1, z1);
    Error ("calc_te_lte:   At tmax=%.0f K: heat=%.2e cool=%.2e diff=%.2e\n", tmax, heat2, cool2, z2);

    /* Move towards the root: to tmin if the cell is net cooling at both ends, otherwise to tmax */
    if (z1 < 0.0)
    {
      xplasma->state.t_e = tmin;
      Error ("calc_te_lte:   Using tmin=%.0f K (net cooling at both ends)\n", tmin);
    }
    else
    {
      xplasma->state.t_e = tmax;
      Error ("calc_te_lte:   Using tmax=%.0f K (net heating at both ends)\n", tmax);
    }
  }

  /* Ensure ionization and heating/cooling are set correctly at the final temperature.
     zero_emit_lte will call nebular_concentrations and cooling. */
  zero_emit_lte (xplasma->state.t_e);

  /* Store whether we found a proper solution */
  xplasma->derived.trcheck = bracketed ? 0 : 1;

  return (xplasma->state.t_e);
}
