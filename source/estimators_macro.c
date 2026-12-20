
/***********************************************************/
/** @file  estimators_macro.c
 * @author Stuart Sim, James Matthews
 * @date   January, 2018
 *
 * @brief  Routines for dealing with macro-atom and simple-atom 
 *         Monte Carlo estimators. Consult sections 3.3 and 3.4 of 
 *         Matthews Phd Thesis: 
 *         \htmlonly
 *         <a href="https://doi.org/10.5281/zenodo.1256805">
 *         <img src="https://zenodo.org/badge/DOI/10.5281/zenodo.1256805.svg" 
 *         alt="DOI"></a>
 *         \endhtmlonly
 *
 * #Notes
 * This file includes both the routines to accumulate the data 
 * for creating the estimator during ionization cycles, but
 * also the routine mormalize_macro_estimators, which does
 * the normalization
 ***********************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "atomic.h"
#include "sirocco.h"




/**********************************************************/
/**
 * @brief increment the matom bound-free estimators
 *
 * @param [in] WindPtr  one pointer to cell
 * @param [in] PhotPtr  p the packet
 * @param [in] double  ds the path length
 * @return 0
 *
 * @details
 * increment the bound-free estimators as needed for the macro atom calculations. Whenever a packet
 * travels a path length ds through a shell the estimator for all bound-free
 * processes where the packet frequency is above the threshold frequency
 * is incremented. The estimator is not normalised here. That is done later.
 *
 * ### Notes ###
 * The estimators are not normalised by this routine.
 *
 * This routine also computes the total heating rate due
 * to simple ions.  Therefore the routine update_banded_esitmators is called
 * even for the simple non-macro atom case.
 * 
 * The bound-free estimators are described in section 3.3.3.1 Matthews Phd Thesis.
 *
 * bf_esimators_increment expects p
 * to be a co-moving frame photon and ds to be a co-moving frame path length
 * 
 **********************************************************/

int
bf_estimators_increment (WindPtr one, PhotPtr p, double ds)
{
  double freq_av;
  double weight_of_packet;
  double x, ft;
  double y, yy;
  double exponential, heat_contribution;
  int n, m, llvl, nn;
  double density;
  double abs_cont;
  int nplasma, ndom;
  PlasmaPtr xplasma;
  MacroPtr mplasma;

  llvl = 0;
  density = 0.0;

  nplasma = one->nplasma;
  xplasma = &plasmamain[nplasma];
  mplasma = &macromain[xplasma->nplasma];
  ndom = one->ndom;

  freq_av = p->freq;

  if (p->freq > xplasma->est.max_freq)
    xplasma->est.max_freq = p->freq;

  if (modes.save_cell_stats && ncstat > 0)
  {
    save_photon_stats (one, p, ds, p->w);
  }


  update_banded_estimators (xplasma, p, ds, p->w, ndom);
  update_flux_estimators (xplasma, p, ds, p->w, ndom);


  /* check that j and ave freq give sensible numbers */
  if (sane_check (xplasma->est.j) || sane_check (xplasma->est.ave_freq))
  {
    Error ("bf_estimators_increment:sane_check Problem with j %g or ave_freq %g\n", xplasma->est.j, xplasma->est.ave_freq);
  }



  for (nn = 0; nn < xplasma->state.kbf_nuse; nn++)
  {
    n = xplasma->state.kbf_use[nn];
    ft = phot_top[n].freq[0];   //This is the edge frequency (SS)

    if (ion[phot_top[n].nion].phot_info > 0)    //topbase or hybrid
    {
      llvl = phot_top[n].nlev;  //Returning lower level = correct (SS)
      density = den_config (xplasma, llvl);
    }
    else if (ion[phot_top[n].nion].phot_info == 0)      //vfky
    {
      density = xplasma->state.density[phot_top[n].nion];
      llvl = 0;                 // shouldn't ever be used 
    }

    if (kap_bf[nn] > 0.0 && (freq_av > ft))     // does the photon cause bf heating?
    {

      if (phot_top[n].macro_info == TRUE && geo.macro_simple == FALSE)  // it is a macro atom
      {

        x = kap_bf[nn] / (density * zdom[ndom].fill);   //this is the cross section

        /* Now identify which of the BF processes from this level this is. */

        m = 0;
        while (m < xconfig[llvl].n_bfu_jump && xconfig[llvl].bfu_jump[m] != n)
          m++;

        // m should now be the label to identify which of the bf processes from llvl
        // this is. Check that it is reasonable

        if (m > xconfig[llvl].n_bfu_jump - 1)
        {
          Error ("bf_estimators_increment: could not identify bf transition. Abort. \n");
          Exit (0);
        }

        // Now calculate the contributions and add them on.
        weight_of_packet = p->w;
        y = weight_of_packet * x * ds;

        exponential = y * exp (-H_OVER_K * (freq_av - ft) / xplasma->state.t_e);

        /* Increment the photoionization rate estimator */

        mplasma->est.gamma[xconfig[llvl].bfu_indx_first + m] += y / freq_av;

        mplasma->est.alpha_st[xconfig[llvl].bfu_indx_first + m] += exponential / freq_av;

        mplasma->est.gamma_e[xconfig[llvl].bfu_indx_first + m] += y / ft;

        mplasma->est.alpha_st_e[xconfig[llvl].bfu_indx_first + m] += exponential / ft;

        /* Now record the contribution to the energy absorbed by macro atoms allowing
           for the filling factor. */

        yy = y * den_config (xplasma, llvl) * zdom[ndom].fill;

        mplasma->est.matom_abs[phot_top[n].uplev] += abs_cont = yy * ft / freq_av;

        xplasma->est.kpkt_abs += yy - abs_cont;

        /* Check for packets that appear to travelling  
           suspiciously large optical depth in the continuum */

        if ((yy / weight_of_packet) > 50)
        {
          Log ("bf_estimator_increment: A packet (%d) in cell %d (%d) survived an optical depth of %g\n", p->np, p->grid, wmain[p->grid],
               yy / weight_of_packet);
          Log ("bf_estimator_increment: freq_av %g, ft %g   yy %g  weight %g\n", freq_av, ft, yy, weight_of_packet);
        }
      }

      else                      // it is a simple ion
      {
        /* Now we are dealing with the heating due to the bf continua of simple ions. No stimulated
           recombination is included here. (SS, Apr 04) */
        if (density > DENSITY_PHOT_MIN)
        {
          x = sigma_phot (&phot_top[n], freq_av);

          weight_of_packet = p->w;
          y = weight_of_packet * x * ds;


          /* JM1411 -- added filling factor - density enhancement cancels with zdom[ndom].fill */
          xplasma->est.heat_photo += heat_contribution = y * density * (1.0 - (ft / freq_av)) * zdom[ndom].fill;

          xplasma->est.heat_tot += heat_contribution;
          /* This heat contribution is also the contibution to making k-packets in this volume. So we record it. */

          xplasma->est.kpkt_abs += heat_contribution;

          /* development (-pi_rate_table): the direct photoionization estimator for this
             simple ion, which is otherwise only accumulated without macro atoms (in radiation).  As there,
             it is the number of photoionizations per unit volume */
          if (modes.pi_rate_table == TRUE)
          {
            if (modes.direct_ground_only == FALSE || is_ground_pi_xsection (&phot_top[n]))
            {
              xplasma->est.ioniz[phot_top[n].nion] += y * density * zdom[ndom].fill / (PLANCK * freq_av * xplasma->state.vol);
            }
          }
        }
      }
    }
  }

  /* JM1411 -- the below processes have the factor zdom[ndom].fill incorporated directly
     into the kappa subroutines */

  if (xplasma->nwind < 0)
  {
    Error ("bf_estimators: Bad plasma cell %d  %d\n", xplasma->nplasma, xplasma->nwind);
    return (0);
  }

  /* Now for contribution to heating due to ff processes. (SS, Apr 04) */

  weight_of_packet = p->w;

  y = weight_of_packet * kappa_ff (xplasma, freq_av) * ds;

  xplasma->est.heat_ff += heat_contribution = y;        // record ff hea   

  /* This heat contribution is also the contibution to making k-packets in this volume. So we record it. */
  /* JM 2402 note that previously we incorrectly included Compton processes in kpkt_abs, which could lead to large 
     amounts of radiation coming out incorrectly in other k->r channels in spectral cycles */
  xplasma->est.kpkt_abs += heat_contribution;



  /* Now for contribution to heating due to compton processes. (JM, Sep 013) */

  y = weight_of_packet * kappa_comp (xplasma, freq_av) * ds;

  xplasma->est.heat_comp += y;  // record the compton heating
  heat_contribution += y;       // add compton to the heat contribution


  /* Now for contribution to heating due to induced compton processes. (JM, Sep 013) */

  y = weight_of_packet * kappa_ind_comp (xplasma, freq_av) * ds;

  xplasma->est.heat_ind_comp += y;      // record the induced compton heating
  heat_contribution += y;       // add induced compton to the heat contribution



  xplasma->est.heat_tot += heat_contribution;   // heat contribution is the contribution from compton, ind comp and ff processes

  return (0);
}


/**********************************************************/
/**
 * @brief increment the matom bound-bound estimators 
 *
 * @param [in] WindPtr  one   pointer to cell
 * @param [in] PhotPtr  p   the packet
 * @param [in] double  tau_sobolev   optical depth of line
 * @param [in] double  dvds   velocity gradient
 * @param [in] int  nn   the label for the line in question
 * @return   0 on success
 *           1 if the line was a "simple" line.  The routine should not have
 * 	           been called if that was the case.
 *
 * @details
*   increment the matom bound-bound estimators as needed for the macro atom calculations. Whenever a packet
 *  comes into resonance with a line this routine is called WHETHER OR NOT
 *  the packet interacts with the line.
 *  The estimator is not normalised here. That is done later.
 *
 * ### Notes ###
 * The estimators are not normalised by this routine
 *
 **********************************************************/

int
bb_estimators_increment (WindPtr one, PhotPtr p, double tau_sobolev, double dvds, int nn)
{
  int llvl;
  int n;
  struct lines *line_ptr;
  double weight_of_packet;
  double y;
  int nmax;

  PlasmaPtr xplasma;
  MacroPtr mplasma;

  xplasma = &plasmamain[one->nplasma];
  mplasma = &macromain[xplasma->nplasma];


  line_ptr = lin_ptr[nn];

  if (line_ptr->macro_info == FALSE || geo.macro_simple == TRUE)
    return (-1);

  /* Start by identifying which estimator we want. Get lower level of
     transition . */

  llvl = line_ptr->nconfigl;

  /* Now find which of the bb transition from level llvl this is. */


  nmax = xconfig[llvl].n_bbu_jump;

  n = 0;
  while (n < nmax && line[xconfig[llvl].bbu_jump[n]].where_in_list != nn)
    n++;

  if (n == nmax)
  {
    Error ("bb_estimators_increment: could not identify bb transition. Abort. \n");
    Exit (0);
  }


  weight_of_packet = p->w;
  dvds = fabs (dvds);

  if (tau_sobolev > 0.00001)
  {
    y = weight_of_packet * (1. - exp (-tau_sobolev)) / tau_sobolev / dvds;
  }
  else
  {
    y = weight_of_packet / dvds;
  }

  if (y >= 0)
  {
    mplasma->est.jbar[xconfig[llvl].bbu_indx_first + n] += y;
  }
  else
  {
    Error ("bb_estimators_increment: trying to add negative contribution to jbar. %e. See #436\n", y);
    return (0);
  }

  /* Record contribution to energy absorbed by macro atoms. */

  mplasma->est.matom_abs[line_ptr->nconfigu] += weight_of_packet * (1. - exp (-tau_sobolev));

  return (0);
}

/**********************************************************/
/**
 * @brief the routine to normalise the matom bb and bf estimators. 
 *
 * @param [in, out] PlasmaPtr xplasma  The plasma (and associated macro) cell to normalise
 *
 * @return 0
 *
 * @details
*  This routine normalises the bb and bf mc estimators needed
 * for the macro atom jumping probabilities. During the main mc
 * simulation these were stored unnormalised. They are now
 * normalised and moved into the "old" slots for use in the next
 * iteration. The current slots are reset to zero for use in the
 * next iteration.
 *
 * It is performed as part of the wind update stage
 * of Sirocco. The estimators should only be changed during the ionisation
 * cycles - after that they should be fixed.
 * It also now computes the bf heating rate using the normalised
 * estimators. heat_tot and heat_photo are incremented but nothing else
 * is for now.
 *
 * ### Notes ###
 * 
 * ksl -- This routine loops over nlte_levels, which in principle
 * could include non-macro ions, but that should not matter 
 * since nbfu_jumps will be zero for these.
 *
 **********************************************************/

int
normalise_macro_estimators (PlasmaPtr xplasma)
{
  double invariant_volume_time;
  int i, j, nlev_upper;
  double stimfac, stim_correction, line_freq, stat_weight_ratio;
  double heat_contribution, lower_density, upper_density;
  WindPtr one;
  MacroPtr mplasma;

  mplasma = &macromain[xplasma->nplasma];
  one = &wmain[xplasma->nwind];

  /* one->vol contains the CMF volume. This converts it to
     observer frame volume, or perhaps more correctly, it calculates the
     Lorentz invariant quantity (Delta V Delta t). Because Delta t_obs == 1
     in the code, (Delta V Delta t) == (Delta V_obs * 1.0).
     Note, this is also equivalent to multiplying Delta V_cmf by Delta t_cmf,
     which is Delta t_obs / gamma, i.e. 1.0/gamma. All other quantities that
     have been incremented should have been done so with CMF values.
   */

  invariant_volume_time = one->vol / one->xgamma_cen;

  /* bf estimators. During the mc calculation the quantity stored
     was weight * cross-section * path-length / frequency.
     To normalise this we need to put in:
     1 / h  (Planck constant)
     1 / Volume
     1 / Time
     I think that the weights are chosen such that Time = 1.
     So the normalisation of gamma and gamma_e is easy.
   */

  /* For the alpha_st estimators (stimulated recombination) the
     estimator also needs to be multiplied by a temperature
     dependent factor which is almost, but not quite, given by
     the LTE population ratio. The multiplicative factor
     is given by: */

  stimfac = 0.5 * pow (PLANCK * PLANCK / 2. / PI / MELEC / BOLTZMANN / xplasma->state.t_e, 3. / 2.);

  for (i = 0; i < nlte_levels; i++)
  {
    for (j = 0; j < xconfig[i].n_bfu_jump; j++)
    {
      mplasma->state.gamma_old[xconfig[i].bfu_indx_first + j] = mplasma->est.gamma[xconfig[i].bfu_indx_first + j] / PLANCK / invariant_volume_time;     // normalize by invariant_volume_time

      mplasma->state.gamma_e_old[xconfig[i].bfu_indx_first + j] =
        mplasma->est.gamma_e[xconfig[i].bfu_indx_first + j] / PLANCK / invariant_volume_time;

      mplasma->est.gamma[xconfig[i].bfu_indx_first + j] = 0.0;  //re-initialise for next iteration
      mplasma->est.gamma_e[xconfig[i].bfu_indx_first + j] = 0.0;

      /* For the stimulated recombination parts we need the the
         ratio of statistical weights too. For free electron statistical
         weight = 2 is included in stimfac above. */

      stat_weight_ratio = xconfig[i].g / xconfig[phot_top[xconfig[i].bfu_jump[j]].uplev].g;

      mplasma->state.alpha_st_old[xconfig[i].bfu_indx_first + j] =
        mplasma->est.alpha_st[xconfig[i].bfu_indx_first + j] * stimfac * stat_weight_ratio / PLANCK / invariant_volume_time;
      mplasma->est.alpha_st[xconfig[i].bfu_indx_first + j] = 0.0;

      mplasma->state.alpha_st_e_old[xconfig[i].bfu_indx_first + j] =
        mplasma->est.alpha_st_e[xconfig[i].bfu_indx_first + j] * stimfac * stat_weight_ratio / PLANCK / invariant_volume_time;
      mplasma->est.alpha_st_e[xconfig[i].bfu_indx_first + j] = 0.0;

      /* For continuua whose edges lie beyond freqmin assume that gamma
         is given by a black body. */

      /* For now place the limit at 7.5e12 which is 400000AA */
      /* Try also doing it for very high energy ones - greater than 50eV: 1.2e16 since up there the statistics of the estimators are very poor at the moment.
         Ideally we don't want to have this so should probably switch this back sometime (SS August 05) !!!BUG */

      if (phot_top[xconfig[i].bfu_jump[j]].freq[0] < 7.5e12 || phot_top[xconfig[i].bfu_jump[j]].freq[0] > 5e18)
      {
        mplasma->state.gamma_old[xconfig[i].bfu_indx_first + j] = get_gamma (&phot_top[xconfig[i].bfu_jump[j]], xplasma);
        mplasma->state.gamma_e_old[xconfig[i].bfu_indx_first + j] = get_gamma_e (&phot_top[xconfig[i].bfu_jump[j]], xplasma);
        mplasma->state.alpha_st_e_old[xconfig[i].bfu_indx_first + j] = get_alpha_st_e (&phot_top[xconfig[i].bfu_jump[j]], xplasma);
        mplasma->state.alpha_st_old[xconfig[i].bfu_indx_first + j] = get_alpha_st (&phot_top[xconfig[i].bfu_jump[j]], xplasma);
      }
    }

    /* That deals with the bf jumps. Now need to sort out the bb jumps. */

    /* For bb jumps the normalisation requires:
       1/ 4 PI
       1/ Volume
       1/ Time
       c / nu  - to convert dvds^-1 to dnuds^-1

       Also, I'm putting the correction factor for stimulated emission in here - so that it doesn't have to be
       computed in the macro atom jumping probabilities.
     */

    for (j = 0; j < xconfig[i].n_bbu_jump; j++)
    {
      nlev_upper = line[xconfig[i].bbu_jump[j]].nconfigu;
      lower_density = den_config (xplasma, i);
      upper_density = den_config (xplasma, nlev_upper);

      /* The correction for stimulated emission is (1 - n_lower * g_upper / n_upper / g_lower) */

      stim_correction = upper_density / lower_density;
      stim_correction = stim_correction * xconfig[i].g / xconfig[line[xconfig[i].bbu_jump[j]].nconfigu].g;

      if (stim_correction < 1.0 && stim_correction >= 0.0)
      {
        stim_correction = 1. - stim_correction;
      }
      else if (upper_density > DENSITY_PHOT_MIN && lower_density > DENSITY_PHOT_MIN
               && xplasma->state.levden[xconfig[nlev_upper].nden] > DENSITY_MIN)
      {
        /* check for population inversions. We don't worry about this if the densities are extremely low or if the
           upper level has hit the density floor - the lower level is still allowed to hit this floor because it
           should never cause an inversion */
        Error ("normalise_macro_estimators: bb stimulated correction factor is out of bounds, 0 <= stim_correction < 1 but got %g\n",
               stim_correction);
        Error ("normalise_macro_estimators: upper_density %g lower_density %g xplasma->levden[config[nlev_upper].nden] %g\n", upper_density,
               lower_density, xplasma->state.levden[xconfig[nlev_upper].nden]);
        stim_correction = 0.0;
      }
      else
      {
        stim_correction = 0.0;
      }

      /* normalise jbar. Note that this uses the cell volume rather than the filled volume */

      line_freq = line[xconfig[i].bbu_jump[j]].freq;
      mplasma->state.jbar_old[xconfig[i].bbu_indx_first + j] =
        mplasma->est.jbar[xconfig[i].bbu_indx_first + j] * VLIGHT * stim_correction / 4. / PI / invariant_volume_time / line_freq;
      mplasma->est.jbar[xconfig[i].bbu_indx_first + j] = 0.0;
    }
  }

  /* bb and bf now normalised. Done. */
  /* Get the heating contribution from macro atom bb transitions (the
     line heating). */

  xplasma->est.heat_lines += heat_contribution = macro_bb_heating (xplasma, xplasma->state.t_e);
  xplasma->est.heat_lines_macro = heat_contribution;

  /* Get the bf heating contributions here too. (SS June 04) */
  /* JM Oct 2025 -- we now separate out three body recombination and photoionization heating */
  /* so that we can track them separately */

  xplasma->est.heat_photo += heat_contribution = macro_photo_heating (xplasma, xplasma->state.t_e);
  xplasma->est.heat_photo_macro = heat_contribution;

  xplasma->est.heat_photo += heat_contribution = macro_qrecomb_heating (xplasma, xplasma->state.t_e);
  xplasma->est.heat_qrecomb_macro = heat_contribution;

  /* ensure the total heating is incremented too, for line and bound-free */
  xplasma->est.heat_tot += xplasma->est.heat_lines_macro + xplasma->est.heat_photo_macro + xplasma->est.heat_qrecomb_macro;

  /* check_stimulated_recomb is called from wind_update once the populations have been solved and
     the alpha_st estimators rescaled to the new t_e (see rescale_alpha_st_estimators) */

  /* Now that we have estimators, set the flag to use them for the level populations */

  geo.macro_ioniz_mode = MACRO_IONIZ_MODE_ESTIMATORS;

  /* force recalculation of k-packet rates and matrices, if applicable */
  mplasma->derived.kpkt_rates_known = FALSE;
  mplasma->derived.matrix_rates_known = FALSE;

  /* record a total energy flow into macro-atoms, by summing over all matom_abs contributions */
  mplasma->est.energy_flow_in = 0.0;
  for (i = 0; i < nlevels_macro; i++)
  {
    mplasma->est.energy_flow_in += mplasma->est.matom_abs[i];
  }

  return (0);
}


/**********************************************************/
/**
 * @brief      computes the cooling rate due to free-bound recombinations
 *
 * @param [in] PlasmaPtr  xplasma 
 * @param [in] double  t_e  electron temperature
 * @param [in] double  f1  lower frequency
 * @param [in] double  f2  upper frequency
 * @return total
 *
 * @details
 * computes the cooling rate due to free-bound recombinations 
 * using MC estimators. It is modelled on total_fb
 * but makes use of the mc estimators for stimulated recombination.
 *
 * ### Notes ###
 * 
 * This routine loops over nlte_levels, which in principle
 * could include non-macro ions, but that should not matter since
 * since nbfu_jumps will be zero for these.
 *
 * free bound emission in this function is calculated CMF. 
 * 
 **********************************************************/

double
total_fb_matoms (PlasmaPtr xplasma, double t_e, double f1, double f2)
{
  double cool_contribution;
  double t_e_store;
  struct topbase_phot *cont_ptr;
  double total, density;
  double alpha[3];
  int i, j;
  MacroPtr mplasma;

  mplasma = &macromain[xplasma->nplasma];

  t_e_store = xplasma->state.t_e;       //store the temperature - will put it back at the end
  xplasma->state.t_e = t_e;     //for use in calls to alpha_sp below

  total = 0;

  if (geo.macro_simple == FALSE)        //allow for "only-simple" calculations (SS May04)
  {
    for (i = 0; i < nlte_levels; i++)
    {
      for (j = 0; j < xconfig[i].n_bfu_jump; j++)
      {
        /* Need the density for the upper level in the recombination
           process. */
        cont_ptr = &phot_top[xconfig[i].bfu_jump[j]];
        density = den_config (xplasma, cont_ptr->uplev);

        /* the cooling contribution for each transition is given by 
           density * ne * [(alpha_sp_e - alpha_sp) + (alpha_st_e - alpha_st)]
           alpha_sp_all gives the different versions of the sp. recombination
           rate coefficient. This is essentially equation (33) of Lucy (2003) */

        alpha_sp_all (cont_ptr, xplasma, alpha);
        cool_contribution =
          (mplasma->state.alpha_st_e_old[xconfig[i].bfu_indx_first + j] + alpha[1]
           - mplasma->state.alpha_st_old[xconfig[i].bfu_indx_first + j] - alpha[0])
          * PLANCK * phot_top[xconfig[i].bfu_jump[j]].freq[0] * density * xplasma->state.ne * xplasma->state.vol;

        /* That's the bf cooling contribution. */
        total += cool_contribution;
      }
    }

    xplasma->state.t_e = t_e_store;     //restore the original value

  }

  return (total);
}


/**********************************************************/
/**
 * @brief      computes the cooling rate due to collisional ionization in macro-atoms 
 *
 * @param [in] PlasmaPtr  xplasma 
 * @param [in] double  t_e  electron temperature
 * @param [in] double  f1  lower frequency
 * @param [in] double  f2  upper frequency
 * @return total
 *
 * @details
 * computes the cooling rate due to collisional ionization in macro-atoms 
 * 
 **********************************************************/

double
cooling_di_matoms (PlasmaPtr xplasma, double t_e, double f1, double f2)
{
  double cool_contribution;
  struct topbase_phot *cont_ptr;
  double total, density;
  int i, j;

  total = 0;

  if (geo.macro_simple == FALSE)        //allow for "only-simple" calculations (SS May04)
  {
    for (i = 0; i < nlte_levels; i++)
    {
      for (j = 0; j < xconfig[i].n_bfu_jump; j++)
      {
        /* Need the density for the lower level in the ionization process. */
        cont_ptr = &phot_top[xconfig[i].bfu_jump[j]];

        /* Now add the collisional ionization term. */
        density = den_config (xplasma, cont_ptr->nlev);
        cool_contribution =
          q_ioniz (cont_ptr, t_e) * density * xplasma->state.ne * PLANCK * phot_top[xconfig[i].bfu_jump[j]].freq[0] * xplasma->state.vol;

        total += cool_contribution;
      }
    }
  }

  return (total);
}


/**********************************************************/
/**
 * @brief      computes the total cooling in matom bb transitions
 *
 * @param [in] PlasmaPtr xplasma 
 * @param [in] doublet_e electron temperature
 * @return total
 *
 * @details
 * computes the total cooling in bb transitions
 * (due to collisions) for both macro atoms and simple ions. 
 *  It is used by the heating/cooling calculation to get the temperature.
 *
 * Total bound-bound emission in this function is calculated CMF. If called in
 * the cooling routines then this is left in the CMF. If called in the photon
 * generation routines, this is converted to the observer frame.
 *
 **********************************************************/

double
total_bb_cooling (PlasmaPtr xplasma, double t_e)
{
  double cool_contribution;
  struct lines *line_ptr;
  double total, upper_density, lower_density;
  int i;
  double coll_rate, rad_rate;

  total = 0;                    // initialise
  xplasma->derived.cool_lines_macro = 0;
  for (i = 0; i < nlines; i++)
  {
    line_ptr = &line[i];
    if (line_ptr->macro_info == TRUE && geo.macro_simple == FALSE)
    {                           //This is a line from a macro atom for which we know
      //the upper and lower level populations
      lower_density = den_config (xplasma, line_ptr->nconfigl);
      cool_contribution = (lower_density * q12 (line_ptr, t_e)) * xplasma->state.ne * xplasma->state.vol * line_ptr->freq * PLANCK;
      xplasma->derived.cool_lines_macro += cool_contribution;
    }
    else
    {                           //It's a simple line - don't know the level populations
      // - just use a two-level-atom approach

      //The cooling rate is computed using the scattering probability formalism in KSL's notes on Sirocco.

      two_level_atom (line_ptr, xplasma, &lower_density, &upper_density, -1.0);
      coll_rate = q21 (line_ptr, t_e) * xplasma->state.ne * (1. - exp (-H_OVER_K * line_ptr->freq / t_e));

      cool_contribution =
        (lower_density * line_ptr->gu / line_ptr->gl -
         upper_density) * coll_rate / (exp (H_OVER_K * line_ptr->freq / t_e) - 1.) * xplasma->state.vol * line_ptr->freq * PLANCK;


      rad_rate = a21 (line_ptr) * p_escape (line_ptr, xplasma);
      cool_contribution *= rad_rate / (rad_rate + coll_rate);
    }

    /* That's the bb cooling contribution. */

    total += cool_contribution;

  }

  return (total);
}

/**********************************************************/
/**
 * @brief computes the total heating due to matom bb transitions
 *
 * @param [in] PlasmaPtr  xplasma  
 * @param [in] double  t_e electron temperature
 * @return total
 *
 * @details
 * computes the total heating due to bb transitions
 * (due to collisions) for macro atoms. The heating in simple ions
 * is taken care of elsewhere. 
 * It is used by the heating/cooling calculation to get the temperature.
 *
 **********************************************************/

double
macro_bb_heating (PlasmaPtr xplasma, double t_e)
{
  double heat_contribution;
  struct lines *line_ptr;
  double total, upper_density;
  int i;


  total = 0;                    // initialise

  for (i = 0; i < nlines; i++)
  {
    line_ptr = &line[i];
    if (line_ptr->macro_info == TRUE && geo.macro_simple == FALSE)
    {                           //This is a line from a macro atom for which we know
      //the upper and lower level populations
      upper_density = den_config (xplasma, line_ptr->nconfigu);
      heat_contribution = upper_density * q21 (line_ptr, t_e) * xplasma->state.ne * xplasma->state.vol * line_ptr->freq * PLANCK;
      total += heat_contribution;
    }
  }

  return (total);
}


/**********************************************************/
/**
 * @brief computes the total heating due to photoionization for macro atoms.
 *
 * @param [in] PlasmaPtr  xplasma  
 * @param [in] double t_e   electron temperature
 * @return total 
 *
 * @details
 * computes the total heating due to bf transitions for macro atoms, not including the three body recombination part. 
 * The heating in simple ions is taken care of elsewhere. 
 * It is used by the heating/cooling calculation to get the temperature.
 **********************************************************/

double
macro_photo_heating (PlasmaPtr xplasma, double t_e)
{
  double heat_contribution;
  double total, lower_density;
  int i, j;
  MacroPtr mplasma;

  mplasma = &macromain[xplasma->nplasma];

  total = 0;                    // initialise

  for (i = 0; i < nlte_levels; i++)
  {
    for (j = 0; j < xconfig[i].n_bfu_jump; j++)
    {
      heat_contribution = 0.0;
      /* Photoionization part. */
      lower_density = den_config (xplasma, phot_top[xconfig[i].bfu_jump[j]].nlev);
      heat_contribution =
        (mplasma->state.gamma_e_old[xconfig[i].bfu_indx_first + j] -
         mplasma->state.gamma_old[xconfig[i].bfu_indx_first +
                                  j]) * PLANCK * phot_top[xconfig[i].bfu_jump[j]].freq[0] * lower_density * xplasma->state.vol;

      total += heat_contribution;
    }
  }

  return (total);
}


/**********************************************************/
/**
 * @brief computes the total heating due to threebody recombination bf transitions for macro atoms.
 *
 * @param [in] PlasmaPtr  xplasma  
 * @param [in] double t_e   electron temperature
 * @return total 
 *
 * @details
 * computes the total heating due to the three body recombination part for macro atoms. 
 * The heating in simple ions is taken care of elsewhere. 
 * It is used by the heating/cooling calculation to get the temperature.
 **********************************************************/

double
macro_qrecomb_heating (PlasmaPtr xplasma, double t_e)
{
  double heat_contribution;
  double total, upper_density;
  int i, j;

  total = 0;                    // initialise

  for (i = 0; i < nlte_levels; i++)
  {
    for (j = 0; j < xconfig[i].n_bfu_jump; j++)
    {
      heat_contribution = 0.0;
      /* Three body recombination part. */
      upper_density = den_config (xplasma, phot_top[xconfig[i].bfu_jump[j]].uplev);
      heat_contribution +=
        q_recomb (&phot_top[xconfig[i].bfu_jump[j]],
                  t_e) * xplasma->state.ne * xplasma->state.ne * PLANCK * upper_density * xplasma->state.vol *
        phot_top[xconfig[i].bfu_jump[j]].freq[0];

      total += heat_contribution;

    }
  }

  return (total);
}


/**********************************************************/
/**
 * @brief  records the heating contribution from lines of simple elements. 
 *
 * @param [out] PlasmaPtrxplasma 
 * @param [in] PhotPtr  p   the packet
 * @param [in] double  tau_sobolev   optical depth of line
 * @param [in] int  nn   the label for the line in question
 * @return  0 on success
 *
 * @details
 * records the heating contribution from lines of simple elements. It is called whenever a packet comes into 
 * resonance with the line and records the heating contribution 
 * from that line and packet
 *
 * #Notes
 *
 * The heating contribution is modelled on the macro atom bb estimator 
 * calculations for the radiative excitation rate. This (energy) excitation
 * rate is multiplied by the destruction probability to get the heating. 
 * The destruction probability is obtained following the discussion in KSL's notes
 * on Sirocco.
 *
 **********************************************************/

int
bb_simple_heat (PlasmaPtr xplasma, PhotPtr p, double tau_sobolev, int nn)
{
  double heat_contribution;
  double weight_of_packet;
  struct lines *line_ptr;
  double electron_temperature;
  double rad_rate, coll_rate, normalisation;


  weight_of_packet = p->w;
  line_ptr = lin_ptr[nn];
  electron_temperature = xplasma->state.t_e;

  rad_rate = a21 (line_ptr) * p_escape (line_ptr, xplasma);

  coll_rate = q21 (line_ptr, electron_temperature) * xplasma->state.ne * (1. - exp (-H_OVER_K * line_ptr->freq / electron_temperature));

  normalisation = rad_rate + coll_rate;


  /* Now add the heating contribution. */

  xplasma->est.heat_lines += heat_contribution = weight_of_packet * (coll_rate / normalisation) * (1. - exp (-1. * tau_sobolev));

  xplasma->est.heat_tot += heat_contribution;
  xplasma->est.kpkt_abs += heat_contribution;

  return (0);

}



/**********************************************************/
/**
 * @brief check for bf jumps where stimulated recombination exceeds photoionization
 *
 * @param [in] PlasmaPtr  xplasma
 * @return the number of such bf jumps in the cell
 *
 * @details
 * Stimulated recombination exceeds photoionization when the lower level's departure
 * coefficient b_l < exp(-h nu / k T_e). For edges with h nu_0 << k T_e this is common
 * and usually negligible, so an error is only reported if the net cooling from these
 * jumps is at least STIM_RECOMB_COOL_FRAC of cool_tot, or if there is a strong inversion
 * (h nu_0 > k T_e) that is not negligible (above STIM_RECOMB_STRONG_FRAC of cool_tot).
 **********************************************************/

#define STIM_RECOMB_COOL_FRAC   0.01
#define STIM_RECOMB_STRONG_FRAC 1e-6

int
check_stimulated_recomb (PlasmaPtr xplasma)
{
  MacroPtr mplasma = &macromain[xplasma->nplasma];
  struct topbase_phot *cont_ptr;
  double sf, net_heat, x, cool = 0.0;
  int i, j, k, njumps = 0, nstrong = 0;

  for (i = 0; i < nlte_levels; i++)
  {
    for (j = 0; j < xconfig[i].n_bfu_jump; j++)
    {
      k = xconfig[i].bfu_indx_first + j;
      cont_ptr = &phot_top[xconfig[i].bfu_jump[j]];

      sf = stim_recomb_factor (xplasma, cont_ptr);

      if (mplasma->state.alpha_st_old[k] * sf <= mplasma->state.gamma_old[k] + q_ioniz (cont_ptr, xplasma->state.t_e) * xplasma->state.ne)
        continue;


      njumps++;

      /* net thermal heating from this continuum, as in macro_photo_heating; negative means cooling */
      net_heat =
        ((mplasma->state.gamma_e_old[k] - mplasma->state.gamma_old[k]) -
         (mplasma->state.alpha_st_e_old[k] - mplasma->state.alpha_st_old[k]) * sf) * PLANCK * cont_ptr->freq[0] * den_config (xplasma,
                                                                                                                              i) *
        xplasma->state.vol;

      if (net_heat < 0.0)
      {
        cool -= net_heat;
        x = PLANCK * cont_ptr->freq[0] / (BOLTZMANN * xplasma->state.t_e);
        if (x > 1.0 && -net_heat > STIM_RECOMB_STRONG_FRAC * xplasma->est.cool_tot)
          nstrong++;
      }
    }
  }

  if (cool > STIM_RECOMB_COOL_FRAC * xplasma->est.cool_tot || nstrong > 0)
    Error ("check_stimulated_recomb: cell %d has %d bf jumps with stimulated recombination > photoionization "
           "(%d with h nu_0 > k T_e), cooling %.2e of cool_tot\n", xplasma->nplasma, njumps, nstrong, cool / xplasma->est.cool_tot);

  return (njumps);
}

/**********************************************************/
/**
 * @brief compute dilute matom estimators
 *
 * @param [in] PlasmaPtr  xplasma 
 * @return 
 *
 * @details
 * get_dilute_estimators computes the bound free and 
 * bound bound estimators for a cell from a dilute blackbody.
 * This is the default if macro_pops fails to find a solution
 * for an ion. Modifies mplasma.
 *
 **********************************************************/

int
get_dilute_estimators (PlasmaPtr xplasma)
{

  int i, j;
  struct lines *line_ptr;
  MacroPtr mplasma;
  mplasma = &macromain[xplasma->nplasma];

  for (i = 0; i < nlte_levels; i++)
  {
    for (j = 0; j < xconfig[i].n_bfu_jump; j++)
    {
      mplasma->state.gamma_old[xconfig[i].bfu_indx_first + j] = get_gamma (&phot_top[xconfig[i].bfu_jump[j]], xplasma);
      mplasma->state.gamma_e_old[xconfig[i].bfu_indx_first + j] = get_gamma_e (&phot_top[xconfig[i].bfu_jump[j]], xplasma);
      mplasma->state.alpha_st_e_old[xconfig[i].bfu_indx_first + j] = get_alpha_st_e (&phot_top[xconfig[i].bfu_jump[j]], xplasma);
      mplasma->state.alpha_st_old[xconfig[i].bfu_indx_first + j] = get_alpha_st (&phot_top[xconfig[i].bfu_jump[j]], xplasma);
    }
    for (j = 0; j < xconfig[i].n_bbu_jump; j++)
    {
      line_ptr = &line[xconfig[i].bbu_jump[j]];
      mplasma->state.jbar_old[xconfig[i].bbu_indx_first + j] = mean_intensity (xplasma, line_ptr->freq, MEAN_INTENSITY_BB_MODEL);
    }
  }

  return (0);
}

/* The methods used before #1219 for the dilute black-body estimators, kept as options (@Diag.bf_integration
   sum or gsl, which both used num_int here).  The integrands get the continuum and the temperatures through
   these externals. */

static struct topbase_phot *cont_ext_ptr2;      //continuum pointer passed externally
static double temp_ext2;        //temperature passed externally
static double temp_ext_rad;     //radiation temperature passed externally

/** @brief integrand of gamma_old, for num_int */

static double
gamma_integrand (double freq, void *params)
{
  double fthresh;
  double x;
  double integrand;
  double tt;

  fthresh = cont_ext_ptr2->freq[0];
  tt = temp_ext2;

  if (freq < fthresh)
    return (0.0);               // No photoionization at frequencies lower than the threshold freq occur

  x = sigma_phot (cont_ext_ptr2, freq); //this is the cross-section

  integrand = x * freq * freq / (exp (H_OVER_K * freq / tt) - 1);

  return (integrand);
}

/** @brief integrand of gamma_e_old, for num_int */

static double
gamma_e_integrand (double freq, void *params)
{
  double fthresh;
  double x;
  double integrand;
  double tt;

  fthresh = cont_ext_ptr2->freq[0];
  tt = temp_ext2;

  if (freq < fthresh)
    return (0.0);               // No photoionization at frequencies lower than the threshold freq occur

  x = sigma_phot (cont_ext_ptr2, freq); //this is the cross-section
  integrand = x * freq * freq * freq / (exp (H_OVER_K * freq / tt) - 1) / fthresh;

  return (integrand);
}

/** @brief integrand of alpha_st_old, for num_int */

static double
alpha_st_integrand (double freq, void *params)
{
  double fthresh;
  double x;
  double integrand;
  double tt;
  double ttrr;

  fthresh = cont_ext_ptr2->freq[0];
  tt = temp_ext2;               //this is the electron temperature
  /* Also need the radiation temperature here */
  ttrr = temp_ext_rad;          //will do for now

  if (freq < fthresh)
    return (0.0);               // No recombination at frequencies lower than the threshold freq occur

  x = sigma_phot (cont_ext_ptr2, freq); //this is the cross-section

  integrand = x * freq * freq * exp (H_OVER_K * (fthresh - freq) / tt) / (exp (H_OVER_K * freq / ttrr) - 1);

  return (integrand);
}

/** @brief integrand of alpha_st_e_old, for num_int */

static double
alpha_st_e_integrand (double freq, void *params)
{
  double fthresh;
  double x;
  double integrand;
  double tt;
  double ttrr;

  fthresh = cont_ext_ptr2->freq[0];
  tt = temp_ext2;               //this is the electron temperature
  /* Also need the radiation temperature here */
  ttrr = temp_ext_rad;          //will do for now

  if (freq < fthresh)
    return (0.0);               // No recombination at frequencies lower than the threshold freq occur

  x = sigma_phot (cont_ext_ptr2, freq); //this is the cross-section  

  integrand = x * freq * freq * exp (H_OVER_K * (fthresh - freq) / tt) / (exp (H_OVER_K * freq / ttrr) - 1) * freq / fthresh;

  return (integrand);
}

/** @brief get_gamma by the method used before #1219 (num_int, cut at ALPHA_MATOM_NUMAX_LIMIT k T / h) */

static double
get_gamma_old (struct topbase_phot *cont_ptr, PlasmaPtr xplasma)
{
  double gamma_value;
  double fthresh, flast;

  temp_ext2 = xplasma->state.t_r;       //external temperature
  cont_ext_ptr2 = cont_ptr;     //external cont pointer
  fthresh = cont_ptr->freq[0];  //first frequency in list
  flast = cont_ptr->freq[cont_ptr->np - 1];     //last frequency in list
  if ((H_OVER_K * (flast - fthresh) / temp_ext2) > ALPHA_MATOM_NUMAX_LIMIT)
  {
    //flast is currently very far into the exponential tail: so reduce flast to limit value of h nu / k T.
    flast = fthresh + temp_ext2 * ALPHA_MATOM_NUMAX_LIMIT / H_OVER_K;
  }


  // gamma_value = qromb (gamma_integrand, fthresh, flast, 1e-4);
  gamma_value = num_int (gamma_integrand, fthresh, flast, 1e-4);

  gamma_value *= 8 * PI / VLIGHT / VLIGHT * xplasma->state.w;

  return (gamma_value);

}

/** @brief get_gamma_e by the method used before #1219 (num_int, cut at ALPHA_MATOM_NUMAX_LIMIT k T / h) */

static double
get_gamma_e_old (struct topbase_phot *cont_ptr, PlasmaPtr xplasma)
{
  double gamma_e_value;
  double fthresh, flast;

  temp_ext2 = xplasma->state.t_r;       //external temperature
  cont_ext_ptr2 = cont_ptr;     //external cont pointer
  fthresh = cont_ptr->freq[0];  //first frequency in list
  flast = cont_ptr->freq[cont_ptr->np - 1];     //last frequency in list
  if ((H_OVER_K * (flast - fthresh) / temp_ext2) > ALPHA_MATOM_NUMAX_LIMIT)
  {
    //flast is currently very far into the exponential tail: so reduce flast to limit value of h nu / k T.
    flast = fthresh + temp_ext2 * ALPHA_MATOM_NUMAX_LIMIT / H_OVER_K;
  }


//  gamma_e_value = qromb (gamma_e_integrand, fthresh, flast, 1e-4);
  gamma_e_value = num_int (gamma_e_integrand, fthresh, flast, 1e-4);

  gamma_e_value *= 8 * PI / VLIGHT / VLIGHT * xplasma->state.w;

  return (gamma_e_value);

}

/** @brief get_alpha_st by the method used before #1219 (num_int, cut at ALPHA_MATOM_NUMAX_LIMIT k T / h) */

static double
get_alpha_st_old (struct topbase_phot *cont_ptr, PlasmaPtr xplasma)
{
  double alpha_st_value;
  double fthresh, flast;

  temp_ext2 = xplasma->state.t_e;       //external for use in integrand
  temp_ext_rad = xplasma->state.t_r;
  cont_ext_ptr2 = cont_ptr;     //"
  fthresh = cont_ptr->freq[0];  //first frequency in list
  flast = cont_ptr->freq[cont_ptr->np - 1];     //last frequency in list

  if ((H_OVER_K * (flast - fthresh) / temp_ext2) > ALPHA_MATOM_NUMAX_LIMIT)
  {
    //flast is currently very far into the exponential tail: so reduce flast to limit value of h nu / k T.
    flast = fthresh + temp_ext2 * ALPHA_MATOM_NUMAX_LIMIT / H_OVER_K;
  }


  alpha_st_value = num_int (alpha_st_integrand, fthresh, flast, 1e-4);


  /* The lines above evaluate the integral in alpha_sp. Now we just want to multiply 
     through by the appropriate constant. */
  if (cont_ptr->macro_info == 1 && geo.macro_simple == FALSE)
  {
    alpha_st_value = alpha_st_value * xconfig[cont_ptr->nlev].g / xconfig[cont_ptr->uplev].g * pow (xplasma->state.t_e, -1.5);
  }
  else                          //case for simple element
  {
    alpha_st_value = alpha_st_value * xconfig[cont_ptr->nlev].g / ion[cont_ptr->nion + 1].g * pow (xplasma->state.t_e, -1.5);   //g for next ion up used
  }

  alpha_st_value = alpha_st_value * ALPHA_SP_CONSTANT * xplasma->state.w;

  return (alpha_st_value);
}

/** @brief get_alpha_st_e by the method used before #1219 (num_int, cut at ALPHA_MATOM_NUMAX_LIMIT k T / h) */

static double
get_alpha_st_e_old (struct topbase_phot *cont_ptr, PlasmaPtr xplasma)
{
  double alpha_st_e_value;
  double fthresh, flast;

  temp_ext2 = xplasma->state.t_e;       //external for use in integrand
  temp_ext_rad = xplasma->state.t_r;    //"
  cont_ext_ptr2 = cont_ptr;     //"
  fthresh = cont_ptr->freq[0];  //first frequency in list
  flast = cont_ptr->freq[cont_ptr->np - 1];     //last frequency in list

  if ((H_OVER_K * (flast - fthresh) / temp_ext2) > ALPHA_MATOM_NUMAX_LIMIT)
  {
    //flast is currently very far into the exponential tail: so reduce flast to limit value of h nu / k T.
    flast = fthresh + temp_ext2 * ALPHA_MATOM_NUMAX_LIMIT / H_OVER_K;
  }


//  alpha_st_e_value = qromb (alpha_st_e_integrand, fthresh, flast, 1e-4);
  alpha_st_e_value = num_int (alpha_st_e_integrand, fthresh, flast, 1e-4);

  /* The lines above evaluate the integral in alpha_sp. Now we just want to multiply 
     through by the appropriate constant. */
  if (cont_ptr->macro_info == TRUE && geo.macro_simple == FALSE)
  {
    alpha_st_e_value = alpha_st_e_value * xconfig[cont_ptr->nlev].g / xconfig[cont_ptr->uplev].g * pow (xplasma->state.t_e, -1.5);
  }
  else                          //case for simple element
  {
    alpha_st_e_value = alpha_st_e_value * xconfig[cont_ptr->nlev].g / ion[cont_ptr->nion + 1].g * pow (xplasma->state.t_e, -1.5);       //g for next ion up used
  }

  alpha_st_e_value = alpha_st_e_value * ALPHA_SP_CONSTANT * xplasma->state.w;

  return (alpha_st_e_value);
}


/**********************************************************/
/**
 * @brief the dilute photoionization rate estimator
 *
 * @param [in] struct topbase_phot *  cont_ptr   
 * @param [in] PlasmaPtr  xplasma   
 * @return gamma_value
 *
 * @details
 * the dilute photoionization rate estimator, for a black body 
 * radiation field with known dilution factor and temperature 
 * see equation 3.64 of Matthews Phd thesis, see also Lucy (2003). 
 *
 **********************************************************/

double
get_gamma (struct topbase_phot *cont_ptr, PlasmaPtr xplasma)
{
  double sum[3];

  if (modes.bf_integration != BF_INTEG_EXACT)
    return (get_gamma_old (cont_ptr, xplasma));

  bf_rate_integrals (cont_ptr, cont_ptr->freq[0], cont_ptr->freq[cont_ptr->np - 1], 0, H_OVER_K / xplasma->state.t_r, sum);
  return (sum[0] * 8 * PI / VLIGHT / VLIGHT * xplasma->state.w);
}

/**********************************************************/
/**
 * @brief the dilute energy weighted photoionization rate estimator
 *
 * @param [in] struct topbase_phot *  cont_ptr 
 * @param [in] PlasmaPtr  xplasma 
 * @return gamma_e_value
 *
 * @details
 * the energy-weighted photoionization rate estimator, for a black body 
 * radiation field with known dilution factor and temperature 
 * equation 3.66 of Matthews Phd thesis, see also Lucy (2003). 
 *
 **********************************************************/

double
get_gamma_e (struct topbase_phot *cont_ptr, PlasmaPtr xplasma)
{
  double sum[3];

  if (modes.bf_integration != BF_INTEG_EXACT)
    return (get_gamma_e_old (cont_ptr, xplasma));

  bf_rate_integrals (cont_ptr, cont_ptr->freq[0], cont_ptr->freq[cont_ptr->np - 1], 0, H_OVER_K / xplasma->state.t_r, sum);
  return (sum[1] * 8 * PI / VLIGHT / VLIGHT * xplasma->state.w);
}

/**********************************************************/
/**
 * @brief the stimulated recombination rate estimators, plain and energy weighted
 *
 * @param [in] struct topbase_phot *  cont_ptr
 * @param [in] PlasmaPtr  xplasma
 * @param [out] double rate[2] alpha_st and alpha_st_e
 *
 * @details
 * The integrals of sigma nu^2 exp (h (nu_threshold - nu) / k T_e) / (exp (h nu / k T_r) - 1), times 1 and
 * nu / nu_threshold, times the constants of alpha_sp and the dilution factor:
 * equations 3.65 and 3.68 of Matthews Phd thesis, see also Lucy (2003).
 **********************************************************/

static void
stimulated_recombination_rates (struct topbase_phot *cont_ptr, PlasmaPtr xplasma, double rate[2])
{
  double sum[3], g_upper, factor;

  if (cont_ptr->macro_info == TRUE && geo.macro_simple == FALSE)
  {
    g_upper = xconfig[cont_ptr->uplev].g;
  }
  else                          //case for simple element
  {
    g_upper = ion[cont_ptr->nion + 1].g;        //g for next ion up used
  }

  bf_rate_integrals (cont_ptr, cont_ptr->freq[0], cont_ptr->freq[cont_ptr->np - 1], H_OVER_K / xplasma->state.t_e,
                     H_OVER_K / xplasma->state.t_r, sum);
  factor = xconfig[cont_ptr->nlev].g / g_upper * pow (xplasma->state.t_e, -1.5) * ALPHA_SP_CONSTANT * xplasma->state.w;
  rate[0] = sum[0] * factor;
  rate[1] = sum[1] * factor;
}

/**********************************************************/
/**
 * @brief the stimulated recombination rate estimator
 *
 * @param [in] struct topbase_phot *  cont_ptr 
 * @param [in] PlasmaPtr  xplasma 
 * @return alpha_st_value
 *
 * @details
 * the stimulated recombination rate estimator, 
 * equation 3.65 of Matthews Phd thesis, see also Lucy (2003). 
 *
 **********************************************************/

double
get_alpha_st (struct topbase_phot *cont_ptr, PlasmaPtr xplasma)
{
  double rate[2];

  if (modes.bf_integration != BF_INTEG_EXACT)
    return (get_alpha_st_old (cont_ptr, xplasma));

  stimulated_recombination_rates (cont_ptr, xplasma, rate);
  return (rate[0]);
}

/**********************************************************/
/**
 * @brief the energy-weighted stimulated recombination estimator 
 *
 * @param [in] struct topbase_phot *  cont_ptr
 * @param [in] PlasmaPtr  xplasma 
 * @return alpha_st_e_value  
 *
 * @details
 * the energy-weighted stimulated recombination estimator 
 * see equation 3.68 of Matthews Phd thesis, see also Lucy (2003). 
 *
 **********************************************************/

double
get_alpha_st_e (struct topbase_phot *cont_ptr, PlasmaPtr xplasma)
{
  double rate[2];

  if (modes.bf_integration != BF_INTEG_EXACT)
    return (get_alpha_st_e_old (cont_ptr, xplasma));

  stimulated_recombination_rates (cont_ptr, xplasma, rate);
  return (rate[1]);
}

/**********************************************************/
/**
 * @brief rescale the stimulated recombination estimators to the current electron temperature
 *
 * @param [in] PlasmaPtr xplasma the plasma cell with updated t_e 
 * @param [in] double t_old the electron temperature at which the estimators were accumulated and normalised
 * @return 0
 *
 * @details
 * alpha_st is accumulated during photon transport as sum(w sigma ds / nu * exp(-h(nu - nu_0)/k t_old)) and
 * normalised by stimfac(t_old) ~ t_old^(-3/2) in normalise_macro_estimators, but the level populations are
 * then solved at the new t_e. Mixing the two temperatures can make the net photoionization rate negative.
 *
 * stimfac is rescaled exactly by (t_old / t_e)^(3/2), and the exponential approximately using an effective
 * frequency nu_eff = nu_0 * alpha_st_e / alpha_st. Continua that use the analytic values are recomputed at t_e.
 **********************************************************/

int
rescale_alpha_st_estimators (PlasmaPtr xplasma, double t_old)
{
  int i, j, k;
  double ft, nu_eff, scale;
  struct topbase_phot *cont_ptr;
  MacroPtr mplasma = &macromain[xplasma->nplasma];

  if (t_old <= 0.0 || t_old == xplasma->state.t_e)
    return (0);

  for (i = 0; i < nlte_levels; i++)
  {
    for (j = 0; j < xconfig[i].n_bfu_jump; j++)
    {
      k = xconfig[i].bfu_indx_first + j;
      cont_ptr = &phot_top[xconfig[i].bfu_jump[j]];
      ft = cont_ptr->freq[0];

      if (ft < 7.5e12 || ft > 5e18)     /* analytic values, as in normalise_macro_estimators */
      {
        mplasma->state.alpha_st_old[k] = get_alpha_st (cont_ptr, xplasma);
        mplasma->state.alpha_st_e_old[k] = get_alpha_st_e (cont_ptr, xplasma);
      }
      else if (mplasma->state.alpha_st_old[k] > 0.0)
      {
        nu_eff = (mplasma->state.alpha_st_e_old[k] > 0.0) ? ft * mplasma->state.alpha_st_e_old[k] / mplasma->state.alpha_st_old[k] : ft;
        scale = pow (t_old / xplasma->state.t_e, 1.5) * exp (-H_OVER_K * (nu_eff - ft) * (1. / xplasma->state.t_e - 1. / t_old));
        mplasma->state.alpha_st_old[k] *= scale;
        mplasma->state.alpha_st_e_old[k] *= scale;
      }
    }
  }

  return (0);
}
