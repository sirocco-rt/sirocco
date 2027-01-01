/** ********************************************************************************************************************
 *
 *  @file test_gradv.c
 *  @date January 2027
 *
 *  @brief Unit tests for the velocity gradient along the path of a photon in spherical winds
 *
 * ****************************************************************************************************************** */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <CUnit/CUnit.h>

#include "../../atomic.h"
#include "../../sirocco.h"

#define RSTAR 1e12
#define NMU 9

/** *******************************************************************************************************************
 *
 *  @brief Compare dvwind_ds_cmf with the exact gradient in a radial wind
 *
 *  @param [in] wind_type  STAR or HOMOLOGOUS
 *  @param [in] v_zero     the speed at the inner edge of the wind
 *  @param [in] v_inf      the speed far from the star (not used for HOMOLOGOUS)
 *  @param [in] mode       the relativistic mode
 *
 *  @details
 *  For a radial wind with speed v(r), and a photon whose direction has a cosine mu with the radius, the gradient along
 *  the path is dv/dr mu^2 + v/r (1 - mu^2). The speeds are small enough for relativistic corrections not to matter.
 *
 * ****************************************************************************************************************** */

static void
check_radial_wind (int wind_type, double v_zero, double v_inf, int mode)
{
  domain_dummy test_dom;
  wind_dummy test_cell;
  struct photon p;
  double rhat[3] = { 0.48, 0.64, 0.6 };
  double side[3] = { 0.8, -0.6, 0.0 };
  double radii[3] = { 1.5 * RSTAR, 4.5 * RSTAR, 20 * RSTAR };
  double r, mu, sine, v, dvdr, exact;
  int i, j, n, sign;

  DomainPtr zdom_save = zdom;
  WindPtr wmain_save = wmain;
  double rstar_save = geo.rstar;
  int rel_mode_save = rel_mode;

  memset (&test_dom, 0, sizeof (test_dom));
  memset (&test_cell, 0, sizeof (test_cell));
  memset (&p, 0, sizeof (p));

  zdom = &test_dom;
  wmain = &test_cell;
  geo.rstar = RSTAR;
  rel_mode = mode;

  test_dom.coord_type = SPHERICAL;
  test_dom.wind_type = wind_type;
  test_dom.cl_rmin = RSTAR;
  test_dom.cl_v_zero = v_zero;
  test_dom.cl_v_infinity = v_inf;
  test_dom.cl_beta = 1.0;

  for (i = 0; i < 3; i++)
  {
    r = radii[i];
    test_cell.x[0] = r;
    test_cell.xcen[0] = 1.1 * r;

    if (wind_type == HOMOLOGOUS)
    {
      v = v_zero * r / RSTAR;
      dvdr = v_zero / RSTAR;
    }
    else
    {
      v = v_zero + (v_inf - v_zero) * (1.0 - RSTAR / r);
      dvdr = (v_inf - v_zero) * RSTAR / (r * r);
    }

    for (j = 0; j < NMU; j++)
    {
      mu = -1.0 + 2.0 * j / (NMU - 1);
      sine = sqrt (1.0 - mu * mu);
      exact = dvdr * mu * mu + v / r * (1.0 - mu * mu);

      /* Both hemispheres */
      for (sign = -1; sign <= 1; sign += 2)
      {
        for (n = 0; n < 3; n++)
        {
          p.x[n] = r * rhat[n];
          p.lmn[n] = mu * rhat[n] + sine * side[n];
        }
        p.x[2] *= sign;
        p.lmn[2] *= sign;

        CU_ASSERT_DOUBLE_EQUAL (fabs (dvwind_ds_cmf (&p)), exact, 1e-3 * v / r);
      }
    }
  }

  zdom = zdom_save;
  wmain = wmain_save;
  geo.rstar = rstar_save;
  rel_mode = rel_mode_save;
}


/** A wind with a constant speed */
static void
test_constant_speed (void)
{
  check_radial_wind (STAR, 1e7, 1e7, REL_MODE_FULL);
  check_radial_wind (STAR, 1e7, 1e7, REL_MODE_LINEAR);
}


/** An accelerating stellar wind */
static void
test_stellar_wind (void)
{
  check_radial_wind (STAR, 1e6, 1e8, REL_MODE_FULL);
  check_radial_wind (STAR, 1e6, 1e8, REL_MODE_LINEAR);
}


/** A homologous wind, in which the gradient is the same in all directions */
static void
test_homologous_wind (void)
{
  check_radial_wind (HOMOLOGOUS, 1e7, 0.0, REL_MODE_FULL);
  check_radial_wind (HOMOLOGOUS, 1e7, 0.0, REL_MODE_LINEAR);
}


/** Create the test suite */
void
create_gradv_test_suite (void)
{
  CU_pSuite suite = CU_add_suite ("Velocity gradients", NULL, NULL);

  if (suite == NULL)
  {
    fprintf (stderr, "Failed to create `Velocity gradients' suite\n");
    CU_cleanup_registry ();
    exit (CU_get_error ());
  }

  if (CU_add_test (suite, "Constant speed", test_constant_speed) == NULL)
  {
    fprintf (stderr, "Failed to add tests to `Velocity gradients' suite\n");
    CU_cleanup_registry ();
    exit (CU_get_error ());
  }

  if (CU_add_test (suite, "Stellar wind", test_stellar_wind) == NULL)
  {
    fprintf (stderr, "Failed to add tests to `Velocity gradients' suite\n");
    CU_cleanup_registry ();
    exit (CU_get_error ());
  }

  if (CU_add_test (suite, "Homologous wind", test_homologous_wind) == NULL)
  {
    fprintf (stderr, "Failed to add tests to `Velocity gradients' suite\n");
    CU_cleanup_registry ();
    exit (CU_get_error ());
  }
}
