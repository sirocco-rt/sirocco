/** ********************************************************************************************************************
 *
 *  @file test_wind_velocity.c
 *  @date January 2027
 *
 *  @brief Unit test for looking up one position in two wind components
 *
 * ****************************************************************************************************************** */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <CUnit/CUnit.h>

#include "../../atomic.h"
#include "../../sirocco.h"

/** *******************************************************************************************************************
 *
 *  @brief The same position asked for in two wind components, one after the other
 *
 *  @details
 *  Two spherical winds cover the same region, with constant speeds of 100 and 200. Each routine must give the answer
 *  for the component it is asked about, and not repeat the answer for the other one.
 *
 * ****************************************************************************************************************** */

static void
test_two_components (void)
{
  domain_dummy test_dom[2];
  wind_dummy test_wind[4];
  double wind_x[2] = { 1.0, 10.0 };
  double x[3] = { 1.234, 0.567, 2.345 };
  double r, speed, v[3];
  struct photon p;
  int i, pass;

  DomainPtr zdom_save = zdom;
  WindPtr wmain_save = wmain;
  int ndomain_save = geo.ndomain;

  memset (test_dom, 0, sizeof (test_dom));
  memset (test_wind, 0, sizeof (test_wind));
  memset (&p, 0, sizeof (p));

  zdom = test_dom;
  wmain = test_wind;
  geo.ndomain = 2;

  for (i = 0; i < 2; i++)
  {
    test_dom[i].coord_type = SPHERICAL;
    test_dom[i].ndim = 2;
    test_dom[i].nstart = 2 * i;
    test_dom[i].wind_x = wind_x;
    test_wind[2 * i].v[0] = 100 * (i + 1);
    test_wind[2 * i + 1].v[0] = 100 * (i + 1);
  }

  stuff_v (x, p.x);
  r = length (x);

  for (pass = 0; pass < 2; pass++)
  {
    for (i = 0; i < 2; i++)
    {
      speed = 100 * (i + 1);
      CU_ASSERT_EQUAL (where_in_grid (i, x), 2 * i);
      vwind_xyz (i, &p, v);
      CU_ASSERT_DOUBLE_EQUAL (v[0], speed * x[0] / r, 1e-9);
      CU_ASSERT_DOUBLE_EQUAL (v[1], speed * x[1] / r, 1e-9);
      CU_ASSERT_DOUBLE_EQUAL (v[2], speed * x[2] / r, 1e-9);
    }
  }

  zdom = zdom_save;
  wmain = wmain_save;
  geo.ndomain = ndomain_save;
}


/** Create the test suite */
void
create_wind_velocity_test_suite (void)
{
  CU_pSuite suite = CU_add_suite ("Wind velocity", NULL, NULL);

  if (suite == NULL)
  {
    fprintf (stderr, "Failed to create `Wind velocity' suite\n");
    CU_cleanup_registry ();
    exit (CU_get_error ());
  }

  if (CU_add_test (suite, "Two wind components at one position", test_two_components) == NULL)
  {
    fprintf (stderr, "Failed to add tests to `Wind velocity' suite\n");
    CU_cleanup_registry ();
    exit (CU_get_error ());
  }
}
