// SPDX-License-Identifier: GPL-3.0-only
// Adaptive VOF and balanced-force surface tension: Popinet (2009),
// doi:10.1016/j.jcp.2009.04.042; surface-tension review: Popinet (2018),
// doi:10.1146/annurev-fluid-122316-045034.
#include "grid/quadtree.h"
#include "axi.h"
#include "navier-stokes/centered.h"
#include "two-phase.h"
#include "navier-stokes/conserving.h"
#include "tension.h"
#include "reduced.h"

static double diameter, speed_scale, time_scale, tstop, az, ar;
static int maxlevel, samples, angles;
static FILE * history;

int main (void)
{
  double duration, domain, ratio, gravity, rw, ra, mw, ma, sigma;
  FILE * input = fopen ("settings.txt", "r");
  if (!input || fscanf (input, "%lf %lf %d %lf %lf %lf %lf %lf %lf %lf %lf %d %d",
                        &diameter, &duration, &maxlevel, &domain, &ratio, &gravity,
                        &rw, &ra, &mw, &ma, &sigma, &samples, &angles) != 13) {
    fputs ("Cannot read raindrop settings\n", stderr);
    return 1;
  }
  fclose (input);
  speed_scale = sqrt (sigma/(rw*diameter));
  time_scale = diameter/speed_scale;
  tstop = duration/time_scale;
  ar = 0.5/cbrt (ratio);
  az = ratio*ar;

  size (domain);
  origin (-L0/2., 0.);
  init_grid (1 << 5);
  rho1 = 1.; rho2 = ra/rw;
  mu1 = mw/(rw*speed_scale*diameter);
  mu2 = ma/(rw*speed_scale*diameter);
  f.sigma = 1.;
  G.x = -gravity*diameter/sq (speed_scale);
  TOLERANCE = 1e-5;
  history = fopen ("history.csv", "w");
  if (!history) {
    perror ("history.csv");
    return 1;
  }
  fputs ("time_s,volume_m3,center_z_m,velocity_z_m_s\n", history);
  run();
  return fclose (history) != 0;
}

event init (t = 0)
{
  refine (level < maxlevel && sq (x/az) + sq (y/ar) < 2.25);
  fraction (f, 1. - sq (x/az) - sq (y/ar));
}

event adapt (i++)
{
  adapt_wavelet ({f, u}, (double[]){0.0025, 0.01, 0.01}, maxlevel, 5);
}

static void measure (double now, double * center, double * extent)
{
  double liquid = 0., moment = 0., momentum = 0., edge = 0., wall = 0.;
  foreach (reduction(+:liquid) reduction(+:moment) reduction(+:momentum)
           reduction(max:edge) reduction(max:wall)) {
    double v = f[]*dv();
    liquid += v;
    moment += x*v;
    momentum += u.x[]*v;
    if (f[] > 1e-6) {
      edge = max (edge, hypot (x, y) + Delta);
      if (fabs (x) + 2.*Delta >= L0/2. || y + 2.*Delta >= L0)
        wall = 1.;
    }
  }
  if (!(liquid > 0.) || !isfinite (momentum) || wall > 0.) {
    fputs ("Drop is lost, nonfinite or too near a domain wall; check the setup.\n", stderr);
    exit (2);
  }
  *center = moment/liquid;
  *extent = edge;
  // AXI includes the cylindrical Jacobian y in dv(), but not the azimuthal 2*pi.
  fprintf (history, "%.17g,%.17g,%.17g,%.17g\n", now*time_scale,
           2.*pi*liquid*cube (diameter), *center*diameter, momentum/liquid*speed_scale);
}

event diagnostics (i++)
{
  static int next = 0;
  if (t < tstop*(1. - 1e-12) && t >= tstop*next/(samples - 1)) {
    double center, extent;
    measure (t, &center, &extent);
    do
      next++;
    while (t >= tstop*next/(samples - 1));
  }
}

static int inside_drop (double center, double ca, double sa, double r)
{
  double axial = center + r*ca, radial = r*sa;
  if (axial <= -L0/2. || axial >= L0/2. || radial >= L0)
    return 0;
  return interpolate (f, axial, radial) >= 0.5;
}

event snapshot (t = tstop)
{
  double center, extent;
  measure (t, &center, &extent);
  FILE * facets = fopen ("interface_facets.dat", "w");
  if (!facets) {
    perror ("interface_facets.dat");
    exit (1);
  }
  output_facets (f, facets);
  if (fclose (facets))
    exit (1);

  FILE * profile = fopen ("profile.csv", "w");
  if (!profile) {
    perror ("profile.csv");
    exit (1);
  }
  fputs ("theta_rad,radius_m\n", profile);
  boundary ({f});
  double step = ldexp (L0, -maxlevel - 1);
  double limit = extent + fabs (center) + step;
  for (int j = 0; j < angles; j++) {
    double theta = pi*j/(angles - 1);
    double ca = cos (theta), sa = sin (theta);
    double low = 0., high = 0.;
    int valid = inside_drop (center, ca, sa, 0.);
    for (double r = step; r <= limit && valid; r += step) {
      if (!inside_drop (center, ca, sa, r)) {
        if (high == 0.) {
          low = r - step;
          high = r;
        }
      }
      else if (high != 0.)
        valid = 0;
    }
    // Leave missing radii explicit; the raw interface can still be inspected.
    if (!valid || high == 0.)
      fprintf (profile, "%.17g,NaN\n", theta);
    else {
      for (int k = 0; k < 20; k++) {
        double mid = (low + high)/2.;
        if (inside_drop (center, ca, sa, mid))
          low = mid;
        else
          high = mid;
      }
      fprintf (profile, "%.17g,%.17g\n", theta, diameter*(low + high)/2.);
    }
  }
  if (fclose (profile))
    exit (1);
  return 1;
}
