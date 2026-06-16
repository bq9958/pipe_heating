#define USE_SMALL_ANGLE 1
#define USE_CONTACT_ANGLE 1
#define USE_CONJUGATE_HEAT 2
#define USE_GFM 1

#if USE_GFM
#define NOSHIFTING
#else
#define INT_USE_UF
#define SHIFT_TO_GAS
#endif

#define CONSISTENTPHASE2
#define FILTERED
#define INTGRAD_3rd

#include "axi.h"
#if USE_GFM
#include "velocity-jump.h"
#else
#include "centered-evaporation.h"
#include "centered-doubled.h"
#endif
#include "contact-evaporation.h"
#include "mytwo-phase.h"
#include "mytension.h"
#include "evaporation.h"
#include "temperature-gradient.h"
#include "mysolid.h"
#include "mytag.h"
#include "mybc.h"
#include "myfunctions.h"
#include "output_vtu.h"
#include <sys/stat.h>
#include <sys/types.h>

#define L_pipe 0.005
#define R_pipe 0.005

#define T_HOT 398.15
#define T_SAT 373.15
#define T_COLD 372.15

vector h[];
double theta0 = 60.0;

double lambda1, lambda2, cp1, cp2, dhev;
double TL0, TG0, TIntVal, Tsat;

#if USE_CONJUGATE_HEAT
double rhos, lambdas, cps;
double rhos2, lambdas2, cps2;
double thickness_heater;
scalar vof_heater[];
#endif

int Ncell = 128;
int maxlevel = 9, minlevel = 5;
int dump_num = 0;
const double femax = 1e-6;
const int num_refine = 1;
const double tshift = 0.0;
const double film_height = 15e-3;
const double remove_height = 8.0e-3;

double SOLID_LEN_y_global = 0.0005; // 0.5 mm wall thickness

double delta_q_case(double x, double t)
{
  double heatflux = 3.33e4;
  return heatflux / SOLID_LEN_y_global;
}

double Lsize;
const double final_time = 10.0;

u.n[left] = dirichlet(0);
u.n[right] = dirichlet(0);
u.n[top] = dirichlet(0);

p[top] = dirichlet(0);

T[left] = dirichlet(T_HOT);
T[right] = dirichlet(T_COLD);
TL[left] = dirichlet(T_HOT);
TL[right] = dirichlet(T_COLD);
TG[left] = dirichlet(T_HOT);
TG[right] = dirichlet(T_COLD);
TS[left] = neumann(0);
TS[right] = neumann(0);
TS[top] = neumann(0);

char outdir[128];

void initProperties()
{
  rho2 = 0.598;    mu2 = 1.22e-5;
  lambda2 = 0.0246; cp2 = 2080;

  rho1 = 958;      mu1 = 2.82e-4;
  lambda1 = 0.677; cp1 = 4220;

  dhev = 2.26e6;
  Tsat = T_SAT;
  TIntVal = T_SAT;
  TL0 = T_SAT;
  TG0 = T_SAT;

  rhos = 8960.0;    lambdas = 401.0;   cps = 385.0;
  rhos2 = 8960.0;   lambdas2 = 401.0;  cps2 = 385.0;

  thickness_heater = 500e-9;
  Rcc = 0.0;

  delta_q_volume = delta_q_case;

  f.sigma = 0.0589;
}

int main (int argc, char * argv[])
{
  if (pid() == 0)
  {
    if (argc >= 2) maxlevel = atoi(argv[1]);
    if (argc >= 3) theta0 = atof(argv[2]);
    if (argc >= 4) SOLID_LEN_y_global = atof(argv[3]);
  }

#if _MPI
  MPI_Bcast(&maxlevel, 1, MPI_INT, 0, MPI_COMM_WORLD);
  MPI_Bcast(&theta0, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  MPI_Bcast(&SOLID_LEN_y_global, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
#endif

  SOLID_LEN_x = 0.0;
  SOLID_LEN_y = SOLID_LEN_y_global;

  Lsize = R_pipe + SOLID_LEN_y;
  init_grid(Ncell);
  size(Lsize);
  origin(0, 0);

  CFL = 0.1;
  CFL_SF = 0.5;
  TOLERANCE = 1e-4;
  TOL_DIFFUSION = 1e-5;

  initProperties();

  sprintf(outdir, "Result_Thot%.2f_Tcold%.2f_solid%.1f",
          T_HOT, T_COLD, SOLID_LEN_y*1e3);

  mkdir(outdir, 0777);

  run();
}

event defaults (i = 0)
{
  for (int ib = 0; ib < nboundary; ib++)
  {
    pf.boundary[ib] = p.boundary[ib];
    pf.boundary_homogeneous[ib] = p.boundary_homogeneous[ib];
#if VELOCITY_JUMP
    u1.x.boundary[ib] = u.x.boundary[ib];
    u1.x.boundary_homogeneous[ib] = u.x.boundary_homogeneous[ib];
    u2.x.boundary[ib] = u.x.boundary[ib];
    u2.x.boundary_homogeneous[ib] = u.x.boundary_homogeneous[ib];
    uf1.x.boundary[ib] = uf.x.boundary[ib];
    uf1.x.boundary_homogeneous[ib] = uf.x.boundary_homogeneous[ib];
    uf2.x.boundary[ib] = uf.x.boundary[ib];
    uf2.x.boundary_homogeneous[ib] = uf.x.boundary_homogeneous[ib];
#else
    uext.x.boundary[ib] = u.x.boundary[ib];
    uext.x.boundary_homogeneous[ib] = u.x.boundary_homogeneous[ib];
#endif
    ufext.x.boundary[ib] = uf.x.boundary[ib];
    ufext.x.boundary_homogeneous[ib] = uf.x.boundary_homogeneous[ib];
  }

  setSolidFlag();

  if (IS_SOLID_y)
  {
    f.boundarySolid_y = boundarySolidNeumman_y;
    fu.boundarySolid_y = boundarySolidNeumman_y;
    fuext.boundarySolid_y = boundarySolidNeumman_y;
    uf.x.boundarySolid_y = boundarySolidVelF_y;
    ufext.x.boundarySolid_y = boundarySolidVelF_y;
    uf_save.x.boundarySolid_y = boundarySolidVelF_y;
#if VELOCITY_JUMP
    mEvapTotE.boundarySolid_y = boundarySolidNeumman_y;
    n.x.boundarySolid_y = boundarySolidVectorNeumann_y;
    uf1.x.boundarySolid_y = boundarySolidVelF_y;
    uf2.x.boundarySolid_y = boundarySolidVelF_y;
#endif
    mEvapTot.boundarySolid_y = boundarySolidNeumman_y;
    fL.boundarySolid_y = boundarySolidNeumman_y;
    fG.boundarySolid_y = boundarySolidNeumman_y;
    T.boundarySolid_y = boundarySolidNeumman_y;
    TL.boundarySolid_y = boundarySolidNeumman_y;
    TG.boundarySolid_y = boundarySolidNeumman_y;
  }

#if USE_SMALL_ANGLE
  f.boundarySolid_y = boundarySolidVOFSmallAngles_y;
#endif

#if USE_CONJUGATE_HEAT
  TL.boundarySolid_y = NULL;
  TG.boundarySolid_y = NULL;
  TS.boundarySolid_y = boundarySolidNeumman_y;
#endif

  foreach()
  {
    if (is_solid[])
      f[] = 0.0;
  }
  boundary({f});
}

event init (i = 0)
{
  fraction(f, max(L_pipe / 2.0 - x, x - (L_pipe - 0.0001)));

  foreach()
  {
    fL[] = f[];
    fG[] = 1.0 - f[];
    fu[] = f[];
    fuext[] = f[];
  }

  foreach()
  {
    TL[] = f[] > F_ERR ? Tsat : 0.0;
    TG[] = (1.0 - f[]) > F_ERR ? Tsat : 0.0;
    TS[] = is_solid[] ? Tsat : 0.0;
    T[] = is_solid[] ? TS[] : (TL[] + TG[]);
  }
}

event log_progress (i += 10)
{
  double max_u = statsf(u.x).max;
  double max_T = statsf(T).max;
  fprintf(stderr, "i=%d t=%.6f dt=%.2e max_u=%.4f max_T=%.2f\n",
          i, t, dt, max_u, max_T);
}

double last_x_center = 0.0;

event check_steady (t += 0.05)
{
  double current_x_center = 0.0;
  double n_count = 0.0;

  foreach()
  {
    if (f[] > 0.01 && f[] < 0.99 && y < R_pipe * 0.1 && x < L_pipe / 2.0 + 0.001)
    {
      current_x_center += x;
      n_count += 1.0;
    }
  }

  if (n_count > 0.0)
    current_x_center /= n_count;

  double dx = fabs(current_x_center - last_x_center);
  double current_max_u = statsf(u.x).max;

  if (t > 0.1 && dx < 1e-7 && current_max_u < 1e-4)
  {
    fprintf(stderr, ">>> steady state reached\n");
    return 1;
  }

  last_x_center = current_x_center;
}

#if TREE
event adapt (i++)
{
  scalar f_refine[], solid_refiney[];

  foreach()
  {
    f_refine[] = f[] * (1.0 - is_solid[]);
    solid_refiney[] = is_solid_y[];
  }

  foreach()
  {
    if (is_solid_y[] == 0.0 && is_solid_y[0, -1] == 1.0)
      solid_refiney[] = 0.5;
    if (is_solid_y[] == 1.0 && is_solid_y[0, 1] == 0.0)
      solid_refiney[] = 0.5;
  }

  setJumpVarAdaptation(solid_refiney, num_refine);
  setJumpVarAdaptation(f_refine, num_refine);
  boundarySolidNeummanNoauto(f_refine);
  adapt_wavelet({f_refine, solid_refiney},
                (double[]){femax, femax}, maxlevel, minlevel);
}
#endif

event beforePhaseChange (i++)
{
  remove_droplets_phasechange(f, threshold = 1.0e-20, minsize = 5);
  remove_droplets_phasechange(f, threshold = 1.0e-20, minsize = 5, bubbles = true);
  boundary({f});
}

// event acceleration (i++)
// {
//   face vector av = a;
//   foreach_face(x)
//     av.x[] -= 9.81;
// }

event movie (i++)
{
  scalar fg[];
  foreach()
    fg[] = (1.0 - f[]) * (1.0 - is_solid[]);

  scalar Tshow[];
  foreach()
    Tshow[] = is_solid[] ? TS[] : T[];

  vector ushow[];
  foreach()
  {
    foreach_dimension()
      ushow.x[] = u.x[] * (1.0 - is_solid[]);
  }

  char domainname[256];
  sprintf(domainname, "%s/domain-%03d", outdir, dump_num);
  output_vtu({f, Tshow, TS, is_solid}, {ushow}, domainname);

  char dumpname[256];
  sprintf(dumpname, "%s/dump-%05d", outdir, dump_num);
  dump(dumpname);
  dump_num++;
}

event end_backup (t = final_time)
{
  fprintf(stderr, "final time reached, stopping.\n");
}
