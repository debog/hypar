/*! @file test_library.c
 *  @brief Test of the C interface: simulations run one after another by a host program
 *  @author Debojyoti Ghosh
 *
 *  Each MPI rank runs its own simulation of a sine wave advected over one period, in its own
 *  directory. The error must be small, and running it again must give the same solution. The error
 *  must also be small when this program integrates in time with the right-hand side of HyPar.
 *  Then all the ranks run one simulation that takes its initial solution from a function of this
 *  program and gives its solutions to another one: the same final solution, and no files.
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <unistd.h>
#include <sys/stat.h>
#ifndef serial
#include <mpi.h>
#endif
#include <hypar_library.h>

#define N_POINTS 40
#define TOLERANCE 1e-3

/* Write a file */
static int writeFile(const char *name, const char *text)
{
  FILE *out = fopen(name,"w");
  if (!out) { return 1; }
  fputs(text,out);
  fclose(out);
  return 0;
}

/* Write the main input file for a number of ranks */
static int writeSolverInput(const char *iproc)
{
  char text[1024];
  snprintf(text,sizeof(text),
           "begin\n  ndims 1\n  nvars 1\n  size 40\n  iproc %s\n  ghost 3\n"
           "  n_iter 80\n  dt 0.0125\n  time_scheme rk\n  time_scheme_type 44\n"
           "  hyp_space_scheme upw5\n  screen_op_iter 40\n  file_op_iter 80\n"
           "  op_file_format text\n  op_overwrite yes\n"
           "  model linear-advection-diffusion-reaction\nend\n",iproc);
  return writeFile("solver.inp",text);
}

/* Write the input files of the simulation to the working directory */
static int writeInputs()
{
  int i, ierr = 0;
  ierr += writeSolverInput("1");
  ierr += writeFile("physics.inp","begin\n  advection 1.0\nend\n");
  ierr += writeFile("boundary.inp","2\nperiodic 0 1 0 0\nperiodic 0 -1 0 0\n");

  const char *names[2] = {"initial.inp","exact.inp"};
  for (int f = 0; f < 2; f++) {
    FILE *out = fopen(names[f],"w");
    if (!out) { return 1; }
    for (i = 0; i < N_POINTS; i++) { fprintf(out,"%1.16e ",(double)i/N_POINTS); }
    fprintf(out,"\n");
    for (i = 0; i < N_POINTS; i++) { fprintf(out,"%1.16e ",sin(8.0*atan(1.0)*i/N_POINTS)); }
    fprintf(out,"\n");
    fclose(out);
  }
  return ierr;
}

/* Run the simulation in the working directory, and read the final solution */
static int runSimulation(int comm, double *solution)
{
  HyParInstance *run = NULL;
  int i, ierr;
  ierr = HyParCreate(&run,comm);  if (ierr) { return ierr; }
  ierr = HyParInitialize(run);    if (ierr) { return ierr; }
  ierr = HyParSolve(run);         if (ierr) { return ierr; }
  ierr = HyParDestroy(&run);      if (ierr) { return ierr; }
  if (run) { return 1; }

  FILE *in = fopen("op.dat","r");
  if (!in) { return 1; }
  for (i = 0; i < N_POINTS; i++) {
    int index;
    double x;
    if (fscanf(in,"%d %lf %lf",&index,&x,&solution[i]) != 3) { ierr = 1; }
  }
  fclose(in);
  return ierr;
}

/* Integrate the simulation in the working directory to one period by a third-order Runge-Kutta
   method of this program, which takes the right-hand side from HyPar */
static int integrateRHS(int comm, double *u)
{
  HyParInstance *run = NULL;
  int i, stage, step, ierr, ndims, nvars, start[1], size[1];
  double old[N_POINTS], rhs[N_POINTS], dt = 0.0125;
  const double a[3] = {0.0, 0.75, 1.0/3.0};
  ierr = HyParCreate(&run,comm);  if (ierr) { return ierr; }
  ierr = HyParInitialize(run);    if (ierr) { return ierr; }
  ierr = HyParLocalGrid(run,&ndims,&nvars,start,size);  if (ierr) { return ierr; }
  if ((ndims != 1) || (nvars != 1) || (start[0] != 0) || (size[0] != N_POINTS)) { return 1; }

  for (i = 0; i < N_POINTS; i++) { u[i] = sin(8.0*atan(1.0)*i/N_POINTS); }
  for (step = 0; step < 80; step++) {
    memcpy(old,u,sizeof(old));
    for (stage = 0; stage < 3; stage++) {
      ierr = HyParComputeRHS(run,u,step*dt,rhs);  if (ierr) { return ierr; }
      for (i = 0; i < N_POINTS; i++) { u[i] = a[stage]*old[i] + (1.0-a[stage])*(u[i]+dt*rhs[i]); }
    }
  }
  return HyParDestroy(&run);
}

/* What the output function of the simulation received */
typedef struct {
  int calls;                  /* number of calls */
  int start, size;            /* points of this rank */
  double time;                /* time of the last solution */
  double solution[N_POINTS];  /* the last solution */
} Outputs;

/* The initial solution on the points of this rank */
static int initialSolution(void *context, int ndims, int nvars, const int *start, const int *size,
                           double *x, double *u)
{
  int i;
  (void) context;
  if ((ndims != 1) || (nvars != 1)) { return 1; }
  for (i = 0; i < size[0]; i++) {
    x[i] = (double)(start[0]+i)/N_POINTS;
    u[i] = sin(8.0*atan(1.0)*(start[0]+i)/N_POINTS);
  }
  return 0;
}

/* An initial solution that is not available */
static int noSolution(void *context, int ndims, int nvars, const int *start, const int *size,
                      double *x, double *u)
{
  (void) context; (void) ndims; (void) nvars; (void) size; (void) x; (void) u;
  return (start[0] == 0);
}

/* Keep the solution on the points of this rank */
static int keepSolution(void *context, int ndims, int nvars, const int *start, const int *size,
                        double t, const double *u)
{
  Outputs *outputs = (Outputs*) context;
  if ((ndims != 1) || (nvars != 1)) { return 1; }
  outputs->calls++;
  outputs->start = start[0];
  outputs->size = size[0];
  outputs->time = t;
  memcpy(outputs->solution,u,size[0]*sizeof(double));
  return 0;
}

/* Run one simulation on all the ranks, with functions in place of the files, and compare its final
   solution with that of a run on one rank */
static int runWithFunctions(int comm, int nproc, const double *expected, double *difference)
{
  HyParInstance *run = NULL;
  Outputs outputs = {0, 0, 0, 0.0, {0.0}};
  int i, ierr;
  char iproc[16];
  sprintf(iproc,"%d",nproc);
  ierr = writeSolverInput(iproc);   if (ierr) { return ierr; }
  remove("initial.inp");
  remove("exact.inp");
  remove("op.dat");

  ierr = HyParCreate(&run,comm);                                  if (ierr) { return ierr; }
  ierr = HyParSetInitialFunction(run,noSolution,NULL);            if (ierr) { return ierr; }
  if (!HyParInitialize(run)) { return 1; }
  ierr = HyParDestroy(&run);                                      if (ierr) { return ierr; }

  ierr = HyParCreate(&run,comm);                                  if (ierr) { return ierr; }
  ierr = HyParSetInitialFunction(run,initialSolution,NULL);       if (ierr) { return ierr; }
  ierr = HyParSetOutputFunction(run,keepSolution,&outputs);       if (ierr) { return ierr; }
  ierr = HyParInitialize(run);                                    if (ierr) { return ierr; }
  ierr = HyParSolve(run);                                         if (ierr) { return ierr; }
  ierr = HyParDestroy(&run);                                      if (ierr) { return ierr; }

  FILE *file = fopen("op.dat","r");
  if (file) { fclose(file); return 1; }
  if ((outputs.calls != 2) || (fabs(outputs.time-1.0) > 1e-12)) { return 1; }
  *difference = 0.0;
  for (i = 0; i < outputs.size; i++) {
    *difference = fmax(*difference, fabs(outputs.solution[i]-expected[outputs.start+i]));
  }
  return 0;
}

int main(int argc, char **argv)
{
  int i, rank = 0, nproc = 1, comm = 0, world = 0, failed = 0, n_failed = 0;
  char directory[64];
  double first[N_POINTS], second[N_POINTS], own[N_POINTS], error = 0.0, difference = 0.0, error_own = 0.0,
         difference_functions = 0.0;

#ifndef serial
  MPI_Init(&argc,&argv);
  MPI_Comm_rank(MPI_COMM_WORLD,&rank);
  MPI_Comm_size(MPI_COMM_WORLD,&nproc);
  comm = MPI_Comm_c2f(MPI_COMM_SELF);
  world = MPI_Comm_c2f(MPI_COMM_WORLD);
#endif

  sprintf(directory,"test_library_%d",rank);
  mkdir(directory,0755);
  failed = (chdir(directory) != 0) || (HyParLibraryVersion() != _HYPAR_LIBRARY_VERSION_)
           || writeInputs() || runSimulation(comm,first) || runSimulation(comm,second)
           || integrateRHS(comm,own);

  /* one simulation on all the ranks, if all of them got here */
  n_failed = failed;
#ifndef serial
  MPI_Allreduce(&failed,&n_failed,1,MPI_INT,MPI_SUM,MPI_COMM_WORLD);
#endif
  failed = failed || n_failed || runWithFunctions(world,nproc,first,&difference_functions);

  if (!failed) {
    for (i = 0; i < N_POINTS; i++) {
      error = fmax(error, fabs(first[i]-sin(8.0*atan(1.0)*i/N_POINTS)));
      difference = fmax(difference, fabs(first[i]-second[i]));
      error_own = fmax(error_own, fabs(own[i]-sin(8.0*atan(1.0)*i/N_POINTS)));
    }
    failed = (error > TOLERANCE) || (difference > 0.0) || !(error_own <= TOLERANCE)
             || !(difference_functions <= 1e-13);
    printf("[%s] rank %d: error %1.4e, difference of the second run %1.4e, error with own time integration %1.4e, "
           "difference with functions in place of files %1.4e\n",
           (failed ? "FAIL" : "PASS"), rank, error, difference, error_own,
           difference_functions);
  } else {
    printf("[FAIL] rank %d: a simulation did not run\n",rank);
  }

  n_failed = failed;
#ifndef serial
  MPI_Allreduce(&failed,&n_failed,1,MPI_INT,MPI_SUM,MPI_COMM_WORLD);
  MPI_Finalize();
#endif
  return (n_failed ? 1 : 0);
}
