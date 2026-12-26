/*! @file test_library.c
 *  @brief Test of the C interface: simulations run one after another by a host program
 *  @author Debojyoti Ghosh
 *
 *  Each MPI rank runs its own simulation of a sine wave advected over one period, in its own
 *  directory. The error must be small, and running it again must give the same solution.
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

/* Write the input files of the simulation to the working directory */
static int writeInputs()
{
  int i, ierr = 0;
  ierr += writeFile("solver.inp",
                    "begin\n  ndims 1\n  nvars 1\n  size 40\n  iproc 1\n  ghost 3\n"
                    "  n_iter 80\n  dt 0.0125\n  time_scheme rk\n  time_scheme_type 44\n"
                    "  hyp_space_scheme upw5\n  screen_op_iter 40\n  file_op_iter 80\n"
                    "  op_file_format text\n  op_overwrite yes\n"
                    "  model linear-advection-diffusion-reaction\nend\n");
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

int main(int argc, char **argv)
{
  int i, rank = 0, comm = 0, failed = 0, n_failed = 0;
  char directory[64];
  double first[N_POINTS], second[N_POINTS], error = 0.0, difference = 0.0;

#ifndef serial
  MPI_Init(&argc,&argv);
  MPI_Comm_rank(MPI_COMM_WORLD,&rank);
  comm = MPI_Comm_c2f(MPI_COMM_SELF);
#endif

  sprintf(directory,"test_library_%d",rank);
  mkdir(directory,0755);
  failed = (chdir(directory) != 0) || (HyParLibraryVersion() != _HYPAR_LIBRARY_VERSION_)
           || writeInputs() || runSimulation(comm,first) || runSimulation(comm,second);

  if (!failed) {
    for (i = 0; i < N_POINTS; i++) {
      error = fmax(error, fabs(first[i]-sin(8.0*atan(1.0)*i/N_POINTS)));
      difference = fmax(difference, fabs(first[i]-second[i]));
    }
    failed = (error > TOLERANCE) || (difference > 0.0);
    printf("[%s] rank %d: error %1.4e, difference of the second run %1.4e\n",
           (failed ? "FAIL" : "PASS"), rank, error, difference);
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
