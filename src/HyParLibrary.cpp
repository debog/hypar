/*! @file HyParLibrary.cpp
    @brief C interface of HyPar
    @author Debojyoti Ghosh
*/

#include <stdio.h>
#include <stdlib.h>
#include <sys/time.h>
#include <string>

#ifdef with_petsc
#include <petscinterface.h>
#endif

#include <mpivars_cpp.h>
#include <simulation_library.h>
#include <hypar_library.h>

/*! \brief A simulation run through the C interface */
struct HyParInstance
{
  Simulation     *m_sim;          /*!< the simulation object */
#ifndef serial
  MPI_Comm        m_comm;         /*!< communicator of the simulation */
#endif
  int             m_rank,         /*!< MPI rank of this process */
                  m_nproc;        /*!< number of MPI ranks */
  bool            m_use_petscts;  /*!< use PETSc time integration */
  bool            m_initialized;  /*!< HyParInitialize() was completed */
  struct timeval  m_start;        /*!< time at which this object was created */
};

/*! Seconds between two times */
static double elapsedSeconds( const struct timeval& a_start,  /*!< start time */
                              const struct timeval& a_end     /*!< end time */ )
{
  long long walltime;
  walltime = (  (a_end.tv_sec * 1000000   + a_end.tv_usec  )
              - (a_start.tv_sec * 1000000 + a_start.tv_usec));
  return (double) walltime / 1000000.0;
}

/*! Type of the simulation, from the input files present in the working directory; -1 if they
    contradict each other */
static int simulationType()
{
  std::string ensemble_sim_fname(_ENSEMBLE_SIM_INP_FNAME_);
  std::string sparsegrids_sim_fname(_SPARSEGRIDS_SIM_INP_FNAME_);

  FILE *f_ensemble_sim = fopen(ensemble_sim_fname.c_str(), "r");
  FILE *f_sparsegrids_sim = fopen(sparsegrids_sim_fname.c_str(), "r");

  int sim_type = _SIM_TYPE_SINGLE_;
  if (f_ensemble_sim && f_sparsegrids_sim) {
    fprintf(stderr,"Error: Cannot have both %s and %s input files.\n",
            _ENSEMBLE_SIM_INP_FNAME_, _SPARSEGRIDS_SIM_INP_FNAME_);
    fprintf(stderr, "Remove one or both of them depending on the kind of simulation you want to run.\n");
    sim_type = -1;
  } else if (f_ensemble_sim) {
    sim_type = _SIM_TYPE_ENSEMBLE_;
  } else if (f_sparsegrids_sim) {
    sim_type = _SIM_TYPE_SPARSE_GRIDS_;
  }

  if (f_ensemble_sim)     { fclose(f_ensemble_sim); }
  if (f_sparsegrids_sim)  { fclose(f_sparsegrids_sim); }
  return sim_type;
}

/*! Report the outcome of a step of the simulation */
static int checkStep( const HyParInstance*  a_run,  /*!< the simulation */
                      const char*           a_name, /*!< name of the function called */
                      int                   a_ierr  /*!< value it returned */ )
{
  if (a_ierr) {
    printf("Error: Simulation::%s() returned with status %d on process %d.\n",
           a_name, a_ierr, a_run->m_rank);
  }
  return a_ierr;
}

/*! Version of the interface */
int HyParLibraryVersion(void)
{
  return _HYPAR_LIBRARY_VERSION_;
}

/*! Create a simulation */
int HyParCreate(HyParInstance **a_run,  /*!< the simulation created */
                int             a_comm  /*!< Fortran handle of the MPI communicator */ )
{
  *a_run = NULL;
  HyParInstance *run = new HyParInstance();
  run->m_nproc = 1;
  gettimeofday(&run->m_start,NULL);

#ifndef serial
  run->m_comm = MPI_Comm_f2c(a_comm);
  MPI_Comm_rank(run->m_comm,&run->m_rank );
  MPI_Comm_size(run->m_comm,&run->m_nproc);
#endif

  int sim_type = -1;
  if (!run->m_rank) { sim_type = simulationType(); }

#ifndef serial
  MPI_Bcast(&sim_type, 1, MPI_INT, 0, run->m_comm);
  if (sim_type > _SIM_TYPE_SINGLE_) {
    int result;
    MPI_Comm_compare(run->m_comm, MPI_COMM_WORLD, &result);
    if ((result != MPI_IDENT) && (result != MPI_CONGRUENT)) {
      if (!run->m_rank) {
        fprintf(stderr, "ERROR: ensemble and sparse grids simulations need all the ranks of MPI_COMM_WORLD.\n");
      }
      delete run;
      return 1;
    }
  }
#endif

  if (sim_type == _SIM_TYPE_SINGLE_) {
    run->m_sim = new SingleSimulation;
  } else if (sim_type == _SIM_TYPE_ENSEMBLE_) {
    if (!run->m_rank) { printf("-- Ensemble Simulation --\n"); }
    run->m_sim = new EnsembleSimulation;
  } else if (sim_type == _SIM_TYPE_SPARSE_GRIDS_) {
    if (!run->m_rank) { printf("-- Sparse Grids Simulation --\n"); }
    run->m_sim = new SparseGridsSimulation;
  } else {
    fprintf(stderr, "ERROR: invalid sim_type (%d) on rank %d.\n",
            sim_type, run->m_rank);
    delete run;
    return 1;
  }

  /* Allocate simulation objects */
  int ierr = checkStep(run, "define", run->m_sim->define(run->m_rank, run->m_nproc));
  if (ierr) { return ierr; }
  if (!run->m_sim->isDefined()) {
    printf("Error: Simulation::define() failed on rank %d\n",
           run->m_rank);
    return 1;
  }

#ifndef serial
  ierr = checkStep(run, "mpiCommDup", run->m_sim->mpiCommDup(run->m_comm));
  if (ierr) { return ierr; }
#endif

#ifdef with_petsc
  PetscBool petsc_initialized = PETSC_FALSE, use_petscts = PETSC_FALSE;
  PetscCall(PetscInitialized(&petsc_initialized));
  if (petsc_initialized == PETSC_TRUE) {
    PetscCall(PetscOptionsGetBool(nullptr,nullptr,"-use-petscts",&use_petscts,nullptr));
  }
  run->m_use_petscts = (use_petscts == PETSC_TRUE);
  run->m_sim->usePetscTS(use_petscts);
#endif

  *a_run = run;
  return 0;
}

/*! Initialize a simulation */
int HyParInitialize(HyParInstance *a_run /*!< the simulation */)
{
  Simulation *sim = a_run->m_sim;
  int ierr;

  /* Read Inputs */
  ierr = checkStep(a_run, "ReadInputs", sim->ReadInputs());
  if (ierr) { return ierr; }

  /* Initialize and allocate arrays */
  ierr = checkStep(a_run, "Initialize", sim->Initialize());
  if (ierr) { return ierr; }

  /* read and set grid & initial solution */
  ierr = checkStep(a_run, "InitialSolution", sim->InitialSolution());
  if (ierr) { return ierr; }

  /* Initialize domain boundaries */
  ierr = checkStep(a_run, "InitializeBoundaries", sim->InitializeBoundaries());
  if (ierr) { return ierr; }

  /* Initialize immersed boundaries */
  ierr = checkStep(a_run, "InitializeImmersedBoundaries", sim->InitializeImmersedBoundaries());
  if (ierr) { return ierr; }

  /* Initialize solvers */
  ierr = checkStep(a_run, "InitializeSolvers", sim->InitializeSolvers());
  if (ierr) { return ierr; }

  /* Initialize physics */
  ierr = checkStep(a_run, "InitializePhysics", sim->InitializePhysics());
  if (ierr) { return ierr; }

  /* Initialize physics data */
  ierr = checkStep(a_run, "InitializePhysicsData", sim->InitializePhysicsData());
  if (ierr) { return ierr; }

  /* Wrap up initializations */
  ierr = checkStep(a_run, "InitializationWrapup", sim->InitializationWrapup());
  if (ierr) { return ierr; }

  a_run->m_initialized = true;
  return 0;
}

/*! Run a simulation: integrate in time, write the solutions, errors and wall times */
int HyParSolve(HyParInstance *a_run /*!< the simulation */)
{
  struct timeval solve_start, solve_end, main_end;
  int ierr;

#ifndef serial
  MPI_Barrier(a_run->m_comm);
#endif
  gettimeofday(&solve_start,NULL);
#ifdef with_petsc
  if (a_run->m_use_petscts) {
    /* Use PETSc time-integration */
    ierr = checkStep(a_run, "SolvePETSc", a_run->m_sim->SolvePETSc());
  } else {
    /* Use native time-integration */
    ierr = checkStep(a_run, "Solve", a_run->m_sim->Solve());
  }
#else
  /* Use native time-integration */
  ierr = checkStep(a_run, "Solve", a_run->m_sim->Solve());
#endif
  if (ierr) { return ierr; }
  gettimeofday(&solve_end,NULL);
#ifndef serial
  MPI_Barrier(a_run->m_comm);
#endif
  gettimeofday(&main_end,NULL);

  /* calculate solver and total runtimes */
  double main_runtime = elapsedSeconds(a_run->m_start, main_end);
  double solver_runtime = elapsedSeconds(solve_start, solve_end);
#ifndef serial
  ierr = MPIMax_double(&main_runtime,&main_runtime,1,&a_run->m_comm); if (ierr) { return ierr; }
  ierr = MPIMax_double(&solver_runtime,&solver_runtime,1,&a_run->m_comm); if (ierr) { return ierr; }
#endif

  /* Write errors and other data */
  a_run->m_sim->WriteErrors(solver_runtime, main_runtime);
  return 0;
}

/*! The part of the grid that this rank holds */
int HyParLocalGrid( HyParInstance *a_run,   /*!< the simulation */
                    int           *a_ndims, /*!< number of dimensions */
                    int           *a_nvars, /*!< number of solution components */
                    int           *a_start, /*!< global index of the first point, by dimension */
                    int           *a_size   /*!< number of points, by dimension */ )
{
  if (!a_run->m_initialized) { return 1; }
  return checkStep(a_run, "LocalGrid", a_run->m_sim->LocalGrid(a_ndims, a_nvars, a_start, a_size));
}

/*! Compute the right-hand side of the semi-discrete equation */
int HyParComputeRHS(HyParInstance *a_run, /*!< the simulation */
                    const double  *a_u,   /*!< solution on this rank */
                    double        a_t,    /*!< time */
                    double        *a_rhs  /*!< right-hand side on this rank */ )
{
  if (!a_run->m_initialized) { return 1; }
  return checkStep(a_run, "ComputeRHS", a_run->m_sim->ComputeRHS(a_u, a_t, a_rhs));
}

/*! Compute the right-hand side with arrays in GPU memory */
int HyParComputeRHSDevice(HyParInstance *a_run, /*!< the simulation */
                          const double  *a_u,   /*!< solution on this rank */
                          double        a_t,    /*!< time */
                          double        *a_rhs  /*!< right-hand side on this rank */ )
{
  if (!a_run->m_initialized) { return 1; }
  return checkStep(a_run, "ComputeRHSDevice", a_run->m_sim->ComputeRHSDevice(a_u, a_t, a_rhs));
}

/*! Take the grid and the initial solution from a function */
int HyParSetInitialFunction(HyParInstance         *a_run,     /*!< the simulation */
                            HyParInitialFunction  a_function, /*!< the function */
                            void                  *a_context  /*!< its first argument */ )
{
  return checkStep(a_run, "SetInitialFunction", a_run->m_sim->SetInitialFunction(a_function, a_context));
}

/*! Give the solutions to a function */
int HyParSetOutputFunction( HyParInstance       *a_run,     /*!< the simulation */
                            HyParOutputFunction a_function, /*!< the function */
                            void                *a_context  /*!< its first argument */ )
{
  return checkStep(a_run, "SetOutputFunction", a_run->m_sim->SetOutputFunction(a_function, a_context));
}

/*! Free a simulation; the arrays of one whose initialization failed cannot be freed, since only
    some of them were allocated. */
int HyParDestroy(HyParInstance **a_run /*!< the simulation */)
{
  if (*a_run) {
    if ((*a_run)->m_initialized) { delete (*a_run)->m_sim; }
    delete *a_run;
    *a_run = NULL;
  }
  return 0;
}
