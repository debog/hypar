/*! @file main.c
 *  @brief Main driver.
 * The main driver function that calls the initialization, solving, and cleaning up functions.
 *  @author Debojyoti Ghosh
*/

/*! @mainpage

  @author Debojyoti Ghosh [\b Email: (first name) (dot) (last name) (at) gmail (dot) com, \b Website: http://debog.github.io/]
  @author John Loffeld
  @author Youngdae Kim

  HyPar: Hyperbolic-Parabolic (with Source) Partial Differential Equations Solver
  -------------------------------------------------------------------------------

  HyPar is a finite-difference algorithm to solve hyperbolic-parabolic partial differential
  equations (with source terms) on Cartesian grids. It is a unified framework that can handle
  systems of PDEs with arbitrary number of spatial dimensions and solution components. It
  provides the spatial discretization and time integration functions, functions to read and
  write solutions from/to files, as well as functions required to solve the system on parallel
  (MPI) platforms. The physical models define the physics-specific functions such as the exact
  forms of the hyperbolic flux, parabolic flux, source terms, upwinding functions, etc.

  Features
  --------
  + Solves <B>hyperbolic-parabolic PDEs with source terms</B>.
  + Allows arbitrary number of <B>spatial dimensions</B> and <B>vector components per grid point</B>.
  + Solves the PDEs over <B>Cartesian</B> grids.
  + Can use <B>sparse grids</B> for faster computations on high-dimensional problems
  + Written entirely in C/C++ and uses the MPICH library. It can use OpenMP threads and CUDA
    on NVidia GPUs, but these are works-in-progress.
  + Can be <B>compiled with PETSc</B> (https://petsc.org/release/), if available, where
    it can use PETSc's time integration module TS (https://petsc.org/release/src/ts/).
  + For 3-dimensional simulations, the <B>immersed boundaries</B> can be used to
    solve over non-Cartesian geometries.
  + Can be <B>compiled with libROM</B> (https://www.librom.net/), if available, where
    it can be used with the reduced order modeling tools implemented in libROM.
  + Can be <B>compiled with Python</B> (https://www.python.org/), if available, to enable
    features like in-situ plotting of solution.

  HyPar has been developed to be scalable, and apart from the usual functionalities to
  solve a system of PDEs on distributed architectures, it provides scalable file I/O
  functions. It has been tested on several platforms, including DOE Leadership-class
  supercomputers, with up to ~0.5 million MPI ranks.

  Download
  --------
  The code is available at:
  + https://github.com/debog/hypar
  + https://gitlab.com/debojyoti.ghosh/hypar

  Follow the instructions on these pages to clone using git. For example,
  + git clone git@gitlab.com:debojyoti.ghosh/hypar.git
  + git clone https://github.com/debog/hypar.git

  Both these platforms allow downloading the package as a zip/tarball, for example
  + https://github.com/debog/hypar/archive/refs/heads/master.zip
  + https://gitlab.com/debojyoti.ghosh/hypar/-/archive/master/hypar-master.zip

  Documentation
  -------------
  + Online documentation: https://hypar.readthedocs.io/en/latest/
  + To generate a local copy of this documentation, run "doxygen Doxyfile" in $(root_dir). The folder $(root_dir)/doc
    should contain the generated documentation in HTML format.

  Compiling
  ---------

  HyPar supports two build systems: <B>GNU Autotools</B> (traditional) and <B>CMake</B> (modern).

  \b Compiling \b with \b CMake \b (Recommended):

  CMake provides a modern build system with automatic dependency detection. To compile HyPar with CMake, follow these
  steps in the root directory:

        mkdir build
        cd build
        cmake [options] ..
        cmake --build . -j$(nproc)

  The executable will be created at \a build/src/HyPar.

  \b CMake \b Options:
  + \b -DENABLE_SERIAL=ON: Compile a serial version without MPI.
  + \b -DENABLE_SHARED=ON: Also build a shared library, to run HyPar from another program (see hypar_library.h).
  + \b -DENABLE_OMP=ON: Enable OpenMP threads.
  + \b -DENABLE_CUDA=ON: Enable CUDA if NVidia GPU present.
  + \b -DENABLE_SCALAPACK=ON: Enable ScaLAPACK.
  + \b -DENABLE_FFTW=ON: Enable FFTW (*needs MPI*).
  + \b -DENABLE_PYTHON=ON: Enable Python interface.
  + \b -DCUDAToolkit_ROOT=/path/to/cuda: Specify CUDA installation path.
  + \b -DCMAKE_INSTALL_PREFIX=/path/to/install: Specify installation directory.
  + \b -DCMAKE_BUILD_TYPE=Release: Set build type (Debug, Release, RelWithDebInfo, MinSizeRel).

  \b CMake \b Examples:

  Serial build:

        mkdir build && cd build
        cmake -DENABLE_SERIAL=ON ..
        cmake --build . -j$(nproc)

  Parallel build with CUDA and OpenMP:

        mkdir build && cd build
        cmake -DENABLE_CUDA=ON -DENABLE_OMP=ON ..
        cmake --build . -j$(nproc)

  Full-featured build with PETSc and libROM:

        export PETSC_DIR=/path/to/petsc
        export PETSC_ARCH=arch-linux-c-opt
        export LIBROM_DIR=/path/to/librom
        mkdir build && cd build
        cmake -DENABLE_CUDA=ON -DENABLE_OMP=ON -DENABLE_FFTW=ON -DENABLE_SCALAPACK=ON ..
        cmake --build . -j$(nproc)

  For detailed CMake options, see CMAKE.md in the repository root.

  \b Compiling \b with \b Autotools:

  To compile HyPar with Autotools, follow these steps in the root directory:

        autoreconf -i
        [CFLAGS="..."] [CXXFLAGS="..."] ./configure [options]
        make
        make install

  CFLAGS and CXXFLAGS should include all the compiler flags.

  \b Note: Default installation target is its own directory, and thus "make install" should not require
           administrative privileges. The binary will be placed in \a bin/ subdirectory.

  \b Autotools \b Options:

  The configure options can include options such as BLAS/LAPACK location, MPI directory, etc. Type "./configure --help"
  to see a full list. The options specific to HyPar are:
  + \--enable-serial: Compile a serial version without MPI.
  + \--with-mpi-dir: Specify path where mpicc is installed, if not in standard path.
  + \--enable-omp: Enable OpenMP threads.
  + \--enable-cuda: Enable CUDA if NVidia GPU present.
  + \--enable-python: Enable Python interface.
  + \--with-cuda-dir: Specify path where CUDA is installed, if not in standard path.
  + \--enable-scalapack: Enable ScaLAPACK (this will make available a tridiagonal solver using ScaLAPACK).
  + \--enable-fftw: Enable FFTW (this will make available features that use the FFTW library; *needs MPI*).
  + \--with-blas-dir: Specify path where BLAS is installed (relevant only if \--enable-scalapack is specified).
  + \--with-lapack-dir: Specify path where LAPACK is installed (relevant only if \--enable-scalapack is specified).
  + \--with-scalapack-dir: Specify path where ScaLAPACK is installed (relevant only if \--enable-scalapack is specified).
  + \--with-fftw-dir: Specify path where FFTW is installed (relevant only if \--enable-fftw is specified). Note that the FFTW library should be compiled with MPI.
  + \--with-fortran-lib: Specify path where FORTRAN libraries are installed (for ScaLAPACK) (relevant only if \--enable-scalapack
    is specified).

  \b Notes:

  + Limited parts of the code have been implemented on CUDA. See \b Examples for currently available
    CUDA-enabled simulations.
  + Interfacing with Python and the features it enables are a work-in-progress. It is not very robust; for example
    it may result in inexplicable segmentation faults depending on the Python version and the MPI library. It should
    work okay when compiled with OpenMPI and when compiled without any MPI (serial). It is based on the approach
    in PythonFOAM (https://github.com/argonne-lcf/PythonFOAM). The following environment variables must be
    consistently defined:
    + \b PYTHON_LIB_PATH - location of Python libraries
    + \b PYTHON_BIN_PATH - location of Python binary
    + \b PYTHON_INCLUDE_PATH - location of Python headers
    + \b NUMPY_INCLUDE_PATH - location of numpy headers (for eg., /path/to/python3.8/dist-packages/numpy/core/include)
    + \b PYTHON_LIB_NAME - name of the Python library (for eg., lpython3.8)

  Compiling with other scientific computing libraries
  ---------------------------------------------------

  HyPar can be compiled with and use the functionalities of the following libraries. It is assumed that the user
  is familiar with them and has access to their documentation.

  \b Compiling \b with \b PETSc:
  Install PETSc and make sure the environment variables \b PETSC_DIR and \b PETSC_ARCH are defined. Please see PETSc's
  installation instructions for this. Once these environment variables are present, HyPar will use them to compile
  itself with PETSc functionalities.

  \b Compiling \b with \b libROM:
  Download and compile libROM and make sure the environment variable \b LIBROM_DIR is defined as the location of libROM
  source directory. Once this environment variable is present, HyPar will use it to compile itself with libROM functionalities.

  Notes
  -----
  + This package has been tested using the GNU C and C++ compilers. The configuration script is designed to look for these
    compilers only.
  + Feel free to contact me about anything regarding this (doubts/difficulties/suggestions).
  + Feel free to use and modify the code in any way.

  Running
  -------
  + It's best to start with some examples. See the section on examples.
  + To run more cases, see the section in input files for a complete description of input files required.

  Testing and Baselines
  ---------------------
  + A set of baselines are available at: https://gitlab.com/debojyoti.ghosh/hypar_baselines
    These were obtained using the master branch of the main HyPar repo.
  + The script Extras/generate_baselines.sh can be used to clone this baselines repo and
    regenerate the solutions.
  + The scripts Extras/test_local.sh and Extras/test_repo.sh can be used to test a local or
    remote copy (git repo and branch) of HyPar against these baselines.
*/

#include <stdio.h>
#include <stdlib.h>

#ifdef with_petsc
#include <petscinterface.h>
#endif

#ifdef with_python
#include <Python.h>
#ifdef with_python_numpy
#define NPY_NO_DEPRECATED_API NPY_1_7_API_VERSION
#include <numpy/arrayobject.h>
#endif
#endif

#include <mpivars_cpp.h>
#include <hypar_library.h>

static const char help[] = "HyPar - A finite-difference algorithm for solving hyperbolic-parabolic PDEs";

#ifdef with_python
static void initializePython(int);
static void initializePythonPlotting(int);
#endif

/*!
 * \brief Main driver
 *
 * The main driver function that calls the initialization, solving, and cleaning up functions.
*/
int main(int argc, char **argv)
{
  int ierr = 0, rank = 0, comm = 0;

#ifdef serial
  printf("HyPar - Serial Version\n");
#else
  MPI_Comm world;
  int nproc;
  MPI_Init(&argc,&argv);
  MPI_Comm_dup(MPI_COMM_WORLD, &world);
  MPI_Comm_rank(MPI_COMM_WORLD,&rank );
  MPI_Comm_size(MPI_COMM_WORLD,&nproc);
  comm = MPI_Comm_c2f(world);
  if (!rank) printf("HyPar - Parallel (MPI) version with %d processes\n",nproc);
#endif

#ifdef with_petsc
  PetscInitialize(&argc,&argv,(char*)0,help);
  if (!rank) printf("Compiled with PETSc time integration.\n");
#endif

#ifdef with_python
  initializePython(rank);
  initializePythonPlotting(rank);
#endif

  HyParInstance *run = NULL;
  ierr = HyParCreate(&run, comm); if (ierr) { return(ierr); }
  ierr = HyParInitialize(run);    if (ierr) { return(ierr); }
  ierr = HyParSolve(run);         if (ierr) { return(ierr); }
  ierr = HyParDestroy(&run);      if (ierr) { return(ierr); }
  if (!rank) printf("Finished.\n");

#ifdef with_python
  Py_Finalize();
#endif

#ifdef with_petsc
  PetscFinalize();
#endif

#ifndef serial
  MPI_Comm_free(&world);
  MPI_Finalize();
#endif

  return(0);
}

#ifdef with_python
/*! Initialize Python interpreter */
void initializePython(int a_rank /*!< MPI rank */)
{
  Py_Initialize();
  if (!a_rank) printf("Initialized Python.\n");
  PyRun_SimpleString("import os");
  PyRun_SimpleString("hypar_dir = os.environ.get('HYPAR_DIR')");
#ifndef serial
  MPI_Barrier(MPI_COMM_WORLD);
#endif
  return;
}

/*! Initialize Python plotting stuff */
void initializePythonPlotting(int a_rank /*!< MPI rank */)
{
  /* load plotting tools and scripts */
  PyRun_SimpleString("hypar_dir_plt_py = hypar_dir + '/src/PlottingFunctions'");
  PyRun_SimpleString("import sys");
  PyRun_SimpleString("sys.path.append(hypar_dir_plt_py)");
  if (!a_rank) {
    PyRun_SimpleString
      ("print('Added plotting script directory (%s) to Python path.' % hypar_dir_plt_py)");
  }
#ifndef serial
  MPI_Barrier(MPI_COMM_WORLD);
#endif
  return;
}

#endif
