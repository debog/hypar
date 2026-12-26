/*! @file hypar_library.h
    @brief Functions that run a simulation
    @author Debojyoti Ghosh

    The main program calls them in this order: HyParCreate(), HyParInitialize(), HyParSolve(),
    HyParDestroy(). Each returns 0, or another number on an error.
*/

#ifndef _HYPAR_LIBRARY_H_
#define _HYPAR_LIBRARY_H_

/*! A simulation */
typedef struct HyParInstance HyParInstance;

/*! Create a simulation: its type (single, ensemble, sparse grids) follows from the input files
    in the working directory. */
int HyParCreate(HyParInstance**);

/*! Read the input files and the initial solution, and initialize the simulation */
int HyParInitialize(HyParInstance*);

/*! Solve in time, write the solutions to file, and report the errors and wall times */
int HyParSolve(HyParInstance*);

/*! Free the simulation and set the pointer to NULL */
int HyParDestroy(HyParInstance**);

#endif
