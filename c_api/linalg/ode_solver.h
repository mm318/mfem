#ifndef CMFEM_ODE_SOLVER_H
#define CMFEM_ODE_SOLVER_H

#include "../common.h"
#include "time_dependent_operator.h"

CMFEM_STORAGE(ODESolver, 8);

CMFEM_BEGIN_EXTERN_C

CMFEM_ODESolver *CMFEM_ODESolver_NewType(int type);
CMFEM_ODESolver *CMFEM_ODESolver_NewImexType(int type);
void CMFEM_ODESolver_Delete(CMFEM_ODESolver *solver);
void CMFEM_ODESolver_Init(CMFEM_ODESolver *solver,
                          CMFEM_TimeDependentOperator *oper);
// Call after Init; the solver checks whether it supports the requested type.
void CMFEM_ODESolver_SetImplicitVariableType(
   CMFEM_ODESolver *solver,
   enum CMFEM_ImplicitVariableType variable_type);
void CMFEM_ODESolver_Step(CMFEM_ODESolver *solver,
                          CMFEM_Vector *u,
                          double *time,
                          double *dt);

CMFEM_END_EXTERN_C

#endif
