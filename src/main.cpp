/*
 _____ ___  ____   ____ 
|_   _/ _ \|  _ \ / ___|
  | || | | | |_) | |    
  | || |_| |  _ <| |___ 
  |_| \___/|_| \_\\____|
                        
*/

#include "UserData.h"
#include "FrozenChemistry.h"
#include "FrozenJacobian.h"
#include "FrozenStepSchedule.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include "solution.h"
#include "residue.h"
#include "macros.h"
#include "timing.h"

//DEBUG
//#include <math.h>

//#include <ida/ida.h>
//#include <ida/ida_direct.h>
//#include <ida/ida_spils.h>
//#include <sunmatrix/sunmatrix_band.h>
//#include <sunlinsol/sunlinsol_lapackband.h>
//#include <sunlinsol/sunlinsol_spgmr.h>
//#include <sunlinsol/sunlinsol_band.h>
//#include <ida/ida_band.h>

#include <cvode/cvode.h>               /* prototypes for CVODE fcts., consts. */
#include <kinsol/kinsol.h>		
#include <nvector/nvector_openmp.h>    /* serial N_Vector types, fcts., macros */
#include <nvector/nvector_serial.h>    /* serial N_Vector types, fcts., macros */
#include <sunmatrix/sunmatrix_band.h>  /* access to band SUNMatrix */
#include <sunlinsol/sunlinsol_lapackband.h>
#include <sunlinsol/sunlinsol_spgmr.h>
#include <sunlinsol/sunlinsol_band.h>  /* access to band SUNLinearSolver */
#include <cvode/cvode_direct.h>        /* access to CVDls interface */
#include <cvode/cvode_spils.h>
#include <sundials/sundials_types.h>   /* definition of type realtype */
#include <sundials/sundials_math.h>    /* definition of ABS and EXP */
#include <ctime>
#include <omp.h>


static int check_flag(void *flagvalue, 
		      const char *funcname, 
		      int opt);

static int attachLinearSolver(void* cvode, N_Vector y, UserData data,
                              SUNMatrix& matrix, SUNLinearSolver& solver,
                              FrozenJacobianCache& cache) {
    if (data->frozenGmres) {
        solver = SUNSPGMR(y, PREC_NONE, 20);
        if (check_flag(solver, "SUNSPGMR", 0)) return 1;
        int flag = CVSpilsSetLinearSolver(cvode, solver);
        return check_flag(&flag, "CVSpilsSetLinearSolver", 1);
    }

    const sunindextype bandwidth = 2 * data->nvar;
    matrix = SUNBandMatrix(data->neq, bandwidth, bandwidth, 2 * bandwidth);
    if (check_flag(matrix, "SUNBandMatrix", 0)) return 1;
    solver = SUNLapackBand(y, matrix);
    if (check_flag(solver, "SUNLapackBand", 0)) return 1;
    int flag = CVDlsSetLinearSolver(cvode, solver, matrix);
    if (check_flag(&flag, "CVDlsSetLinearSolver", 1)) return 1;
    if (data->frozenChemistry && data->frozenJacobianInterval > 1) {
        cache.cvode = cvode;
        data->frozenJacobian = &cache;
        flag = CVDlsSetJacFn(cvode, frozenBandJacobian);
        return check_flag(&flag, "CVDlsSetJacFn", 1);
    }
    return 0;
}

N_Vector make_vec(size_t n);

// CVodeReInit clears these counters. Include each rejected trial in the cost
// of reaching the next accepted state.
struct SolverWork {
    long internal = 0, errorFails = 0, nonlinearFails = 0, rhs = 0;
    long jac = 0, reuses = 0, jacRhs = 0, linearIters = 0, jvRhs = 0;

    void collect(void* cvode, bool gmres, FrozenJacobianCache& cache) {
        long steps = 0, etf = 0, ncfn = 0, evals = 0;
        CVodeGetNumSteps(cvode, &steps);
        CVodeGetNumErrTestFails(cvode, &etf);
        CVodeGetNumNonlinSolvConvFails(cvode, &ncfn);
        CVodeGetNumRhsEvals(cvode, &evals);
        internal += steps;
        errorFails += etf;
        nonlinearFails += ncfn;
        rhs += evals;
        long calls = 0, probes = 0;
        if (gmres) {
            CVSpilsGetNumLinIters(cvode, &calls);
            CVSpilsGetNumRhsEvals(cvode, &probes);
            linearIters += calls;
            jvRhs += probes;
        } else {
            CVDlsGetNumJacEvals(cvode, &calls);
            CVDlsGetNumRhsEvals(cvode, &probes);
            // CVODE counts callbacks that only copied a cached matrix.
            jac += calls - cache.reusedThisStep;
            reuses += cache.reusedThisStep;
            jacRhs += probes + cache.rhsThisStep;
            if (ncfn > 0) cache.valid = false;
        }
    }
};

int main(){

    FILE* input = fopen("input.dat", "r");
    if (!input) {
        perror("input.dat");
        return 1;
    }
    UserData data = allocateUserData(input);
    fclose(input);
    if (!data) {
        fprintf(stderr, "Check input.dat.\n");
        return 1;
    }
    data->clockStart = get_wall_time();
    const bool frozen = data->frozenChemistry != 0;
    if (frozen && data->printYdot) {
        fprintf(stderr, "printYdot calls the legacy RHS. Set printYdot=0 for frozen chemistry.\n");
        freeUserData(data);
        return 1;
    }
    printf("Chemistry mode: %s, rxn=%d, threads=%d\n",
           frozen ? "frozen" : "coupled", data->rxn, data->nThreads);
    const char* solverName = data->frozenGmres ? "gmres" : "banded";
    printf("CVODE linear solver: %s\n", solverName);
    int ier;
    long int count;
	realtype tNow,*atolvdata,*constraintsdata,finalTime,tolsfac;

  	N_Vector y,ydot,atolv,constraints;
  	y=ydot=atolv=constraints=NULL;
 	ier=allocateSolution(data->neq,data->nThreads,&y,&ydot,&atolv,&constraints);
    if (ier != 0) return 1;
	ier=setInitialCondition(&y,&ydot,data);
	if(ier==-1)return(-1);
	tNow=data->tNow;
	finalTime=data->finalTime;

	double* ydata;
	double* ydotdata;
  	ydata    = N_VGetArrayPointer_OpenMP(y);
  	ydotdata = N_VGetArrayPointer_OpenMP(ydot);
    const double deltaT = data->deltaT;
    std::vector<double> sources;

//	void *mem;mem=NULL;mem = CVodeCreate(CV_BDF, CV_NEWTON);
//    void *mem;mem=NULL;mem = CVodeCreate(CV_BDF,CV_NEWTON);
    void *memCVODE;memCVODE=NULL;memCVODE = CVodeCreate(CV_BDF,CV_NEWTON);
    if (check_flag(memCVODE, "CVodeCreate", 0)) return 1;
	// void *memCVODE;mem=NULL;mem = CVodeCreate(CV_ADAMS, CV_FUNCTIONAL);

   ier = CVodeSetUserData(memCVODE, data);
   if(check_flag(&ier, "CVodeSetUserData", 1)) return(1);

//   ier = CVodeInit(memCVODE, fun, tNow, y);
    ier = CVodeInit(memCVODE,funNew,tNow,y);
   if(check_flag(&ier, "CVodeInit", 1)) return(1);
   // Atol array

   atolvdata = N_VGetArrayPointer_OpenMP(atolv);
   for (size_t i = 1; i <=(data->nlpts+data->npts); i++) {
     atolT(i) = data->temperatureTolerance;
     for (size_t k = 1; k <=data->nsp; k++) {
		   if(k!=data->k_bath){
                		atolY(i,k) = data->massFractionTolerance;
			}
			else if(k == data->k_bath){
                		atolY(i,k) = data->bathGasTolerance;
         }
			// else if(k == data->k_e){
            //     		atolY(i,k) = data->electronTolerance;
			// }

     }
     //atolR(i) = data->radiusTolerance;
     atolP(i) = data->pressureTolerance;
	}
   //ier = CVodeSStolerances(mem, data->relativeTolerance, atolv);
   ier = CVodeSVtolerances(memCVODE, data->relativeTolerance, atolv);
   if (check_flag(&ier, "CVodeSStolerances", 1)) return(1);

    SUNMatrix A = nullptr;
    SUNLinearSolver LS = nullptr;
    FrozenJacobianCache jacCache;
    auto cleanup = [&]() {
        CVodeFree(&memCVODE);
        if (LS) SUNLinSolFree(LS);
        SUNMatDestroy(A);
        freeSolution(&y, &ydot, &atolv, &constraints);
        freeUserData(data);
    };
    if (attachLinearSolver(memCVODE, y, data, A, LS, jacCache)) {
        cleanup();
        return 1;
    }

   ier=CVodeSetStabLimDet(memCVODE, SUNTRUE);

   //constraintsdata = N_VGetArrayPointer_OpenMP(constraints);
	//if(data->setConstraints){
	//	for (size_t i = 1; i <=data->npts; i++) {
   //          		for (size_t k = 1; k <=data->nsp; k++) {
   //          		   constraintsY(i,k) = ONE;
   //          		}
	//	}
  	//	ier=IDASetConstraints(mem, constraints);
	//}

    if(data->printYdot){
        for(size_t ii = 0; ii < data->neq; ii++){
            ydotdata[ii] = 0.0;
        }

        fun(0.0, y, ydot, data);

        printf("Printing ydot.dat\n");
        FILE* ydotOutput = fopen("ydot.dat","w");
        printSpaceTimeHeader(data, ydotOutput);
        printSpaceTimeOutput(0.0, &ydot, ydotOutput, data);
        fclose(ydotOutput);
        printf("done!\n");
        cleanup();
        return(0);
    }

    if(data->printY){
        printf("Printing y.dat\n");
        FILE* yOutput = fopen("y.dat","w");
        printSpaceTimeHeader(data, yOutput);
        printSpaceTimeOutput(0.0, &y, yOutput, data);
        fclose(yOutput);
        printf("done!\n");
        cleanup();
        return(0);
    }
	
	printSpaceTimeHeader(data,data->output);
    printDropletGlobalHeader(data,data->dropletGlobalOutput);
//	printGlobalHeader(data);
	printSpaceTimeOutputNew(tNow, ydata, data->output, data);
	printSpaceTimeOutput(tNow, &y, data->gridOutput, data);
    printDropletGlobalOutput(data,data->dropletGlobalOutput,tNow);

	if(!data->dryRun){
		count=0;
        double dt = 0.0;
        FrozenStepSchedule schedule(tNow, finalTime, deltaT, data->initialShrinking);
        std::vector<double> previous;
        long totalRetries = 0;
        double chemistryWall = 0.0, globalWall = 0.0, interfaceWall = 0.0;
        long int totalSteps = 0, totalJac = 0, totalRhs = 0, totalJacRhs = 0;
        long int totalJacReuses = 0;
        long int totalLinearIters = 0, totalJvRhs = 0;
        const double loopStart = get_wall_time();
        if (!frozen && tNow < finalTime) {
            // Preserve one-step coupling but cap the last step at the comparison time.
            ier = CVodeSetStopTime(memCVODE, finalTime);
            if (check_flag(&ier, "CVodeSetStopTime", 1)) {
                cleanup();
                return 1;
            }
        }
		double xOld=0.0e0;
		double x=0.0e0;
		double dx=0.0e0;
		double dxMin=1.0e0;
		double dxRatio=dx/dxMin;
		double writeTime=tNow;
        double maxT;
		int move=0;
		int kcur=0;
		if(data->adaptiveGrid){
			dxMin=data->grid->leastMove;
			//xOld=maxCurvPosition(ydata, data->nt, data->nvar,
			//		     data->grid->x, data->npts);
			xOld=isothermPosition(ydata, data->isotherm, data->nt, 
	                		   data->nvar, data->grid->x, data->npts);
		}

      //DEBUG
      //double maxJac = SM_ELEMENT_B(A,0,0);
      //double curJac;
      //size_t maxII = 0, maxJJ = 0;

        while (tNow < finalTime && data->Rd >= (data->initialRd * 0.1)) {
            const double stepStart = get_wall_time();
            double sourceSeconds = 0.0, cvodeSeconds = 0.0, interfaceSeconds = 0.0;
            maxT = maxTemperature(ydata,data);
            printf("Max temperature in the domain : %.3f [K] \n", maxT);
            const double t1 = tNow;
            double target = finalTime;
            double maxDeltaT = 0.0;
            SolverWork work;
            bool intervalComplete = true;
            try {
                if (frozen && count == 0) checkFrozenState(data, ydata);
                getRNew(ydata, data);
                if (frozen) {
                    previous.assign(ydata, ydata + data->neq);
                    target = schedule.beginStep(t1);
                }

                for (;;) {
                    if (frozen) {
                        dt = target - t1;
                        if (!(dt > 0.0)) throw std::runtime_error("frozen outer interval too small to advance time");
                    }
                    if (frozen && data->rxn) {
                        const double begin = get_wall_time();
                        prepareFrozenSources(data, previous.data(), dt, sources);
                        sourceSeconds += get_wall_time() - begin;
                    }

                    const double beginGlobal = get_wall_time();
                    if (frozen) {
                        // A change of interval also changes the entire source table.
                        jacCache.reusedThisStep = false;
                        jacCache.rhsThisStep = 0;
                        ier = CVodeReInit(memCVODE, t1, y);
                        if (ier != CV_SUCCESS) throw std::runtime_error("CVodeReInit failed");
                        ier = CVodeSetStopTime(memCVODE, target);
                        if (ier != CV_SUCCESS) throw std::runtime_error("CVodeSetStopTime failed");
                    }
                    realtype reached = t1;
                    ier = CVode(memCVODE, target, y, &reached, frozen ? CV_NORMAL : CV_ONE_STEP);
                    cvodeSeconds += get_wall_time() - beginGlobal;
                    data->frozenSources = nullptr;
                    if ((ier != CV_SUCCESS && ier != CV_TSTOP_RETURN) || !(reached > t1)) {
                        throw std::runtime_error("CVode failed to advance");
                    }
                    work.collect(memCVODE, data->frozenGmres, jacCache);
                    if (!frozen) {
                        target = reached;
                        dt = reached - t1;
                        break;
                    }
                    if (std::abs(reached - target) >
                        16.0 * std::numeric_limits<double>::epsilon() * std::abs(target)) {
                        throw std::runtime_error("CVode did not reach the chemistry endpoint");
                    }
                    const FrozenStateCheck check = checkFrozenState(data, ydata, previous.data());
                    maxDeltaT = check.maxDeltaT;
                    if (!check.badPoint) break;

                    const size_t idx = (data->nlpts + check.badPoint - 1) * data->nvar
                                     + data->ny + check.badSpecies;
                    const double oldY = previous[idx];
                    const double chemY = data->rxn ? oldY + dt * sources[idx] : oldY;
                    const double next = schedule.retry(t1, dt);
                    const bool retry = next > t1 && next < target;
                    printf("%s step=%ld time=%.16e dt=%.9e retry=%d next_dt=%.9e "
                           "gas_point=%zu species=%s Y_old=%.9e Y_chem=%.9e Y_final=%.9e "
                           "dY_transport=%.9e max_dT_K=%.9e\n",
                           retry ? "STEP_RETRY" : "STEP_REJECT", count + 1, t1, dt,
                           schedule.retries, next - t1, check.badPoint,
                           gas->speciesName(check.badSpecies).c_str(), oldY, chemY,
                           ydata[idx], ydata[idx] - chemY, maxDeltaT);
                    fflush(stdout);
                    if (!retry) {
                        throw std::runtime_error("gas composition out of bounds at retry limit or minimum interval");
                    }

                    // Only geometry was modified by the trial RHS. Interface
                    // composition, temperature and mass are committed below.
                    std::copy(previous.begin(), previous.end(), ydata);
                    jacCache.valid = false;
                    getRNew(ydata, data);
                    target = next;
                }

                const double beginInterface = get_wall_time();
                // RHS calls can leave geometry at a Newton trial state.
                if (frozen) getRNew(ydata, data);
                updateInterfaceCell(ydata, data, dt);
                if (frozen) getRNew(ydata, data); // reflect the updated droplet mass
                interfaceSeconds = get_wall_time() - beginInterface;
                tNow = target;
                if (frozen) {
                    intervalComplete = schedule.accept(tNow);
                    totalRetries += schedule.retries;
                }
            } catch (const std::exception& e) {
                data->frozenSources = nullptr;
                fprintf(stderr, "[main] step %ld at t=%.16e toward %.16e, flag=%d: %s\n",
                        count + 1, t1, target, ier, e.what());
                cleanup();
                return 1;
            }

            printf("Interface temperature : %.3f [K] \n",data->interfaceGasCellArr[1]);
            printf("Droplet radius : %.3e [m] \n",data->interfaceGasCellArr[0]);
            const bool stopping = tNow >= finalTime || data->Rd < data->initialRd * 0.1;
            if (intervalComplete || stopping) {
                printDropletGlobalOutput(data,data->dropletGlobalOutput,tNow);
            }

            ier = CVodeGetCurrentOrder(memCVODE, &kcur);
//            isobaricAdvance(ydata,data);
//            isobaricAdvance2(ydata,data);


         //DEBUG
         //maxJac = SM_ELEMENT_B(A,0,0);
         //curJac = maxJac;
         //maxII = 0;
         //maxJJ = 0;
         //for(int JJ = 0; JJ < data->neq; JJ++){
         //   for(int II = std::max(0,JJ - (int)mu); II <= std::min((int)data->neq-1, JJ+(int)ml); II++){
         //      curJac = SM_ELEMENT_B(A,II,JJ);
         //      if(abs(curJac) > maxJac){
         //         maxJac = curJac;
         //         maxII = II;
         //         maxJJ = JJ;
         //      }
         //   }
         //}
         //printf("maxJac=%0.15e, II=%d, JJ=%d\n",maxJac,maxII,maxJJ);

         //DEBUG
         //if(dt < 1e-11 && tNow > 1e-9){
         //   FILE* jacFile = fopen("jac.dat","w");
         //   SUNBandMatrix_Print(A,jacFile);
         //   fclose(jacFile);
         //   return(-1);
         //}




			//if(data->adaptiveGrid==1 && data->moveGrid==1){
			//	//x=maxCurvPosition(ydata, data->nt, data->nvar,
			//	//		  data->grid->x, data->npts);

			//	x=isothermPosition(ydata, data->isotherm, data->nt, 
	      //          			   data->nvar, data->grid->x, data->npts);

			//	//x=maxGradPosition(ydata, data->nt, data->nvar,
			//	//		  data->grid->x, data->npts);
			//	dx=x-xOld;

			//	if(dx*dxMin>0.0e0){
			//		move=1;
			//	}else{
			//		move=-1;
			//	}

			//	//if(fabs(dx)>=dxMin && x+(double)(move)*0.5e0*dxMin<=1.0e0){
			//	dxRatio=fabs(dx/dxMin);
			//	if(dxRatio>=1.0e0 && dxRatio<=2.0e0){
			//		printf("Regridding!\n");

			//		data->regrid=1;
			//		//printSpaceTimeOutput(tNow, &y, data->gridOutput, data);

			//		ier=reGrid(data->grid, x+(double)(move)*0.5e0*dxMin);
			//		if(ier==-1){
			//			freeAtLast(mem,&y,&ydot,&atolv,&constraints,data);
			//			return(-1);
			//		}

			//		updateSolution(ydata, ydotdata, data->nvar,
			//		               data->grid->xOld,data->grid->x,data->npts);
			//		storeGrid(data->grid->x,data->grid->xOld,data->npts);
			//		xOld=x;

			//		printf("Regrid Complete! Restarting Problem at %15.6e s\n",tNow);
			//		ier = IDAReInit(mem, tNow, y, ydot);
  			//		if(check_flag(&ier, "IDAReInit", 1)){
			//			freeAtLast(mem,&y,&ydot,&atolv,&constraints,data);
		   //    				return(-1);
			//		}
			//		ier = IDASetInitStep(mem,1e-01*dt);
			//		printf("Reinitialized! Calculating Initial Conditions:\n");
			//		printf("Cross your fingers...\n");
  			//		ier = IDACalcIC(mem, IDA_YA_YDP_INIT, tNow+1e-01*dt);
  			//		if(check_flag(&ier, "IDACalcIC", 1)){
  			//			ier = IDACalcIC(mem, IDA_YA_YDP_INIT, tNow+1e+01*dt);
			//		}
			//		//Every once in a while, for reasons
			//		//that befuddle this mathematically
			//		//lesser author, IDACalcIC fails. Here,
			//		//I desperately try to make it converge
			//		//again by sampling increasingly larger
			//		//time-steps:
			//		for (int i = 0; i < 10; i++) {
  			//			ier = IDACalcIC(mem, IDA_YA_YDP_INIT, tNow+(1e-01+pow(10,i)*dt));
			//			if(ier==0){
			//				break;
			//			}
			//		}
			//		//Failure :( Back to the drawing board:
  			//		if(check_flag(&ier, "IDACalcIC", 1)){
			//			freeAtLast(mem,&y,&ydot,&id,&atolv,&constraints,data);
		   //    				return(-1);
			//		}
			//		printf("Initial (Consistent) Conditions Calculated!\n");
			//		printf("------------------------------------------\n\n");
			//		//if(data->writeEveryRegrid){

			//	}
			//}

            const bool saveNow = intervalComplete && (frozen ? schedule.completed : count) % data->nSaves == 0;
            if ((saveNow && !data->writeEveryRegrid) || stopping) {
                printSpaceTimeOutputNew(tNow,ydata,data->output,data);
//				printSpaceTimeOutput(tNow, &y, data->output, data);
				//if(data->writeRates){
				//	printSpaceTimeRates(tNow, ydot, data);
				//}
			}

			/*Print global variables only if time-step is of high order!*/
			if(data->nTimeSteps==0){
				data->flamePosition[0]=0.0e0;
				data->flamePosition[1]=0.0e0;
				data->flameTime[0]=tNow;
				data->flameTime[1]=tNow;
			}
//			if(kcur>=2 ){
//			      printGlobalVariables(tNow,&y,&ydot,data);
//			}

//			if(tNow>writeTime){
//				writeTime+=data->writeDeltaT;
//				printSpaceTimeOutput(tNow, &y, data->output, data);
//				FILE* fp;
//				fp=fopen("restart.bin","w");
//				writeRestart(tNow, &y, fp, data);
//				fclose(fp);
//			}

            // Coupled counters are already cumulative.
            totalSteps = frozen ? totalSteps + work.internal : work.internal;
            totalJac = frozen ? totalJac + work.jac : work.jac;
            totalRhs = frozen ? totalRhs + work.rhs : work.rhs;
            totalJacRhs = frozen ? totalJacRhs + work.jacRhs : work.jacRhs;
            totalJacReuses += work.reuses;
            totalLinearIters += work.linearIters;
            totalJvRhs += work.jvRhs;
            printf("etf = %ld ,"
                   "nlsf= %ld ,"
                   "J=%ld ,"
                   "R=%ld ,"
                   "o=%d ,",work.errorFails, work.nonlinearFails, work.jac, work.rhs, kcur);
            printf("Time=%15.6e s,",tNow);
            printf("dt=%15.6e s,",dt);
            printf("frac: %15.6e\n",dxRatio);

			count++;
			data->nTimeSteps=count;

            chemistryWall += sourceSeconds;
            globalWall += cvodeSeconds;
            interfaceWall += interfaceSeconds;
            if (frozen) {
                const double now = get_wall_time();
                printf("STEP_TIMING step=%ld time=%.16e dt=%.9e "
                       "frozen_source_s=%.9e cvode_s=%.9e interface_s=%.9e step_wall_s=%.9e "
                       "jac_builds=%ld jac_reuses=%ld jac_rhs=%ld linear_iters=%ld jv_rhs=%ld "
                       "nominal=%ld retries=%d max_dT_K=%.9e\n",
                       count, tNow, dt, sourceSeconds, cvodeSeconds, interfaceSeconds, now - stepStart,
                       work.jac, work.reuses, work.jacRhs, work.linearIters, work.jvRhs,
                       schedule.completed, schedule.retries, maxDeltaT);
                printf("CUMULATIVE_TIMING step=%ld "
                       "frozen_source_s=%.9e cvode_s=%.9e interface_s=%.9e loop_wall_s=%.9e\n",
                       count, chemistryWall, globalWall, interfaceWall, now - loopStart);
            }

			printf("\nElapsed Wall Clock Time: %15.6e s\n",get_wall_time()-data->clockStart);
     		printf("Elapsed CPU Time:        %15.6e s\n",get_cpu_time());
			printf("---------------------------------------------------------\n\n\n");
            fflush(stdout);
		}
        printf("RUN_SUMMARY mode=%s rxn=%d time=%.16e outer=%ld internal=%ld "
               "jac=%ld rhs=%ld jac_rhs=%ld chemistry_s=%.9e global_s=%.9e "
               "interface_s=%.9e loop_s=%.9e jac_reuses=%ld linear_solver=%s linear_iters=%ld jv_rhs=%ld "
               "nominal=%ld retries=%ld\n",
               frozen ? "frozen" : "coupled", data->rxn, tNow, count, totalSteps,
               totalJac, totalRhs, totalJacRhs, chemistryWall, globalWall, interfaceWall,
               get_wall_time() - loopStart, totalJacReuses, solverName, totalLinearIters, totalJvRhs,
               frozen ? schedule.completed : count, totalRetries);
	}



	cleanup();

	return(0);
}

static int check_flag(void *flagvalue, const char *funcname, int opt)
{
  int *errflag;

  /* Check if SUNDIALS function returned NULL pointer - no memory allocated */
  if (opt == 0 && flagvalue == NULL) {
    fprintf(stderr, 
            "\nSUNDIALS_ERROR: %s() failed - returned NULL pointer\n\n",
	    funcname);
    return(1);
  }

  /* Check if flag < 0 */
  else if (opt == 1) {
    errflag = (int *) flagvalue;
    if (*errflag < 0) {
      fprintf(stderr,
              "\nSUNDIALS_ERROR: %s() failed with flag = %d\n\n",
	      funcname, *errflag);
      return(1); 
    }
  }

  /* Check if function returned NULL pointer - no memory allocated */
  else if (opt == 2 && flagvalue == NULL) {
    fprintf(stderr,
            "\nMEMORY_ERROR: %s() failed - returned NULL pointer\n\n",
	    funcname);
    return(1);
  }

  return(0);
}

N_Vector make_vec(size_t n){return N_VNew_Serial(static_cast<long>(n));}
