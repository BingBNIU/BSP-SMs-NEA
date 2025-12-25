#include "./NrNSDE_random_V10_parameter/BSP/ACC_Math_Kernel/ACC_Math_Kernel.h""
#include "./NrNSDE_random_V10_parameter/BSP/ClusterTree_Kernel/ClusterTree_Kernel.h"
#include "./NrNSDE_random_V10_parameter/BSP/GeneticAlgorithm_Kernel/GeneticAlgorithm_Kernel.h"
#include "./NrNSDE_random_V10_parameter/BSP/NonRevisitingGA_Kernel/NonRevisitingGA_Kernel.h"
#include "./NrNSDE_random_V10_parameter/BSP/NonRevisitingScheme_Kernel/NonRevisitingScheme_Kernel.h"
#include "./NrNSDE_random_V10_parameter/BSP/Optimization_TestFunction_Kernel/Optimization_TestFunction_Kernel.h"
#include "./NrNSDE_random_V10_parameter/header.h"
#include "./NrNSDE_random_V10_parameter/BSP/VisitStrategy_Kernel/VisitStrategy.h"
//#include <math.h>
using namespace std;

void getLu(vector<double>& LOWER, vector<double>& UPPER, double* UBound, double* LBound, int dim, 
    individual_fitness seed)
{
    LOWER.assign(dim, 0);
    UPPER.assign(dim, 0);
    for (int i = 0; i < dim; i++)
    {
        LOWER[i] = max(LBound[i], (seed.in[i] - 0.002 * (UBound[i] - LBound[i])));
        UPPER[i] = min(UBound[i], (seed.in[i] + 0.002 * (UBound[i] - LBound[i])));
    }
}

void localSearch(std::vector<individual_fitness> &seeds, double* UBound, double* LBound, int dim, 
    int axis_range,boost::mt19937& generator, NonRevisiting_GA* cur_GA,int MAX,int FES, CEC2013* pFunc)
{
    boost::uniform_real<> uniform_real_generate_x(0, 1);
    boost::variate_generator< boost::mt19937&, boost::uniform_real<> > random_real_num_x(generator, uniform_real_generate_x);
    individual_fitness trial;
    double* t = new double[dim];
    RBFNetwork* rb;
    int fes = (MAX - FES) /  seeds.size();
    for (int i = 0; i < seeds.size(); i++)
    {
        vector<double> LOWER;
        vector<double>  UPPER;
        double* axis_data = new double[dim];
        double* original_data = new double[dim];
        getLu(LOWER, UPPER, UBound,LBound,dim,seeds[i]);
        printf("--------[LB,UB]-------\n");
        for (auto element : LOWER) {
            std::cout << element << endl;
        }
        for (auto element : UPPER) {
            std::cout << element << endl;
        }
        printf("--------[LB,UB] end-------\n");
        /*
        for (int d = 0; d < dim; d++)
        {
            trial.in[d] = random_real_num_x()* (UPPER[d] - LOWER[d]);
        }*/
        for (int k = 0; k < dim; k++)
        {
            axis_data[k] = (int)((double)(seeds[i].in[k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
        }
        rb = FindRB2(axis_data, dim, &(*cur_GA).NRS_Info);
        DE* de = new DE(100,20,dim, 100, 0.2, 0.5, LOWER, UPPER, rb);//alpha = 100,CR = 0.2,F = 0.5
        trial.in = de->getBest(generator, dim);//cout <<rb->predictValue( d) << endl;
        for (int k = 0; k < dim; k++)
        {
            t[k ] = trial.in[k];
        }
        trial.fit = Fitness(t, FES,pFunc);//计算原函数对应值
        if (trial.fit > seeds[i].fit)
        {
            seeds[i].in.assign(trial.in.begin(), trial.in.end());
            seeds[i].fit = trial.fit;
        }

    }
}

void setPr(std::vector<individual_fitness>& seeds, vector<double>&Pr)
{
    double Fmax = seeds[0].fit, Fmin = seeds[0].fit;
    double alpha = 0.00000001;
    bool flag1 = false;
    
    double p;

    for (int i = 0; i < seeds.size(); i++)
    {
        if (seeds[i].fit > Fmax)
            Fmax = seeds[i].fit;
        else if (seeds[i].fit < Fmin)
            Fmin = seeds[i].fit;
    }
    if (Fmin <= 0)
    {
        Fmax = Fmax + fabs(Fmin) + alpha;
        flag1 = true;
    }
    for (int i = 0; i < seeds.size(); i++)
    {
        if (flag1)
            p = (seeds[i].fit + fabs(Fmin) + alpha) / Fmax;
        else
            p = seeds[i].fit / Fmax;
        Pr.push_back(p);
    }
}

double gaussrand(double mean, double stddev)
{
    static double V1, V2, S;
    static int phase = 0;
    double X;

    if (phase == 0) {
        do {
            double U1 = (double)rand() / RAND_MAX;
            double U2 = (double)rand() / RAND_MAX;

            V1 = 2 * U1 - 1;
            V2 = 2 * U2 - 1;
            S = V1 * V1 + V2 * V2;
        } while (S >= 1 || S == 0);

        X = V1 * sqrt(-2 * log(S) / S);
    }
    else
        X = V2 * sqrt(-2 * log(S) / S);

    phase = 1 - phase;

    X = X * stddev + mean;
    return X;
}

void accuracyInprovement(std::vector<individual_fitness>& seeds, boost::mt19937& generator,int dim,int &Fes, CEC2013* pFunc,int MAX_FES)
{
    boost::uniform_real<> uniform_real_generate_x(0.90, 0.95);
    boost::variate_generator< boost::mt19937&, boost::uniform_real<> > random_real_num_x(generator, uniform_real_generate_x);

    int iter_num = 4;
    double alpha = 1.0E-1;
    //double alpha = 1.2;
    double Threshold = 0.90; int numLS = 0;
    double r;
    double* individual_trial = new double[dim];
    vector<double> Pr;
    setPr(seeds, Pr);
    int i = 0;
    
    while (i < seeds.size())
    {
        if (Pr[i] < Threshold)
        {
            numLS = i + 1; break;
        }
        i++;
    }
    if (numLS == 0)numLS = seeds.size();
    int N_T = (MAX_FES - Fes)/numLS;
    int N = N_T * 0.25;
    for (int iter = 0; iter < iter_num; iter++)
    {
        alpha = alpha * 0.1; 
        if(iter==iter_num - 1)
            N = N_T - (iter_num - 1)*N;
        for (i = 0; i < numLS; i++)
        {
            r = random_real_num_x();
            if (r < Pr[i])
            {
                for (int j = 0; j < N; j++)
                {
                    //CR = randn(uCR, 0.1);
                    for (int d = 0; d < dim; d++)
                    {
                        individual_trial[d] = gaussrand(seeds[i].in[d], alpha);
                    }
                    double tFitness = Fitness(individual_trial, Fes, pFunc);
                    if (tFitness > seeds[i].fit)
                    {
                        for (int d = 0; d < dim; d++)
                        {
                            seeds[i].in[d] = individual_trial[d];
                        }
                        seeds[i].fit = tFitness;
                    }

                }
            }
        }
    }
}

void C_MMD_N(double rs,
    vector<individual_fitness>& DB, 
    vector<bool>& canLS, 
    int DB_size, int dim)
{
   
    vector<individual_fitness> S;

    for (int i = 0; i < DB_size; i++)
    {
        bool found = false;
        int j = 0;
        while (j < S.size())
        {
            double dis = Distance(S[j].in, DB[i].in, dim);
            if (dis < rs)
            {
                found = true;
                break;
            }
            j++;
        }
        if (!found)
        {
            S.push_back(DB[i]);
            canLS[i] = true;
           // S_results.push_back(results[i]);
        }
    }

}


void accuracyInprovement_V2(Species_Info* speciesInfo,
    vector<Selection_Strategy>& Leaf_Vector,
    NonRevisiting_GA* cur_GA,
    int axis_range,
    vector<bool>& changed,
    double* UBound, double* LBound,
    int& lsc, std::vector<individual_fitness>& convergence,
    double** population,  double* results,
    std::vector<std::vector<double> >& archive, std::vector<double>& fitnessArchive,
    std::vector<individual_fitness>& seeds, std::vector<int>& seeds_index,
    boost::mt19937& generator, int dim, int& Fes, CEC2013* pFunc, int MAX_FES)
{
    double alpha; int N = 10;
    double* individual_trial = new double[dim];
    double* h = new double[dim];
    vector<bool>canLS;
    canLS.assign(seeds.size(), false);

   // std::vector<individual_fitness> S;
    //S.assign(seeds.begin(), seeds.end());

    C_MMD_N(pFunc->get_rho(),seeds, canLS, seeds.size(), dim);

    vector<double> Pr;

    setPr(seeds, Pr);
    double max_fit = seeds[0].fit;
    for (int i = 0; i < seeds.size(); i++)
    {
        if (max_fit < seeds[i].fit)
            max_fit = seeds[i].fit;
    }
   for (int i = 0; i < convergence.size(); i++)
   {
        if (max_fit < convergence[i].fit)
            max_fit = convergence[i].fit;
   }

   int found = 0;

    for (int i = 0; i < seeds.size(); i++)
    {
        if (fabs(max_fit - seeds[i].fit) <= 0.001 
            && fabs(max_fit - seeds[i].fit) > 0.000009
            && canLS[i])
        {
            found++;
          
            for (int j = 0; j < N; j++)
            {
                for (int d = 0; d < dim; d++)
                {
                    //alpha = (1.0E-4) * (UBound[d] - LBound[d]);
                    alpha = (1.0E-4);
                    individual_trial[d] = gaussrand(seeds[i].in[d], alpha);
                }
                double tFitness = Fitness(individual_trial, Fes, pFunc);
                lsc++;
                if (tFitness > seeds[i].fit)
                {
                    for (int d = 0; d < dim; d++)
                    {
                        seeds[i].in[d] = individual_trial[d];
                    }
                    seeds[i].fit = tFitness;

                    for (int d = 0; d < dim; d++)
                    {
                        population[seeds_index[i]][d] = seeds[i].in[d];
                    }
                    results[seeds_index[i]] = seeds[i].fit;

                    changed[i] = true;
                }
            }
        }

        else if (fabs(max_fit - seeds[i].fit) <= 0.01
            && fabs(max_fit - seeds[i].fit) > 0.000009
            && canLS[i])
        {
            found++;

            for (int j = 0; j < N; j++)
            {
                for (int d = 0; d < dim; d++)
                {
                    //alpha = (1.0E-4) * (UBound[d] - LBound[d]);
                    alpha = (1.0E-3);
                    individual_trial[d] = gaussrand(seeds[i].in[d], alpha);
                }
                double tFitness = Fitness(individual_trial, Fes, pFunc);
                lsc++;
                if (tFitness > seeds[i].fit)
                {
                    for (int d = 0; d < dim; d++)
                    {
                        seeds[i].in[d] = individual_trial[d];
                    }
                    seeds[i].fit = tFitness;

                    for (int d = 0; d < dim; d++)
                    {
                        population[seeds_index[i]][d] = seeds[i].in[d];
                    }
                    results[seeds_index[i]] = seeds[i].fit;

                    changed[i] = true;
                }

               

            }
        }

       
    }

    if (found == 0)
    {
        for (int j = 0; j < N; j++)
        {
            for (int d = 0; d < dim; d++)
            {
                //alpha = (1.0E-4) * (UBound[d] - LBound[d]);
                alpha = (1.0E-4);
                individual_trial[d] = gaussrand(seeds[0].in[d], alpha);
            }
            double tFitness = Fitness(individual_trial, Fes, pFunc);
            lsc++;
            if (tFitness > seeds[0].fit)
            {
                for (int d = 0; d < dim; d++)
                {
                    seeds[0].in[d] = individual_trial[d];
                }
                seeds[0].fit = tFitness;

                for (int d = 0; d < dim; d++)
                {
                    population[seeds_index[0]][d] = seeds[0].in[d];
                }
                results[seeds_index[0]] = seeds[0].fit;

                changed[0] = true;
            }

        }
    }
    
}
void getLu(individual_fitness seed,double* UBound, double* LBound, vector<double>& LOWER, vector<double>& UPPER, int dim,
    RBFNetwork* rbfn)
{
    LOWER.assign(dim, 0);
    UPPER.assign(dim, 0);
    for (int i = 0; i < dim; i++)
    {
       LOWER[i] = max(LBound[i], (seed.in[i] - 0.05 * (UBound[i] - LBound[i])));
       UPPER[i] = min(UBound[i], (seed.in[i] + 0.05 * (UBound[i] - LBound[i])));

    }
}


void accuracyInprovement_V3(Species_Info* speciesInfo,
    vector<Selection_Strategy>& Leaf_Vector,
    vector<bool>&changed,
    NonRevisiting_GA* cur_GA,
    int axis_range,double* UBound, double* LBound,
    int& lsc, std::vector<individual_fitness>& convergence,
    double** population, double* results,
    std::vector<std::vector<double> >& archive, std::vector<double>& fitnessArchive,
    std::vector<individual_fitness>& seeds, std::vector<int>& seeds_index,
    boost::mt19937& generator, int dim, int& Fes, CEC2013* pFunc, int MAX_FES)
{
    int N = 5;
    double alpha;

    double* individual_trial = new double[dim];
    vector<bool>canLS;
    canLS.assign(seeds.size(), false);

    C_MMD_N(pFunc->get_rho(),seeds, canLS, seeds.size(), dim);

    vector<double> Pr;

    setPr(seeds, Pr);
    double max_fit = seeds[0].fit;
    for (int i = 0; i < seeds.size(); i++)
    {
        if (max_fit < seeds[i].fit)
            max_fit = seeds[i].fit;
    }
    for (int i = 0; i < convergence.size(); i++)
    {
        if (max_fit < convergence[i].fit)
            max_fit = convergence[i].fit;
    }

    vector<double> LOWER; vector<double> UPPER;
    LOWER.assign(dim, 0); UPPER.assign(dim, 0);
    double* axis_data = new double[dim];
    double* h = new double[dim];
    RBFNetwork* rb;

    int found = 0;
    for (int i = 0; i < seeds.size(); i++)
    {
        for (int k = 0; k < dim; k++)
        {
            axis_data[k] = (int)((double)(seeds[i].in[k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
        }
        rb = FindRB2(axis_data, dim, &(*cur_GA).NRS_Info);
        if (rb == NULL)
            cout << "error" << endl;

        for (int kk = 0; kk < N; kk++)
        {
            if (fabs(max_fit - seeds[i].fit) <= 0.001
                && fabs(max_fit - seeds[i].fit) > 0.000009
               
                && canLS[i])
            {     

                found++;
                for (int d = 0; d < dim; d++)
                {
                   // alpha = (1.0E-4) * (UBound[d] - LBound[d]);
                    alpha = (1.0E-4);
                    individual_trial[d] = gaussrand(seeds[i].in[d], alpha);
                }
                double tFitness = Fitness(individual_trial, Fes, pFunc);
                lsc++;
                if (tFitness > seeds[i].fit)
                {
                    for (int d = 0; d < dim; d++)
                    {
                        seeds[i].in[d] = individual_trial[d];
                    }
                    seeds[i].fit = tFitness;

                    for (int d = 0; d < dim; d++)
                    {
                        population[seeds_index[i]][d] = seeds[i].in[d];
                    }
                    results[seeds_index[i]] = seeds[i].fit;

                    changed[i] = true;
                }
            }

            if (fabs(max_fit - seeds[i].fit) <= 0.01
                && fabs(max_fit - seeds[i].fit) > 0.000009

                && canLS[i])
            {
                found++;
                for (int d = 0; d < dim; d++)
                {
                    // alpha = (1.0E-4) * (UBound[d] - LBound[d]);
                    alpha = (1.0E-3);
                    individual_trial[d] = gaussrand(seeds[i].in[d], alpha);
                }
                double tFitness = Fitness(individual_trial, Fes, pFunc);
                lsc++;
                if (tFitness > seeds[i].fit)
                {
                    for (int d = 0; d < dim; d++)
                    {
                        seeds[i].in[d] = individual_trial[d];
                    }
                    seeds[i].fit = tFitness;

                    for (int d = 0; d < dim; d++)
                    {
                        population[seeds_index[i]][d] = seeds[i].in[d];
                    }
                    results[seeds_index[i]] = seeds[i].fit;

                    changed[i] = true;
                }
            }
 
        }
    }

    if (found == 0)
    {
        for (int j = 0; j < N; j++)
        {
            getLu(seeds[0], UBound, LBound, LOWER, UPPER, dim, rb);

            DE* de = new DE(100, 50, dim, 100, 0.1, 0.9, LOWER, UPPER, rb);//alpha = 100,CR = 0.2,F = 0.5
            datapoint OS = de->getBest(generator, dim);//cout <<rb->predictValue( d) << endl;
            for (int d = 0; d < dim; d++)
            {
                individual_trial[d] = OS[d];
            }
            double tFit = Fitness(individual_trial, Fes, pFunc);
            lsc++;
            if (tFit > seeds[0].fit)
            {
                for (int d = 0; d < dim; d++)
                {
                    seeds[0].in[d] = individual_trial[d];
                }
                seeds[0].fit = tFit;

                for (int d = 0; d < dim; d++)
                {
                    population[seeds_index[0]][d] = seeds[0].in[d];
                }
                results[seeds_index[0]] = seeds[0].fit;

                changed[0] = true;
            }

            else
            {
                NewType nType;
                vector<NewType> sortVec;
                int species_begin_index = speciesInfo[0].beginIndex;
                int species_length = speciesInfo[0].length;
                for (int mm = species_begin_index; mm < (species_begin_index + species_length); mm++)
                {
                    nType.data = results[mm];
                    nType.id = mm;
                    sortVec.push_back(nType);
                }
                sort(sortVec.begin(), sortVec.end(), Compare_NewType_Des);//降序排列
                int mm = species_begin_index;
                while (mm < (species_begin_index + species_length))
                {
                    if (tFit > results[mm])
                    {
                        for (int d = 0; d < dim; d++)
                        {
                            population[mm][d] = individual_trial[d];
                        }
                        results[mm] = tFit;

                        break;
                    }
                    mm++;
                }
            }
            for (int k = 0; k < dim; k++)
            {
                h[k] = (int)((double)(individual_trial[k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
            }
            bool ifRFE = true;
            VisitStrateg_Record_V4(ifRFE, generator, individual_trial,
                h, tFit,
                cur_GA, &(*cur_GA).NRS_Info.Solution_Tree.Current_ID, (*cur_GA).NRS_Info.Solution_Tree.cur_Interval, Leaf_Vector);

        }
    }

       
   

}

void improveDiversity(Species_Info* speciesInfo,
    vector<Selection_Strategy>& Leaf_Vector, int& Fes, CEC2013* pFunc,
    NonRevisiting_GA* cur_GA, double* UBound, double* LBound, int axis_range,
    boost::mt19937& generator, double** population, double* population_result, int dim,int population_size, int m)
{
    int group_num = population_size / m;
    Species_Info2* species_info = new Species_Info2[group_num];
    double Dist_inner_cluster = 0.01;

    vector<double>part, help; double p;
    vector<vector<double>>dimension;
    help.assign(m-1, 0);
    vector<double> LB_re; vector<double> UB_re;
    double* axis_data = new double[dim];
    RBFNetwork* rb;
    

   
    int pos = 0;
    for (int s = 0; s < group_num; s++)
    {
        
        species_info[s].beginIndex = pos;
        species_info[s].length = m;
        species_info[s].center_pos = new double[dim];
        species_info[s].overlap_index = -1;
        species_info[s].isReInitialize = speciesInfo[s].isUnchange;
        memset(species_info[s].center_pos, 0, sizeof(double) * dim);
        if (pos + m + m > population_size)
        {
            species_info[s].length = population_size - pos;
        }
       
        for (int i = pos; i < pos + species_info[s].length; i++)
        {
            for (int j = 0; j < dim; j++)
            {
                species_info[s].center_pos[j] += population[i][j];
            }
        }
       
        for (int j = 0; j < dim; j++)
        {
            species_info[s].center_pos[j] /= species_info[s].length;
        }
        pos += species_info[s].length;

       
        boost::uniform_int<> uniform_int_generate_r(species_info[s].beginIndex, pos - 1);
        boost::variate_generator< boost::mt19937&, boost::uniform_int<> > int_num(generator, uniform_int_generate_r);

        int randIndex = int_num();
        double dist = Distance(species_info[s].center_pos, population[randIndex], dim);

        if (dist < Dist_inner_cluster)//此种群收敛了
        {
            species_info[s].isConvergence = true;
            species_info[s].isReInitialize = true;
        }
    
    }

    boost::uniform_real<> uniform_real_generate_x(0,1);
    boost::variate_generator< boost::mt19937&, boost::uniform_real<> > random_real_num_x(generator, uniform_real_generate_x);
    //reinitialize
    for (int s = 0; s < group_num; s++)
    {
        if (species_info[s].isReInitialize != true)
            continue;

        LB_re.clear(); UB_re.clear(); part.clear(); dimension.clear();
        pos = species_info[s].beginIndex+1;// seed不更新

        double* trial = new double[dim];

        for (int k = 0; k < dim; k++)
        {
            axis_data[k] = (int)((double)(population[pos-1][k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
        }
        rb = FindRB(population[pos-1], axis_data, dim, &(*cur_GA).NRS_Info);

        for (int k = 0; k < dim; k++)
        {
            double lo = max(LBound[k], (rb->LB[k] - 0.025 * (UBound[k] - LBound[k])));
            double up = min(UBound[k], (rb->UB[k] + 0.025 * (UBound[k] - LBound[k])));
            LB_re.push_back(lo);
            UB_re.push_back(up);
        }

       // LB_re.assign(rb->LB.begin(), rb->LB.end());
       // UB_re.assign(rb->UB.begin(), rb->UB.end());
        int re_num = m - 1;
      //  for (int i = pos+1; i < pos + species_info[s].length; i++)
        //对需要reinitialization的niche中的每个个体都要reintialization          
        for (int k = 0;  k< dim; k++)
        {
            p = (UB_re[k] - LB_re[k]) / re_num;
            part.push_back(p);
        }
        for (int k = 0; k < dim; k++)
        {
            for (int n = 0; n < re_num; n++)
            {                   
                help[n] = random_real_num_x()* part[k] + LB_re[k] + part[k] * n;
            }
            random_shuffle(help.begin(), help.end());
            dimension.push_back(help);
        }
        for (int k = 0; k < dim; k++)
        {
            for (int n = 0; n < re_num; ++n)
            {
                population[pos+n][k] = dimension[k][n];
            }

        }
        for (int n = 0; n < re_num; ++n)
        {
            population_result[pos+n] = Fitness(population[pos + n], Fes, pFunc);

            for (int k = 0; k < dim; k++)
            {
                axis_data[k] = (int)((double)(population[pos+n][k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
            }
            bool ifRFE = true;
            VisitStrateg_Record_V4(ifRFE, generator, population[pos+n],
                axis_data, population_result[pos+n], 
                cur_GA, &(*cur_GA).NRS_Info.Solution_Tree.Current_ID, (*cur_GA).NRS_Info.Solution_Tree.cur_Interval, Leaf_Vector);

        }

        cout << "re-species  " << s<<endl;
        for (int print = 0; print < dim; print++)
        {
            cout << population[pos-1][print] << "    ";
        }
        cout << population_result[pos - 1] << endl;
        for (int n = 0; n < re_num; ++n)
        {
            for (int print = 0; print < dim; print++)
            {
                cout << population[pos + n][print] << "    ";
            }
            cout << population_result[pos + n] << endl;
        }

       // cout << "0" << endl;
           
    }
}

void improveDiversity_V2(
    Species_Info* speciesInfo,
    vector<Selection_Strategy>& Leaf_Vector, int& Fes, CEC2013* pFunc,
    NonRevisiting_GA* cur_GA, double* UBound, double* LBound, int axis_range,
    boost::mt19937& generator, double** population, double* population_result, int dim, int population_size, int m)
{
    int group_num = population_size / m;
    Species_Info2* species_info = new Species_Info2[group_num];
    double Dist_inner_cluster = 0.000001;

    vector<double>part, help; double p;
    vector<vector<double>>dimension;
    help.assign(m - 1, 0);
    vector<double> LB_re; vector<double> UB_re;
    double* axis_data = new double[dim];
    RBFNetwork* rb;


    //种群初始化并检查各个种群有没有收敛
    int pos = 0;
    for (int s = 0; s < group_num; s++)
    {
        species_info[s].beginIndex = pos;
        species_info[s].length = m;
        species_info[s].center_pos = new double[dim];
        species_info[s].overlap_index = -1;
        //species_info[s].isReInitialize = speciesInfo[s].isUnchange;
        species_info[s].isReInitialize = false;
        memset(species_info[s].center_pos, 0, sizeof(double) * dim);
        if (pos + m + m > population_size)
        {
            species_info[s].length = population_size - pos;
        }
        //1.把此物种中所有个体的各个维度加起来为了之后算center   2. 找到最优秀的那个个体，记录下它的index
        for (int i = pos; i < pos + species_info[s].length; i++)
        {
            for (int j = 0; j < dim; j++)
            {
                species_info[s].center_pos[j] += population[i][j];
            }
        }
        //center_pos中存放的是所有物种的平均值
        for (int j = 0; j < dim; j++)
        {
            species_info[s].center_pos[j] /= species_info[s].length;
        }
        pos += species_info[s].length;

        //看这个物种有没有收敛
        boost::uniform_int<> uniform_int_generate_r(species_info[s].beginIndex, pos - 1);
        boost::variate_generator< boost::mt19937&, boost::uniform_int<> > int_num(generator, uniform_int_generate_r);

        int randIndex = int_num();
        double dist = Distance(species_info[s].center_pos, population[randIndex], dim);

        if (dist < Dist_inner_cluster)//此种群收敛了
        {
            species_info[s].isConvergence = true;
            species_info[s].isReInitialize = true;
        }
        else//没有收敛
        {
    //        species_info[s].isConvergence = false;
    //        species_info[s].isReInitialize = false;
        }
    }
    /*
    double min = UBound[0] - LBound[0];
    for (int k = 0; k < dim; k++)
    {
        double temp = UBound[k] - LBound[k];
        if (min > temp)
            min = temp;
    }*/

    boost::uniform_real<> uniform_real_generate_x(0, 1);
    boost::variate_generator< boost::mt19937&, boost::uniform_real<> > random_real_num_x(generator, uniform_real_generate_x);
    double min = 0;
    double alpha = 0;
    
    //reinitialize
    for (int s = 0; s < group_num; s++)
    {
        if (species_info[s].isReInitialize != true)
            continue;

        LB_re.clear(); UB_re.clear(); part.clear(); dimension.clear();
        pos = species_info[s].beginIndex + 1;// seed不更新

        for (int k = 0; k < dim; k++)
        {
            axis_data[k] = (int)((double)(population[pos - 1][k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
        }
        rb = FindRB(population[pos - 1], axis_data, dim, &(*cur_GA).NRS_Info);
        LB_re.assign(rb->LB.begin(), rb->LB.end());
        UB_re.assign(rb->UB.begin(), rb->UB.end());

        double* trial = new double[dim];
        int re_num = m - 1;
        for (int i = 0; i < re_num; i++)
        {
            for (int d = 0; d < dim; d++)
            {
                min = UBound[d] - LBound[d];
                double alpha = 0.01 * min;
                population[pos+i][d] = gaussrand(population[pos - 1][d], alpha);
            }
            for (int d = 0; d < dim; d++)
            {
                if (population[pos + i][d] < LB_re[d] || population[pos + i][d] > UB_re[d])
                    population[pos + i][d] = random_real_num_x() * (UB_re[d] - LB_re[d]) + LB_re[d];
            }
        }

        for (int n = 0; n < re_num; ++n)
        {
            population_result[pos + n] = Fitness(population[pos + n], Fes, pFunc);

            for (int k = 0; k < dim; k++)
            {
                axis_data[k] = (int)((double)(population[pos + n][k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
            }
            bool ifRFE = true;
            VisitStrateg_Record_V4(ifRFE, generator, population[pos + n],
                axis_data, population_result[pos + n], 
                cur_GA, &(*cur_GA).NRS_Info.Solution_Tree.Current_ID, (*cur_GA).NRS_Info.Solution_Tree.cur_Interval, Leaf_Vector);

        }

        cout << "re-species  " << s << endl;
        for (int print = 0; print < dim; print++)
        {
            cout << population[pos - 1][print] << "    ";
        }
        cout << population_result[pos - 1] << endl;
        for (int n = 0; n < re_num; ++n)
        {
            for (int print = 0; print < dim; print++)
            {
                cout << population[pos + n][print] << "    ";
            }
            cout << population_result[pos + n] << endl;
        }

         cout << "0" << endl;

    }
}
