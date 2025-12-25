#include "./NrNSDE_random_V10_parameter/BSP/ACC_Math_Kernel/ACC_Math_Kernel.h""
#include "./NrNSDE_random_V10_parameter/BSP/ClusterTree_Kernel/ClusterTree_Kernel.h"
#include "./NrNSDE_random_V10_parameter/BSP/GeneticAlgorithm_Kernel/GeneticAlgorithm_Kernel.h"
#include "./NrNSDE_random_V10_parameter/BSP/NonRevisitingGA_Kernel/NonRevisitingGA_Kernel.h"
#include "./NrNSDE_random_V10_parameter/BSP/NonRevisitingScheme_Kernel/NonRevisitingScheme_Kernel.h"
#include "./NrNSDE_random_V10_parameter/BSP/Optimization_TestFunction_Kernel/Optimization_TestFunction_Kernel.h"
#include "./NrNSDE_random_V10_parameter/header.h"
#include "./NrNSDE_random_V10_parameter/BSP/VisitStrategy_Kernel/VisitStrategy.h"

void InitPopulation(double** population, double** population_new,
	double* LBound, double* UBound,int dim,int population_size, boost::mt19937& generator,
	double* results, int& Fes, CEC2013* pFunc)
{
	vector<double>part,help; double p;
	vector<vector<double>>dimension; 
	help.assign(population_size, 0);
	int i, j;
	for (i = 0; i < dim; i++)
	{
		p = (UBound[i] - LBound[i]) / population_size;
		part.push_back(p);
	}
	for (j = 0; j < dim; j++)
	{
		for (i = 0; i < population_size; i++)
		{
			boost::uniform_real<> uniform_real_generate_x(LBound[j]+part[j]*i, LBound[j]+part[j]*(i+1));
			boost::variate_generator< boost::mt19937&, boost::uniform_real<> > random_real_num_x(generator, uniform_real_generate_x);
			help[i] = random_real_num_x();
		}
		random_shuffle(help.begin(), help.end());
		dimension.push_back(help);
	}
	for (j = 0; j < dim; ++j)
	{
		for (i = 0; i < population_size; ++i)
		{
			population[i][j] = population_new[i][j] = dimension[j][i];
		}

	}
/*	for (i = 0; i < population_size; ++i)
	{
		//population[i][j] = population_new[i][j] = dimension[j][i];
		cout << population[i][0] << "    " << population[i][1] << endl;
	}*/
	Popupation_Fitness(population, population_size, Fes, results, pFunc);//相应适应值都在results里存着了
}

void getSortedLeaf(Cluster_Node* root, vector<Cluster_Node*>& leafs, int dim)
{
	if (root == NULL)
	{
		return;
	}
	if (root->Child_Left == NULL && root->Child_Right == NULL)//leafs
	{
		leafs.push_back(root);
		root->num_of_all_train = root->size_of_train_set + 1;
		root->hasSet = true;
		root->rbTrained = false;

	}
	else//非叶子节点
	{
		root->num_of_all_train = 0;
		root->hasSet = false;
		root->rbIsHere = false;
	}

	getSortedLeaf(root->Child_Left, leafs, dim);
	getSortedLeaf(root->Child_Right, leafs, dim);
}

void getSortedLeaf_4ls(Cluster_Node* root, vector<Cluster_Node*>& leafs, int dim)
{
	if (root == NULL)
	{
		return;
	}
	if (root->Child_Left == NULL && root->Child_Right == NULL)//leafs
	{
		leafs.push_back(root);
		root->num_of_all_train = root->size_of_train_set + 1;
		root->hasSet = true;

	}
	else//非叶子节点
	{
		root->num_of_all_train = 0;
		root->hasSet = false;
		root->rbIsHere = false;
	}

	getSortedLeaf(root->Child_Left, leafs, dim);
	getSortedLeaf(root->Child_Right, leafs, dim);
}

void getSortedLeaf_V2(Cluster_Node* root, vector<Cluster_Node*>& leafs, int dim,int seed_node_id,int &index)
{
	if (root == NULL)
	{
		return;
	}
	if (root->Child_Left == NULL && root->Child_Right == NULL)//leafs
	{
		if (root->ID_Self == seed_node_id)
			index = leafs.size();
		leafs.push_back(root);
	}
	getSortedLeaf_V2(root->Child_Left, leafs, dim,seed_node_id,index);
	getSortedLeaf_V2(root->Child_Right, leafs, dim,seed_node_id,index);
}

void set_train_num(vector<Cluster_Node*>& leafs)
{
	int i = 0;
	Cluster_Node* p;
	for (i = 0; i < leafs.size(); i++)
	{
		p = leafs[i]->Parent;
		while (p->Parent != NULL)//if not root
		{
			if (!p->hasSet)
			{
				if (p->Child_Left != NULL && p->Child_Left->hasSet
					&& p->Child_Right == NULL)
				{
					p->num_of_all_train = p->Child_Left->num_of_all_train ;
				}
				else if (p->Child_Right != NULL && p->Child_Right->hasSet
					&& p->Child_Left == NULL)
				{
					p->num_of_all_train = p->Child_Right->num_of_all_train;
				}
				else if (p->Child_Left != NULL && p->Child_Left->hasSet
					&& p->Child_Right != NULL && p->Child_Right->hasSet)
				{
					p->num_of_all_train = p->Child_Left->num_of_all_train 
										+ p->Child_Right->num_of_all_train ;
				}
				else 
					break;

				p->hasSet = true;
				p = p->Parent;
			}
			else break;//has setted & no need to seet
		}
	}
}

void setTrainSet(double* bestData, double& bestFit, Cluster_Node* root, int dim, vector<datapoint>& Pp, vector<double>& Yy, CEC2013* pFunc, int& Fes)
{
	if (Pp.size() > 50) return;
	if (root == NULL)
	{
		return;
	}

	if (root->Optimal_Fitness > bestFit)
	{
		for (int i = 0; i < dim; i++)
		{
			bestData[i] = root->original_Data[i];
		}	
		bestFit = root->Optimal_Fitness;
	}

	struct individual_fitness t;
	t.in.assign(dim, 0);
	if (root->Child_Left == NULL && root->Child_Right == NULL)//leafs
	{
		for (int i = 0; i < root->size_of_train_set; i++)
		{
			if (Pp.size() > 50) return;

			for (int dimm = 0; dimm < dim; dimm++)
			{
				t.in[dimm] = root->train_set[i].original_Data[dimm];
			}
			if (root->train_set[i].ifRFE)
				t.fit = root->train_set[i].fitness;
			else
			{
				root->train_set[i].fitness = Fitness(root->train_set[i].original_Data, Fes, pFunc);
				root->train_set[i].ifRFE = true;
				t.fit = root->train_set[i].fitness;
			}
			Pp.push_back(t.in);
			Yy.push_back(t.fit);
		}

		for (int dimm = 0; dimm < dim; dimm++)
		{
			t.in[dimm] = root->original_Data[dimm];
		}
		if (Pp.size() > 50) return;
		t.fit = root->Optimal_Fitness;
		Pp.push_back(t.in);
		Yy.push_back(t.fit);

	}
	setTrainSet(bestData, bestFit, root->Child_Left, dim, Pp, Yy, pFunc, Fes);
	setTrainSet(bestData, bestFit, root->Child_Right, dim, Pp, Yy, pFunc, Fes);
}

void setTrainSet_V2(int L, Cluster_Node* root, int dim, vector<datapoint>& Pp, vector<tFitness>& Yy, CEC2013* pFunc, int& Fes)
{
	if (Pp.size() > L) return;
	if (root == NULL)
	{
		return;
	}
	struct individual_fitness t;
	t.in.assign(dim, 0);
	if (root->Child_Left == NULL && root->Child_Right == NULL)//leafs
	{
		for (int dimm = 0; dimm < dim; dimm++)
		{
			t.in[dimm] = root->original_Data[dimm];
		}
		t.fit = root->Optimal_Fitness;
		Pp.push_back(t.in);
		Yy.push_back(t.fit);

		for (int i = 0; i < root->size_of_train_set; i++)
		{
			if (Pp.size() > L) return;

			for (int dimm = 0; dimm < dim; dimm++)
			{
				t.in[dimm] = root->train_set[i].original_Data[dimm];
			}
			t.fit = root->train_set[i].fitness;
			
			Pp.push_back(t.in);
			Yy.push_back(t.fit);
		}
	}
	setTrainSet_V2(L, root->Child_Left, dim, Pp, Yy, pFunc, Fes);
	setTrainSet_V2(L, root->Child_Right, dim, Pp, Yy, pFunc, Fes);
}

void add2Trset(int L, Cluster_Node* root, int dim,vector<datapoint>& Pp, vector<double>& Yy)
{
	datapoint t;
	t.assign(dim, 0);
	for (int dimm = 0; dimm < dim; dimm++)
	{
		t[dimm] = root->original_Data[dimm];
	}
	Pp.push_back(t);
	Yy.push_back(root->Optimal_Fitness);

	for (int i = 0; i < root->size_of_train_set; i++)
	{
		if (Pp.size() >= L) return;

		for (int dimm = 0; dimm < dim; dimm++)
		{
			t[dimm] = root->train_set[i].original_Data[dimm];
		}
		Pp.push_back(t);
		Yy.push_back(root->train_set[i].fitness);
	}
}

void setTrainSet_V3(vector<Cluster_Node*>leafs ,int L, Cluster_Node* root, int dim, vector<datapoint>& Pp, vector<double>& Yy, int seed_node_id)
{
	bool printt = false;
	//vector<Cluster_Node*>leafs;
	int index;
	vector<NewType> disVec; NewType nType;
	//getSortedLeaf_V2(root, leafs, dim, seed_node_id,index);
	int j = 0;
	while (j < leafs.size())
	{
		if (seed_node_id == leafs[j]->ID_Self)
		{
			index = j;
			break;
		}	
		j++;
	}
	for (int k = 0; k < leafs.size(); k++)
	{
		nType.data = Distance(leafs[index]->Optimal_Data, leafs[k]->Optimal_Data, dim);
		nType.id = k;
		disVec.push_back(nType);
	}
	sort(disVec.begin(), disVec.end(), Compare_NewType_Asc);//升序排列

	if (printt)
	{
		for (int k = 0; k < 10; k++)
		{
			cout << leafs[disVec[k].id]->Optimal_Data[0] << "   " << leafs[disVec[k].id]->Optimal_Data[1] << endl;
		}
		cout << leafs.size() << endl;
	}
	
	
	for (int k = 0;  k < leafs.size(); ++k)
	{
		if (Pp.size() >= L)
			return;
		add2Trset(L, leafs[disVec[k].id], dim, Pp, Yy);

		if (printt)
		{
			cout << "-------setTrainSet_V3---------" << endl;
			cout << leafs[disVec[k].id]->ID_Self << endl;
			for (int d = 0; d < dim; d++)
			{
				cout << leafs[disVec[k].id]->Optimal_Data[d] << "  ";
			}
			cout << leafs[disVec[k].id]->num_of_all_train << endl;
			for (int d = 0; d < dim; d++)
			{
				cout << leafs[disVec[k].id]->original_Data[d] << "  ";
			}
			cout << leafs[disVec[k].id]->Optimal_Fitness << endl;
			for (int t = 0; t < leafs[disVec[k].id]->num_of_all_train - 1; t++)
			{
				for (int d = 0; d < dim; d++)
				{
					cout << leafs[disVec[k].id]->train_set[t].original_Data[d] << "  ";
				}
				cout << leafs[disVec[k].id]->train_set[t].fitness << endl;
			}
			cout << "-------setTrainSet_V3---------" << endl;
		}
		
	}
	
}

bool canSet(vector<int>had, int id)
{
	for (int i = 0; i < had.size(); i++)
	{
		if (had[i] == id) return false;
	}
	return true;
}

void setTrainSet_V4(vector<int>had, vector<Cluster_Node*>N,
	vector<Cluster_Node*>leafs, int L, Cluster_Node* root, int dim, vector<datapoint>& Pp, vector<double>& Yy, int seed_node_id)
{
	bool printt = false;
	//vector<Cluster_Node*>leafs;
	int index;
	vector<NewType> disVec; NewType nType;
	//getSortedLeaf_V2(root, leafs, dim, seed_node_id,index);
	int j = 0;
	while (j < leafs.size())
	{
		if (seed_node_id == leafs[j]->ID_Self)
		{
			index = j;
			break;
		}
		j++;
	}
	for (int k = 0; k < leafs.size(); k++)
	{
		nType.data = Distance(leafs[index]->Optimal_Data, leafs[k]->Optimal_Data, dim);
		nType.id = k;
		disVec.push_back(nType);
	}
	sort(disVec.begin(), disVec.end(), Compare_NewType_Asc);//升序排列

	if (printt)
	{
		for (int k = 0; k < 10; k++)
		{
			cout << leafs[disVec[k].id]->Optimal_Data[0] << "   " << leafs[disVec[k].id]->Optimal_Data[1] << endl;
		}
		cout << leafs.size() << endl;
	}


	for (int k = 0; k < N.size();k++)
	{
		if (Pp.size() >= L)
			return;
		add2Trset(L, N[k], dim, Pp, Yy);
	}

	for (int k = 0; k < leafs.size(); ++k)
	{
		bool f = canSet(had, leafs[disVec[k].id]->ID_Self);
		if (Pp.size() >= L )
			return;
		if (f)
		{
			add2Trset(L, leafs[disVec[k].id], dim, Pp, Yy);

			if (printt)
			{
				cout << "-------setTrainSet_V3---------" << endl;
				cout << leafs[disVec[k].id]->ID_Self << endl;
				for (int d = 0; d < dim; d++)
				{
					cout << leafs[disVec[k].id]->Optimal_Data[d] << "  ";
				}
				cout << leafs[disVec[k].id]->num_of_all_train << endl;
				for (int d = 0; d < dim; d++)
				{
					cout << leafs[disVec[k].id]->original_Data[d] << "  ";
				}
				cout << leafs[disVec[k].id]->Optimal_Fitness << endl;
				for (int t = 0; t < leafs[disVec[k].id]->num_of_all_train - 1; t++)
				{
					for (int d = 0; d < dim; d++)
					{
						cout << leafs[disVec[k].id]->train_set[t].original_Data[d] << "  ";
					}
					cout << leafs[disVec[k].id]->train_set[t].fitness << endl;
				}
				cout << "-------setTrainSet_V3---------" << endl;
			}
		}
		

	}

}

//for global model
//两点间距离
double sqrdis(vector<double>in1, double fit1, vector<double>in2, double fit2, int dim)
{
	double dist = 0;
	for (int i = 0; i < dim; i++)
		dist += (in1[i] - in2[i]) * (in1[i] - in2[i]);

	dist += (fit1 - fit2) * (fit1 - fit2);
	return sqrt(dist);
}
void updateDis(std::vector<std::vector<double> >& database, std::vector<double>& databaseArchive,
	std::vector<double>& distance,
	vector<double>in, double fit,
	int dim)
{
	int i;
	for (i = 0; i < database.size(); i++)
	{
		distance[i] = sqrdis(in,fit,database[i],databaseArchive[i],dim);
	}
}

void Myswap(std::vector<std::vector<double> >& database, std::vector<double>& databaseArchive,
	std::vector<double>& distance, vector<bool>& Chosen,
	int a, int b, int dim)
{
	vector<double> t;
	t.assign(dim, 0);
	double d, f;
	bool c;
	int i;
	// 存档a 
	for (i = 0; i < dim; i++)
	{
		t[i] = database[a][i];
	}
	f = databaseArchive[a];
	d = distance[a];
	c = Chosen[a];
	
	//b装到a
	for (i = 0; i < dim; i++)
	{
		database[a][i] = database[b][i];
	}
	databaseArchive[a] = databaseArchive[b];
	distance[a] = distance[b];
	Chosen[a] = Chosen[b];

	//t存到b
	for (i = 0; i < dim; i++)
	{
		 database[b][i] =t[i];
	}
	databaseArchive[b] = f;
	distance[b] = d;
	Chosen[b] = c;
	
}

/* 利用快速排序将O中按照离具体点的距离排序 */
int part(std::vector<std::vector<double> >& database, std::vector<double>& databaseArchive,
	std::vector<double>& distance, vector<bool>& Chosen,
	int low, int hight,
	int dim)
{
	int i = low, j = hight;
	double pivot = distance[low]; //基准元素
	while (i < j)
	{
		while (i<j && distance[j]>pivot) //从右向左开始找一个 小于等于 pivot的数值
		{
			j--;
		}
		if (i < j)
		{
			Myswap(database,databaseArchive,distance,Chosen,i++, j,dim);
		}
		while (i < j && distance[i] <= pivot) //从左向右开始找一个 大于 pivot的数值
		{
			i++;
		}
		if (i < j)
		{
			Myswap(database, databaseArchive, distance,Chosen, i, j--,dim); 
		}
	}
	return i; // return where pivot's position
}

void sortByDis(std::vector<std::vector<double> >& database, std::vector<double>& databaseArchive,
	std::vector<double>& distance, vector<bool> &Chosen,
	int low, int high,
	int dim)//从小到大
{
	int mid;
	if (low < high)
	{
		mid = part(database, databaseArchive, distance,Chosen, low, high,dim);
		sortByDis(database, databaseArchive, distance, Chosen, low, mid - 1,dim); // 左区间递归快速排序
		sortByDis(database, databaseArchive, distance, Chosen, mid + 1, high,dim); // 右区间递归快速排序
	}
}
//for global
void setTrset(std::vector<std::vector<double> >& database, std::vector<double>& databaseArchive,
	std::vector<datapoint> &Trset, std::vector<double> &TrsetFit,
	int I, int dim,
	boost::mt19937& generator)
{
	vector<double> distance;
	vector<datapoint> Seeds;
	vector<double> SeedsFit;
	vector<bool> Chosen;
	Seeds.assign(Trset.begin(), Trset.end());
	SeedsFit.assign(TrsetFit.begin(), TrsetFit.end());
	distance.assign(database.size(), 0);
	Chosen.assign(database.size(), false);

	datapoint help;
	help.assign(dim, 0);
	/*
	for (int i = 0; i < distance.size(); i++)
	{
		cout << distance[i] << endl;
	}*/
	int a = 0;
	if (I < Seeds.size())
	{
		//cout << "here" << endl;
		return;
	}
		
	if (Seeds.size() != 0)
	{
		a = (I - Seeds.size()) / 2 / Seeds.size();//choose closet individuls for Trset
	}
	
	for (int j = 0; j < Seeds.size(); j++)
	{
		updateDis(database, databaseArchive, distance, Seeds[j], SeedsFit[j], dim);
		sortByDis(database, databaseArchive, distance, Chosen, 0, database.size() - 1,dim);
		int cho = 0; int m = 0;
		while (cho < a && m<database.size())
		{				
			if (distance[m] == 0) Chosen[m] = true;
			if (Chosen[m] != true)
			{
				Chosen[m] = true;
				for (int n = 0; n < dim; n++)
				{
					help[n] = database[m][n];
				}
				Trset.push_back(help);
				TrsetFit.push_back(databaseArchive[m]);
				cho++;
			}
			m++;
		}		
	}

	//boost::uniform_real<> uniform_real_generate_u(0.0, 1.0);
	//boost::variate_generator< boost::mt19937&, boost::uniform_real<> > random_real_num_u(generator, uniform_real_generate_u);
	//int r;
	vector<int> pop_index(database.size());
	for (int j = 0; j < database.size(); j++)
	{
		pop_index[j] = j;
	}
	random_shuffle(pop_index.begin(), pop_index.end());//重新打乱pop_index
	int j = 0;
	while (Trset.size() < I && j<database.size())
	{
		//r = (int)(random_real_num_u() * database.size());
		if (Chosen[pop_index[j]] != true)
		{
			Chosen[pop_index[j]] = true;
			for (int n = 0; n < dim; n++)
			{
				help[n] = database[pop_index[j]][n];
			}
			Trset.push_back(help);
			TrsetFit.push_back(databaseArchive[pop_index[j]]);
		}
		j++;
	}
}

void Train_model(std::vector<std::vector<double> >& database, std::vector<double>& databaseArchive,
	double best_fitness_sofar,
	double** population, double** population_new, double* results, double* individual_trial,
	double* individual_best, double& individual_best_result, double* UBound, double* LBound,
	int population_size, int neighbor_size, double F, double CR, int dim, int& Fes, CEC2013* pFunc,
	boost::mt19937& generator, double** species, double* species_results,
	std::vector<std::vector<double> >& archive, std::vector<double>& fitnessArchive, double& maxFitness,
	double* mutated_Chromosome, vector<Selection_Strategy>& Leaf_Vector,
	NonRevisiting_GA* cur_GA, int axis_range, const double& radius)
{
	int I = 8 * dim + 50;
	std::vector<datapoint> Trset;
	std::vector<double> TrsetFit;
	int i,v;
	std::vector<datapoint> Pp;//构造代理函数的个体
	std::vector<double> Yy;
	struct individual_fitness t;
	t.in.assign(dim, 0);

	double L_fit = 0.95 * best_fitness_sofar;
	//double U_fit = best_fitness_sofar;
	Cluster_Node* help;
	double* bestData = new double[dim];
	double bestFit;

	vector<Cluster_Node*>leafs;
	getSortedLeaf((*cur_GA).NRS_Info.Solution_Tree.Root, leafs, dim);
	set_train_num(leafs);
	//getSortedLeaf((*cur_GA).NRS_Info.Solution_Tree.Root, leafs, dim);
	
	Trset.clear();
	TrsetFit.clear();
	//local
	bool canTrain;
	int count = 0;
	for (i = 0; i < leafs.size(); i++)
	{
		Pp.clear();
		Yy.clear();
		//判断是否有资格生成local代理模型
		//if (leafs[i]->Optimal_Fitness > L_fit && leafs[i]->Optimal_Fitness < U_fit)
		if (leafs[i]->Optimal_Fitness > L_fit)
		{
			canTrain = true;
			//将seeds存入Trset
			for (int j = 0; j < dim; j++)
			{
				t.in[j] = leafs[i]->original_Data[j];
				//cout << t.in[j] << endl;
			}
			//cout << leafs[i]->Optimal_Fitness << endl;
			Trset.push_back(t.in);
			TrsetFit.push_back(leafs[i]->Optimal_Fitness);


			leafs[i]->rbTrained = true;

			help = leafs[i];
			while (help->num_of_all_train < help->max_size_of_train_set)
			{
				help = help->Parent;
				if (help->Parent == NULL || help->rbIsHere ==true)
				{
					canTrain = false;
					break;
				}
			}
			if (canTrain)
			{
				count++;
				for (v = 0; v < dim; v++)
				{
					bestData[v] = help->original_Data[v];
				}
				bestFit = help->Optimal_Fitness;
				setTrainSet(bestData, bestFit, help, dim, Pp, Yy, pFunc, Fes);

				/*
				cout << "-------------" << endl;
				cout << leafs[i]->original_Data[0] << "   " << leafs[i]->original_Data[1] << "   " << leafs[i]->Optimal_Fitness << endl;
				cout << "the train set:" << endl;
				for (int test = 0; test < Pp.size(); test++)
				{
					cout << Pp[test][0] <<"   "<< Pp[test][1] << "   " << Yy[test]<<endl;
				}*/

				help->rb = new RBFNetwork(dim,Pp, Yy);
				help->rb->training(Pp.size(), 0.1, 100, false);
				//help->rb->bestData = new double[dim];
				for (v = 0; v < dim; v++)
				{
					help->rb->bestData[v] = bestData[v];
				}
				help->rb->bestFit = bestFit;

				//为了接下来的寻找对应model
				help->rbIsHere = true;
				//cout << "PP NUM is:    " << Pp.size() << endl;
			}
			
		}
	}
	cout << "    local num is:   " << count << endl;
	//global代理模型	
	setTrset(database, databaseArchive,Trset, TrsetFit,I, dim,generator);
	/*
	cout << "------global-------" << endl;
	for (int test = 0; test < Trset.size(); test++)
	{		
		cout << Trset[test][0] <<"      "<< Trset[test][1] << endl;
		//cout << Trset[test][0]  << endl;
	}
	cout << Trset.size() << endl;*/

	(*cur_GA).NRS_Info.Solution_Tree.Root->rb = new RBFNetwork(dim, Trset, TrsetFit);
	(*cur_GA).NRS_Info.Solution_Tree.Root->rb->training(Trset.size(), 0.1, 100, false);
	//(*cur_GA).NRS_Info.Solution_Tree.Root->rb->bestData = new double[dim];
	for (v = 0; v < dim; v++)
	{
		(*cur_GA).NRS_Info.Solution_Tree.Root->rb->bestData[v] = individual_best[v];
	}
	(*cur_GA).NRS_Info.Solution_Tree.Root->rb->bestFit = individual_best_result;
	(*cur_GA).NRS_Info.Solution_Tree.Root->rbIsHere = true;
	(*cur_GA).NRS_Info.Solution_Tree.Root->rbTrained = true;

	/*
	for (i = 0; i < dim; i++)
	{
		bestData[i] = leafs[0]->Optimal_Data[i];
	}
	bestFit = leafs[0]->Optimal_Fitness;
	for (i = 0; i < leafs.size(); i++)
	{

		for (int dimm = 0; dimm < dim; dimm++)
		{
			t.in[dimm] = leafs[i]->original_Data[dimm];
		}
		t.fit = leafs[i]->Optimal_Fitness;

		if (t.fit > bestFit)
		{
			for (v = 0; v < dim; v++)
			{
				bestData[v] = leafs[i]->original_Data[v];
			}
			bestFit = leafs[i]->Optimal_Fitness;
		}

		Pp.push_back(t.in);
		Yy.push_back(t.fit);
	}
	(*cur_GA).NRS_Info.Solution_Tree.Root->rb = new RBFNetwork(dim, Pp, Yy);
	(*cur_GA).NRS_Info.Solution_Tree.Root->rb->training(Pp.size(), 0.1, 100, false);
	(*cur_GA).NRS_Info.Solution_Tree.Root->rb->bestData = new double[dim];


	for (v = 0; v < dim; v++)
	{
		(*cur_GA).NRS_Info.Solution_Tree.Root->rb->bestData[v] = bestData[v];
	}
	(*cur_GA).NRS_Info.Solution_Tree.Root->rb->bestFit = bestFit;
	(*cur_GA).NRS_Info.Solution_Tree.Root->rbIsHere = true;
	(*cur_GA).NRS_Info.Solution_Tree.Root->rbTrained = true;*/

}

void levelOrder(Cluster_Node* root, vector<vector<Cluster_Node*>> &nodes, int dim) 
{
	//vector<vector<int>> v;
	if (root == NULL) return;  //特判
	queue<Cluster_Node*> q;  //队列
	Cluster_Node* temp = NULL;
	q.push(root);
	while (!q.empty()) //队列为空跳出循环
	{
		vector<Cluster_Node*> ans; //存放每一层的数字
		int n = q.size(); //每一层的个数
		for (int i = 0; i < n; i++)
		{
			temp = q.front();
			q.pop();
			ans.emplace_back(temp);
			if (temp->Child_Left != NULL)
			{
				q.push(temp->Child_Left);
				if (temp->fromwhere == 1||(temp->fromwhere == 0&& temp->Child_Left->copy == true))
					temp->Child_Left->deliver = true;
			}
			if (temp->Child_Right != NULL)
			{
				q.push(temp->Child_Right);
				if (temp->fromwhere == 2 || (temp->fromwhere == 0 && temp->Child_Right->copy == true))
					temp->Child_Right->deliver = true;
			}
		}
		nodes.emplace_back(ans);
	}
	
}

double Difference(vector<double> a, double* b, int no_dimension)
{
	int i;
	double difference;

	difference = 0.0;
	for (i = 0; i < no_dimension; ++i)
		difference += pow(a[i] - b[i], 2);

	return sqrt(difference);
}

void Train_model_V2(
	Species_Info* speciesInfo,
	std::vector<std::vector<double> >& database, std::vector<double>& databaseArchive,
	double best_fitness_sofar,
	double** population, double** population_new, double* results, double* individual_trial,
	double* individual_best, double& individual_best_result, double* UBound, double* LBound,
	int population_size, int neighbor_size, double F, double CR, int dim, int& Fes, CEC2013* pFunc,
	boost::mt19937& generator, double** species, double* species_results,
	std::vector<std::vector<double> >& archive, std::vector<double>& fitnessArchive, double& maxFitness,
	double* mutated_Chromosome, vector<Selection_Strategy>& Leaf_Vector,
	NonRevisiting_GA* cur_GA, int axis_range, const double& radius)
{
	bool need_print = false;

	int L = 15 * dim;
	Cluster_Node* help, * cur_node;
	vector<Cluster_Node*>leafs;
	int species_num = population_size / neighbor_size;
	double* axis_data = new double[dim];
	vector<double>LB_local;
	vector<double>UB_local;

	int I = 8 * dim + 25;
	std::vector<datapoint> Trset;
	std::vector<double> TrsetFit;

	//for global model
	vector<vector<Cluster_Node*>> nodes;
	levelOrder((*cur_GA).NRS_Info.Solution_Tree.Root, nodes, dim);
	Trset.clear();
	TrsetFit.clear();
	int j = 0, n = 0;
	datapoint h;
	h.assign(dim, 0);

	while (Trset.size() < I)
	{
		n = 0;
		while (n < nodes[j].size())
		{
			if (Trset.size() < I)
			{
				if (!nodes[j][n]->deliver)
				{
					for (int m = 0; m < dim; m++)
					{
						h[m] = nodes[j][n]->original_Data[m];
					}
					Trset.push_back(h);
					TrsetFit.push_back(nodes[j][n]->Optimal_Fitness);
				}
				n++;
			}
			else break;
		}
		j++;
		if (j >= nodes.size()) break;
	}

	double minB, maxB;
	LB_local.clear(); UB_local.clear();
	for (int k = 0; k < dim; k++)
	{
		minB = Trset[0][k]; maxB = Trset[0][k];
		for (int kk = 0; kk < Trset.size(); kk++)
		{
			if (Trset[kk][k] > maxB)
				maxB = Trset[kk][k];
			if (Trset[kk][k] < minB)
				minB = Trset[kk][k];
		}
		LB_local.push_back(minB);
		UB_local.push_back(maxB);
	}

	(*cur_GA).NRS_Info.Solution_Tree.Root->rb = new RBFNetwork(dim, Trset, TrsetFit);
	(*cur_GA).NRS_Info.Solution_Tree.Root->rb->training(Trset.size(), 0.1, 100, false);
	(*cur_GA).NRS_Info.Solution_Tree.Root->rb->LB.assign(LB_local.begin(), LB_local.end());
	(*cur_GA).NRS_Info.Solution_Tree.Root->rb->UB.assign(UB_local.begin(), UB_local.end());
	(*cur_GA).NRS_Info.Solution_Tree.Root->rbIsHere = true;
	(*cur_GA).NRS_Info.Solution_Tree.Root->rbTrained = true;

	if (need_print)
	{/*
		cout << "------global-------" << endl;
		cout <<"   global trainset num:   " << Trset.size() << endl;
		for (int test = 0; test < Trset.size(); test++)
		{
			for (int print = 0; print < dim; print++)
			{
				cout << Trset[test][print] << "    ";
			}

			cout << TrsetFit[test] << endl;
		}*/
	}


	//for local model
	getSortedLeaf((*cur_GA).NRS_Info.Solution_Tree.Root, leafs, dim);
	/*
	for (int tt = 0; tt < leafs.size(); tt++)
	{
		for (int k = 0; k < dim; k++)
		{
			cout << leafs[tt]->Optimal_Data[k] << "  ";
		}
		cout << endl;
	}*/
	set_train_num(leafs);

	int count = 0;
	for (int s = 0; s < species_num; s++)
	{
		for (int k = 0; k < dim; k++)
		{
			axis_data[k] = (int)((double)(population[speciesInfo[s].species_seed_index][k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
		}
		RecordRevisiting_NodeSearch(axis_data, dim, &(*cur_GA).NRS_Info.Solution_Tree, &cur_node);

		int sc;
		if (cur_node->rb != NULL)
		{

			double diff = Difference(cur_node->rb->bestData, population[speciesInfo[s].species_seed_index], dim);
			if (diff == 0)
			{
				cur_node->rb->sameCount++;
				if (cur_node->rb->sameCount >= 2)
				{
					speciesInfo[s].isUnchange = true;
					cur_node->rb->sameCount = 0;
				}
			}
			else
				cur_node->rb->sameCount = 0;
			sc = cur_node->rb->sameCount;
		}
		else
			sc = 0;

		//构建local
		bool canTrain = true;
		if (cur_node->rbTrained == true)canTrain = false;
		int seed_node_id = cur_node->ID_Self;
		help = cur_node;

		/*	while (help->num_of_all_train < L)
			{
				help = help->Parent;
				if (help->Parent == NULL)//root has global model, or the local model has existed
				{
					canTrain = false;
					break;
				}
			}*/
		if (canTrain)
		{
			cur_node->rbTrained = true;
			//cout << "------the node id is:  " << cur_node->ID_Self << endl;

			count++;
			Trset.clear();
			TrsetFit.clear();
			setTrainSet_V3(leafs, L, help, dim, Trset, TrsetFit, seed_node_id);
			//setTrainSet_V4(L, nodes[nodes.size() - 1], dim, Trset, TrsetFit, seed_node_id);

			if (need_print)
			{
				cout << "------local model-------" << endl;
				for (int print = 0; print < dim; print++)
				{
					cout << population[speciesInfo[s].species_seed_index][print] << "    ";
				}
				cout << results[speciesInfo[s].species_seed_index] << endl;
				cout << "the train set:" << endl;
				for (int test = 0; test < Trset.size(); test++)
				{
					for (int print = 0; print < dim; print++)
					{
						cout << Trset[test][print] << "    ";
					}

					cout << TrsetFit[test] << endl;
				}
			}

			//double minB, maxB;
			LB_local.clear(); UB_local.clear();
			for (int k = 0; k < dim; k++)
			{
				minB = Trset[0][k]; maxB = Trset[0][k];
				for (int kk = 0; kk < Trset.size(); kk++)
				{
					if (Trset[kk][k] > maxB)
						maxB = Trset[kk][k];
					if (Trset[kk][k] < minB)
						minB = Trset[kk][k];
				}
				LB_local.push_back(minB);
				UB_local.push_back(maxB);
			}

			cur_node->rb = new RBFNetwork(dim, Trset, TrsetFit);
			cur_node->rb->training(Trset.size(), 0.1, 100, false);
			cur_node->rb->LB.assign(LB_local.begin(), LB_local.end());
			cur_node->rb->UB.assign(UB_local.begin(), UB_local.end());
			cur_node->rb->bestData.clear();
			cur_node->rb->sameCount = sc;

			for (int k = 0; k < dim; k++)
			{
				cur_node->rb->bestData.push_back(population[speciesInfo[s].species_seed_index][k]);
			}


			if (need_print)
			{
				for (int k = 0; k < dim; k++)
				{
					cout << cur_node->rb->LB[k] << "   ";
				}
				cout << endl;
				for (int k = 0; k < dim; k++)
				{
					cout << cur_node->rb->UB[k] << "   ";
				}
				cout << endl;
			}	//为了接下来的寻找对应model
			cur_node->rbIsHere = true;
		}
	}
}

//version for BSP-SMs-NEA
void Train_model_V3(
	Species_Info* speciesInfo,
	std::vector<std::vector<double> >& database, std::vector<double>& databaseArchive,
	double best_fitness_sofar,
	double** population, double** population_new, double* results, double* individual_trial,
	double* individual_best, double& individual_best_result, double* UBound, double* LBound,
	int population_size, int neighbor_size, double F, double CR, int dim, int& Fes, CEC2013* pFunc,
	boost::mt19937& generator, double** species, double* species_results,
	std::vector<std::vector<double> >& archive, std::vector<double>& fitnessArchive, double& maxFitness,
	double* mutated_Chromosome, vector<Selection_Strategy>& Leaf_Vector,
	NonRevisiting_GA* cur_GA, int axis_range, const double& radius)
{
	bool need_print = false;

	int L = 15 * dim ;
	
	Cluster_Node* help , *cur_node,*seed_node;
	vector<Cluster_Node*>leafs;
	int species_num = population_size / neighbor_size;
	double* axis_data = new double[dim];
	vector<double>LB_local;
	vector<double>UB_local;

	int I = 8 * dim + 25;
	std::vector<datapoint> Trset;
	std::vector<double> TrsetFit;
	

	//for local model
	getSortedLeaf((*cur_GA).NRS_Info.Solution_Tree.Root, leafs, dim);
	
	set_train_num(leafs);

	int count = 0;
	for (int s = 0; s < species_num; s++)
	{
		if (s <= species_num * 0.5)
		//if (s < species_num)
		{
			for (int k = 0; k < dim; k++)
			{
				axis_data[k] = (int)((double)(population[speciesInfo[s].species_seed_index][k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
			}
			RecordRevisiting_NodeSearch(axis_data, dim, &(*cur_GA).NRS_Info.Solution_Tree, &cur_node);

			int sc;
			if (cur_node->rb != NULL)
			{

				double diff = Difference(cur_node->rb->bestData, population[speciesInfo[s].species_seed_index], dim);
				if (diff == 0)
				{
					cur_node->rb->sameCount++;
					if (cur_node->rb->sameCount >= 2)
					{
						speciesInfo[s].isUnchange = true;
						cur_node->rb->sameCount = 0;
					}
				}
				else
					cur_node->rb->sameCount = 0;
				sc = cur_node->rb->sameCount;
			}
			else
				sc = 0;

			
			bool canTrain = true;
			if (cur_node->rbTrained == true)canTrain = false;
			int seed_node_id = cur_node->ID_Self;
			help = cur_node;

			if (canTrain)
			{
				count++;
				Trset.clear();
				TrsetFit.clear();
				setTrainSet_V3(leafs, L, help, dim, Trset, TrsetFit, seed_node_id);

				if (need_print)
				{
					cout << "------local model-------" << endl;
					for (int print = 0; print < dim; print++)
					{
						cout << population[speciesInfo[s].species_seed_index][print] << "    ";
					}
					cout << results[speciesInfo[s].species_seed_index] << endl;
					cout << "the train set:" << endl;
					for (int test = 0; test < Trset.size(); test++)
					{
						for (int print = 0; print < dim; print++)
						{
							cout << Trset[test][print] << "    ";
						}

						cout << TrsetFit[test] << endl;
					}
				}

				double minB, maxB;
				LB_local.clear(); UB_local.clear();
				for (int k = 0; k < dim; k++)
				{
					minB = Trset[0][k]; maxB = Trset[0][k];
					for (int kk = 0; kk < Trset.size(); kk++)
					{
						if (Trset[kk][k] > maxB)
							maxB = Trset[kk][k];
						if (Trset[kk][k] < minB)
							minB = Trset[kk][k];
					}
					LB_local.push_back(minB);
					UB_local.push_back(maxB);
				}

				cur_node->rb = new RBFNetwork(dim, Trset, TrsetFit);
				cur_node->rb->training(Trset.size(), 0.1, 100, false);
				cur_node->rb->LB.assign(LB_local.begin(), LB_local.end());
				cur_node->rb->UB.assign(UB_local.begin(), UB_local.end());
				cur_node->rb->bestData.clear();
				cur_node->rb->sameCount = sc;
				cur_node->rbTrained = true;

				for (int k = 0; k < dim; k++)
				{
					cur_node->rb->bestData.push_back(population[speciesInfo[s].species_seed_index][k]);
				}

			//	if(s==0)
				if (need_print)
				{
					cout <<"-----NO. "<<s << "' range----" << endl;
					for (int k = 0; k < dim; k++)
					{
						cout << cur_node->rb->LB[k] << "   ";
					}
					cout << endl;
					for (int k = 0; k < dim; k++)
					{
						cout << cur_node->rb->UB[k] << "   ";
					}
					cout << endl;
				}	//为了接下来的寻找对应model
				cur_node->rbIsHere = true;
			}
		}
		
		else
		{
			int species_begin_index = speciesInfo[s].beginIndex;
			int species_length = speciesInfo[s].length;
			for (int k = 0; k < dim; k++)
			{
				axis_data[k] = (int)((double)(population[speciesInfo[s].species_seed_index][k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
			}
			RecordRevisiting_NodeSearch(axis_data, dim, &(*cur_GA).NRS_Info.Solution_Tree, &seed_node);
			
			//构建local
			bool canTrain = true;
			if (seed_node->rbTrained == true)canTrain = false;
			int seed_node_id = seed_node->ID_Self;
			help = seed_node;
			if (canTrain)
			{
				vector<Cluster_Node*>N;
				vector<int> had;
				count++;
				Trset.clear();
				TrsetFit.clear();
				//setTrainSet_V3(leafs, L, help, dim, Trset, TrsetFit, seed_node_id);
				for (int i = species_begin_index; i < (species_begin_index + species_length); i++)
				{
					for (int k = 0; k < dim; k++)
					{
						axis_data[k] = (int)((double)(population[i][k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
					}
					RecordRevisiting_NodeSearch(axis_data, dim, &(*cur_GA).NRS_Info.Solution_Tree, &cur_node);

					while (true)
					{
						for (int kk = 0; kk < had.size(); kk++)
						{
							if (had[kk] == cur_node->ID_Self)
								break;
						}
						N.push_back(cur_node);
						had.push_back(cur_node->ID_Self);
						break;
					}
				}

	
				setTrainSet_V4(had,N,leafs, L, help, dim, Trset, TrsetFit, seed_node_id);

				if (need_print)
				{
					cout << "------local model-------" << endl;
					for (int print = 0; print < dim; print++)
					{
						cout << population[speciesInfo[s].species_seed_index][print] << "    ";
					}
					cout << results[speciesInfo[s].species_seed_index] << endl;
					cout << "the train set:" << endl;
					for (int test = 0; test < Trset.size(); test++)
					{
						for (int print = 0; print < dim; print++)
						{
							cout << Trset[test][print] << "    ";
						}

						cout << TrsetFit[test] << endl;
					}
				}

				double minB, maxB;
				LB_local.clear(); UB_local.clear();
				for (int k = 0; k < dim; k++)
				{
					minB = Trset[0][k]; maxB = Trset[0][k];
					for (int kk = 0; kk < Trset.size(); kk++)
					{
						if (Trset[kk][k] > maxB)
							maxB = Trset[kk][k];
						if (Trset[kk][k] < minB)
							minB = Trset[kk][k];
					}
					LB_local.push_back(minB);
					UB_local.push_back(maxB);
				}

				seed_node->rb = new RBFNetwork(dim, Trset, TrsetFit);
				seed_node->rb->training(Trset.size(), 0.1, 100, false);
				seed_node->rb->LB.assign(LB_local.begin(), LB_local.end());
				seed_node->rb->UB.assign(UB_local.begin(), UB_local.end());
				seed_node->rb->bestData.clear();
				seed_node->rbTrained = true;
				//cur_node->rb->sameCount = sc;

				for (int k = 0; k < dim; k++)
				{
					seed_node->rb->bestData.push_back(population[speciesInfo[s].species_seed_index][k]);
				}
				if (need_print)
				{
					for (int k = 0; k < dim; k++)
					{
						cout << seed_node->rb->LB[k] << "   ";
					}
					cout << endl;
					for (int k = 0; k < dim; k++)
					{
						cout << seed_node->rb->UB[k] << "   ";
					}
					cout << endl;
				}	//为了接下来的寻找对应model
				seed_node->rbIsHere = true;
			}
		}
	}
}

void Train_model_afterls(vector<bool>& changed,
	Species_Info* speciesInfo,
	std::vector<std::vector<double> >& database, std::vector<double>& databaseArchive,
	double best_fitness_sofar,
	double** population, double** population_new, double* results, double* individual_trial,
	double* individual_best, double& individual_best_result, double* UBound, double* LBound,
	int population_size, int neighbor_size, double F, double CR, int dim, int& Fes, CEC2013* pFunc,
	boost::mt19937& generator, double** species, double* species_results,
	std::vector<std::vector<double> >& archive, std::vector<double>& fitnessArchive, double& maxFitness,
	double* mutated_Chromosome, vector<Selection_Strategy>& Leaf_Vector,
	NonRevisiting_GA* cur_GA, int axis_range, const double& radius)
{
	bool need_print = false;

	int L = 15 * dim;
	Cluster_Node* help, * cur_node, * seed_node;
	vector<Cluster_Node*>leafs;
	int species_num = population_size / neighbor_size;
	double* axis_data = new double[dim];
	vector<double>LB_local;
	vector<double>UB_local;

	int I = 8 * dim + 25;
	std::vector<datapoint> Trset;
	std::vector<double> TrsetFit;


	//for local model
	getSortedLeaf_4ls((*cur_GA).NRS_Info.Solution_Tree.Root, leafs, dim);
	set_train_num(leafs);

	int count = 0;
	for (int s = 0; s < species_num; s++)
	{
		if (changed[s])
		{
			//cout << "changed  " << s << endl;

			if (s <= species_num * 0.5)
				//if (s < species_num)
			{
				for (int k = 0; k < dim; k++)
				{
					axis_data[k] = (int)((double)(population[speciesInfo[s].species_seed_index][k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
				}
				RecordRevisiting_NodeSearch(axis_data, dim, &(*cur_GA).NRS_Info.Solution_Tree, &cur_node);

				int sc = 0;
				
				//构建local
				bool canTrain = true;
				int seed_node_id = cur_node->ID_Self;
				help = cur_node;

				if (canTrain)
				{
					count++;
					Trset.clear();
					TrsetFit.clear();
					setTrainSet_V3(leafs, L, help, dim, Trset, TrsetFit, seed_node_id);

					if (need_print)
					{
						cout << "------local model-------" << endl;
						for (int print = 0; print < dim; print++)
						{
							cout << population[speciesInfo[s].species_seed_index][print] << "    ";
						}
						cout << results[speciesInfo[s].species_seed_index] << endl;
						cout << "the train set:" << endl;
						for (int test = 0; test < Trset.size(); test++)
						{
							for (int print = 0; print < dim; print++)
							{
								cout << Trset[test][print] << "    ";
							}

							cout << TrsetFit[test] << endl;
						}
					}

					double minB, maxB;
					LB_local.clear(); UB_local.clear();
					for (int k = 0; k < dim; k++)
					{
						minB = Trset[0][k]; maxB = Trset[0][k];
						for (int kk = 0; kk < Trset.size(); kk++)
						{
							if (Trset[kk][k] > maxB)
								maxB = Trset[kk][k];
							if (Trset[kk][k] < minB)
								minB = Trset[kk][k];
						}
						LB_local.push_back(minB);
						UB_local.push_back(maxB);
					}

					cur_node->rb = new RBFNetwork(dim, Trset, TrsetFit);
					cur_node->rb->training(Trset.size(), 0.1, 100, false);
					cur_node->rb->LB.assign(LB_local.begin(), LB_local.end());
					cur_node->rb->UB.assign(UB_local.begin(), UB_local.end());
					cur_node->rb->bestData.clear();
					cur_node->rb->sameCount = sc;
					cur_node->rbTrained = true;

					for (int k = 0; k < dim; k++)
					{
						cur_node->rb->bestData.push_back(population[speciesInfo[s].species_seed_index][k]);
					}


					if (need_print)
					{
						cout << "----range----" << endl;
						for (int k = 0; k < dim; k++)
						{
							cout << cur_node->rb->LB[k] << "   ";
						}
						cout << endl;
						for (int k = 0; k < dim; k++)
						{
							cout << cur_node->rb->UB[k] << "   ";
						}
						cout << endl;
					}	//为了接下来的寻找对应model
					cur_node->rbIsHere = true;
				}
			}
			// 排在后面的范围比较大的species
			else
			{
				int species_begin_index = speciesInfo[s].beginIndex;
				int species_length = speciesInfo[s].length;
				for (int k = 0; k < dim; k++)
				{
					axis_data[k] = (int)((double)(population[speciesInfo[s].species_seed_index][k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
				}
				RecordRevisiting_NodeSearch(axis_data, dim, &(*cur_GA).NRS_Info.Solution_Tree, &seed_node);

				//构建local
				bool canTrain = true;
				int seed_node_id = seed_node->ID_Self;
				help = seed_node;
				if (canTrain)
				{
					vector<Cluster_Node*>N;
					vector<int> had;
					count++;
					Trset.clear();
					TrsetFit.clear();
					//setTrainSet_V3(leafs, L, help, dim, Trset, TrsetFit, seed_node_id);
					for (int i = species_begin_index; i < (species_begin_index + species_length); i++)
					{
						for (int k = 0; k < dim; k++)
						{
							axis_data[k] = (int)((double)(population[i][k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
						}
						RecordRevisiting_NodeSearch(axis_data, dim, &(*cur_GA).NRS_Info.Solution_Tree, &cur_node);

						while (true)
						{
							for (int kk = 0; kk < had.size(); kk++)
							{
								if (had[kk] == cur_node->ID_Self)
									break;
							}
							N.push_back(cur_node);
							had.push_back(cur_node->ID_Self);
							break;
						}
					}

					setTrainSet_V4(had, N, leafs, L, help, dim, Trset, TrsetFit, seed_node_id);

					if (need_print)
					{
						cout << "------local model-------" << endl;
						for (int print = 0; print < dim; print++)
						{
							cout << population[speciesInfo[s].species_seed_index][print] << "    ";
						}
						cout << results[speciesInfo[s].species_seed_index] << endl;
						cout << "the train set:" << endl;
						for (int test = 0; test < Trset.size(); test++)
						{
							for (int print = 0; print < dim; print++)
							{
								cout << Trset[test][print] << "    ";
							}

							cout << TrsetFit[test] << endl;
						}
					}

					double minB, maxB;
					LB_local.clear(); UB_local.clear();
					for (int k = 0; k < dim; k++)
					{
						minB = Trset[0][k]; maxB = Trset[0][k];
						for (int kk = 0; kk < Trset.size(); kk++)
						{
							if (Trset[kk][k] > maxB)
								maxB = Trset[kk][k];
							if (Trset[kk][k] < minB)
								minB = Trset[kk][k];
						}
						LB_local.push_back(minB);
						UB_local.push_back(maxB);
					}

					seed_node->rb = new RBFNetwork(dim, Trset, TrsetFit);
					seed_node->rb->training(Trset.size(), 0.1, 100, false);
					seed_node->rb->LB.assign(LB_local.begin(), LB_local.end());
					seed_node->rb->UB.assign(UB_local.begin(), UB_local.end());
					seed_node->rb->bestData.clear();
					seed_node->rbTrained = true;

					for (int k = 0; k < dim; k++)
					{
						seed_node->rb->bestData.push_back(population[speciesInfo[s].species_seed_index][k]);
					}
					if (need_print)
					{
						for (int k = 0; k < dim; k++)
						{
							cout << seed_node->rb->LB[k] << "   ";
						}
						cout << endl;
						for (int k = 0; k < dim; k++)
						{
							cout << seed_node->rb->UB[k] << "   ";
						}
						cout << endl;
					}	//为了接下来的寻找对应model
					seed_node->rbIsHere = true;
				}
			}
		}
	}
}

void Species_Form(Species_Info* speciesInfo,
	double** population, double** population_new, double* results, double* individual_trial,
	double* individual_best, double& individual_best_result, double* UBound, double* LBound,
	int population_size, int neighbor_size, double F, double CR, int dim, int& Fes, CEC2013* pFunc,
	boost::mt19937& generator, double** species, double* species_results,
	std::vector<std::vector<double> >& archive, std::vector<double>& fitnessArchive, double& maxFitness,
	double* mutated_Chromosome, vector<Selection_Strategy>& Leaf_Vector,
	NonRevisiting_GA* cur_GA, int axis_range, const double& radius)
{
	vector<Cluster_Node*>leafs;

	int r1, r2, r3;
	int species_num = population_size / neighbor_size;
	vector<NewType> FitnessVec;
	NewType nType;
	vector<NewType> distVec;//记录各个个体和seed距离
	int* SelectionFlag = new int[population_size];//记录个体是否被归入某niche， 0为为输入任何niche，1为已有所属
	memset(SelectionFlag, 0, sizeof(int) * population_size);

	double* population_new_results = new double[population_size];

	int species_seed_index;
	double species_seed_fitness;
	int min_dist_index;
	int pos;
	int species_current_size = 0;

	//为实现随机选取population中species_num个个体去成为seeds
	vector<int> pop_index(population_size);//记录population的序数
	for (int i = 0; i < population_size; i++)
	{
		pop_index[i] = i;
	}
	random_shuffle(pop_index.begin(), pop_index.end());//重新打乱pop_index

	// 1. form species
	for (int s = 0; s < species_num; s++)
	{

		speciesInfo[s].beginIndex = s * neighbor_size;//记录的是在species中的起始位置

		speciesInfo[s].length = neighbor_size;

		species_current_size += speciesInfo[s].length;//记录已经被分类的个体数目
		if (population_size - species_current_size < neighbor_size)
			speciesInfo[s].length += population_size - species_current_size;

		int index;
		//找一个未被归入任何niche的个体作为seed
		for (index = 0; index < population_size; index++)
		{
			if (SelectionFlag[pop_index[index]] == 0)
				break;
		}
		species_seed_index = pop_index[index];
		species_seed_fitness = results[pop_index[index]];
		speciesInfo[s].species_seed_fitness = species_seed_fitness;

		//计算未被归入任何niche的个体与本niche的seed之间的距离
		distVec.clear();
		for (int i = 0; i < population_size; i++)
		{
			if (SelectionFlag[pop_index[i]] == 0)
			{
				nType.data = Distance(population[pop_index[i]], population[species_seed_index], dim);
				nType.id = pop_index[i];
				distVec.push_back(nType);
			}
		}
		sort(distVec.begin(), distVec.end(), Compare_NewType_Asc);//升序排列
		pos = speciesInfo[s].beginIndex;
		//new int[] 是创建一个int型数组，数组大小是在[]中指定
		speciesInfo[s].index = new int[speciesInfo[s].length];
		for (int i = 0; i < speciesInfo[s].length; i++, pos++)
		{
			memcpy(species[pos], population[distVec[i].id], sizeof(double) * dim);
			species_results[pos] = results[distVec[i].id];
			speciesInfo[s].index[i] = distVec[i].id;
			SelectionFlag[distVec[i].id] = 1;
		}
	}

	for (int i = 0; i < population_size; i++)
	{
		memcpy(population[i], species[i], sizeof(double) * dim);
	}
	memcpy(results, species_results, sizeof(double) * population_size);
	
	
}


//version for BSP-SMs-NEA
void Species_Form_V2(std::vector<individual_fitness> &seeds, std::vector<int>& seeds_index,
	Species_Info* speciesInfo,
	double** population, double** population_new, double* results, double* individual_trial,
	double* individual_best, double& individual_best_result, double* UBound, double* LBound,
	int population_size, int neighbor_size, double F, double CR, int dim, int& Fes, CEC2013* pFunc,
	boost::mt19937& generator, double** species, double* species_results,
	std::vector<std::vector<double> >& archive, std::vector<double>& fitnessArchive, double& maxFitness,
	double* mutated_Chromosome, vector<Selection_Strategy>& Leaf_Vector,
	NonRevisiting_GA* cur_GA, int axis_range, const double& radius)
{
	bool need_print = false;

	int species_num = population_size / neighbor_size;
	vector<NewType> FitnessVec;
	NewType nType;
	vector<NewType> sortVec;
	vector<NewType> disVec;//记录各个个体和seed距离
	int* SelectionFlag = new int[population_size];//记录个体是否被归入某niche， 0为为输入任何niche，1为已有所属
	memset(SelectionFlag, 0, sizeof(int) * population_size);

	double* population_new_results = new double[population_size];

	int species_seed_index;
	double species_seed_fitness;
	int min_dist_index;
	int pos;
	int species_current_size = 0;
	individual_fitness t;t.in.assign(dim, 0);

	seeds.clear(); seeds_index.clear();
	sortVec.clear();
	for (int i = 0; i < population_size; i++)
	{	
		nType.data = results[i];
		nType.id = i;
		sortVec.push_back(nType);
	}
	sort(sortVec.begin(), sortVec.end(), Compare_NewType_Des);//降序排列
	// 1. form species
	for (int s = 0; s < species_num; s++)
	{

		speciesInfo[s].beginIndex = s * neighbor_size;//记录的是在species中的起始位置
		seeds_index.push_back(speciesInfo[s].beginIndex);

		speciesInfo[s].length = neighbor_size;

		speciesInfo[s].isUnchange = false;

		species_current_size += speciesInfo[s].length;//记录已经被分类的个体数目
		if (population_size - species_current_size < neighbor_size)
			speciesInfo[s].length += population_size - species_current_size;

		int index;
		//找一个未被归入任何niche的个体作为seed
		for (index = 0; index < population_size; index++)
		{
			if (SelectionFlag[sortVec[index].id] == 0)
				break;
		}
		species_seed_index = sortVec[index].id;
		species_seed_fitness = sortVec[index].data;
		speciesInfo[s].species_seed_fitness = species_seed_fitness;
		for (int k = 0; k < dim; k++)
		{
			t.in[k] = population[species_seed_index][k];
		}
		t.fit = results[species_seed_index];
		seeds.push_back(t);
		//seeds_index.push_back(species_seed_index);

		
		//计算未被归入任何niche的个体与本niche的seed之间的距离
		disVec.clear();
		for (int i = 0; i < population_size; i++)
		{
			if (SelectionFlag[i] == 0)
			{
				nType.data = Distance(population[i], population[species_seed_index], dim);
				nType.id = i;
				disVec.push_back(nType);
			}
		}
		sort(disVec.begin(), disVec.end(), Compare_NewType_Asc);//升序排列

		pos = speciesInfo[s].beginIndex;
		speciesInfo[s].species_seed_index = speciesInfo[s].beginIndex;
		//new int[] 是创建一个int型数组，数组大小是在[]中指定
		speciesInfo[s].index = new int[speciesInfo[s].length];
		if(need_print)
			cout << "   species   " << endl;
		for (int i = 0; i < speciesInfo[s].length; i++, pos++)
		{
			memcpy(species[pos], population[disVec[i].id], sizeof(double) * dim);
			species_results[pos] = results[disVec[i].id];
			speciesInfo[s].index[i] = pos;
			SelectionFlag[disVec[i].id] = 1;
			
			if (need_print)
			{
				for (int print = 0; print < dim; print++)
				{
					cout << population[disVec[i].id][print] << "    ";
				}
				cout << results[disVec[i].id] << endl;
			}
		}
	}
	for (int i = 0; i < population_size; i++)
	{
		memcpy(population[i], species[i], sizeof(double) * dim);
	}
	memcpy(results, species_results, sizeof(double) * population_size);
/*
	cout << "--------------------seeds---------------------" << endl;
	for (int i = 0; i < seeds.size(); i++)
	{
		for (int print = 0; print < dim; print++)
		{
			cout << seeds[i].in[print] << "    ";
		}
		//cout << endl;
		cout << fixed << setprecision(6) << seeds[i].fit << endl;
		//cout << seeds[i].fit << endl;
	}
	cout << "--------------------------------------------" << endl;
*/

}



void Niche_EA(
	std::vector<std::vector<double> >& database, std::vector<double>& databaseArchive,
	struct Species_Info* speciesInfo,
	double** population, double** population_new, double* results, double* individual_trial,
	double* individual_best, double& individual_best_result, double* UBound, double* LBound,
	int population_size, int neighbor_size, double F, double CR, int dim, int& Fes, CEC2013* pFunc,
	boost::mt19937& generator, double** species, double* species_results,
	std::vector<std::vector<double> >& archive, std::vector<double>& fitnessArchive, double& maxFitness,
	double* mutated_Chromosome, vector<Selection_Strategy>& Leaf_Vector,
	NonRevisiting_GA* cur_GA, int axis_range, const double& radius)
{
	vector<double> indiv(dim);
	indiv.assign(dim, 0);
	double* axis_data = new double[dim];

	int new_node = 0;
	// DE
	int species_num = population_size / neighbor_size;
	int r1, r2, r3;

	boost::uniform_real<> uniform_real_generate_u(0.0, 1.0);
	boost::variate_generator< boost::mt19937&, boost::uniform_real<> > random_real_num_u(generator, uniform_real_generate_u);
	//变异交叉
	for (int s = 0; s < species_num; s++)
	{
		int species_begin_index = speciesInfo[s].beginIndex;
		int species_length = speciesInfo[s].length;
		for (int i = species_begin_index; i < (species_begin_index + species_length); i++)
		{//对种群中每个个体进行DE
			do {
				r1 = (int)(random_real_num_u() * species_length) + species_begin_index;
			} while (r1 == i);
			do {
				r2 = (int)(random_real_num_u() * species_length) + species_begin_index;
			} while (r2 == i || r2 == r1);
			do {
				r3 = (int)(random_real_num_u() * species_length) + species_begin_index;
			} while (r3 == i || r3 == r2 || r3 == r1);

			int n = (int)(random_real_num_u() * dim);//任选一个维度
			for (int L = 0; L < dim; L++)
			{
				if (random_real_num_u() < CR || L == (dim - 1))
					individual_trial[n] = population[r1][n] + F * (population[r2][n] - population[r3][n]);
				else
					individual_trial[n] = population[i][n];
				n = (n + 1) % dim;
			}
			// Check boundaries and correct
			for (int j = 0; j < dim; j++)
			{
				if (individual_trial[j] < LBound[j])
					individual_trial[j] = LBound[j];
				else
					if (individual_trial[j] > UBound[j])
						individual_trial[j] = UBound[j];
			}
			//cout << individual_trial[0] << endl;
			/*double tmpFitness = Fitness(individual_trial, Fes, pFunc);
			memcpy(species[i], individual_trial, sizeof(double) * dim);
			species_results[i] = tmpFitness;*/
			for (int k = 0; k < dim; k++)
			{
				axis_data[k] = (int)((double)(individual_trial[k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
			}
			//cout << individual_trial[0] << endl;
			bool ifRFE = false;
			double RFitness = VisitStrateg_Record_V3(Fes,pFunc,
				ifRFE, generator, individual_trial,
				axis_data,  i,
				&(*cur_GA), &(*cur_GA).NRS_Info.Solution_Tree.Current_ID, (*cur_GA).NRS_Info.Solution_Tree.cur_Interval, Leaf_Vector);
			
			//对RFE过的个体进行处理
			if (ifRFE)
			{
				int vv;
				if (RFitness > results[i])
				{
					memcpy(population[i], individual_trial, sizeof(double) * dim);
					results[i] = RFitness;
				}
				if (RFitness > individual_best_result)
				{
					for (vv = 0; vv < dim; vv++)
					{
						individual_best[vv] = individual_trial[vv];
					}
					individual_best_result = RFitness;
				}
				for (vv = 0; vv < dim; vv++)
				{
					indiv[vv] = individual_trial[vv];
				}
				database.push_back(indiv);
				databaseArchive.push_back(RFitness);

			}

		
		}
	}

}
	//version for BSP-SMs-NEA
	void Niche_EA_V2(
		std::vector<std::vector<double> >& database, std::vector<double>& databaseArchive,
		struct Species_Info* speciesInfo,
		double** population, double** population_new, double* results, double* individual_trial,
		double* individual_best, double& individual_best_result, double* UBound, double* LBound,
		int population_size, int neighbor_size, double F, double CR, int dim, int& Fes, CEC2013* pFunc,
		boost::mt19937& generator, double** species, double* species_results,
		std::vector<std::vector<double> >& archive, std::vector<double>& fitnessArchive, double& maxFitness,
		double* mutated_Chromosome, vector<Selection_Strategy>& Leaf_Vector,
		NonRevisiting_GA* cur_GA, int axis_range, const double& radius)
	{
		bool need_print = false;

		vector<double> indiv(dim);
		indiv.assign(dim, 0);
		double* axis_data = new double[dim];

		int new_node = 0;
		// DE
		int species_num = population_size / neighbor_size;
		int r1, r2, r3;

		
		int tr;
		vector<NewType> rbFitVec;
		NewType nType;
		RBFNetwork* rb;
		RBFNetwork* grb = (*cur_GA).NRS_Info.Solution_Tree.Root->rb;
		struct individual_fitness t;
		t.in.assign(dim, 0);
		int trial_num = 100;
		vector<datapoint>trial;
		vector<double>trial_fit;

		vector<double>LB_local;
		vector<double>UB_local;

		boost::uniform_real<> uniform_real_generate_u(0.0, 1.0);
		boost::variate_generator< boost::mt19937&, boost::uniform_real<> > random_real_num_u(generator, uniform_real_generate_u);
		//变异交叉
		//vector<double>frb, fgrb, fsum,real;
		
		int count = 0;
		int niche_count = 0;

		for (int s = 0; s < species_num; s++)
		{
			niche_count = 0;

			LB_local.clear();
			UB_local.clear();
			int species_begin_index = speciesInfo[s].beginIndex;
			int species_length = speciesInfo[s].length;

			for (int k = 0; k < dim; k++)
			{
				axis_data[k] = (int)((double)(population[speciesInfo[s].species_seed_index][k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
			}
			rb = FindRB2( axis_data, dim, &(*cur_GA).NRS_Info);
		/*	for (int k = 0; k < dim; k++)
			{
				//double a = min(rb->LB[k], (population[speciesInfo[s].species_seed_index][k] - 0.025 * (UBound[k] - LBound[k])));
				double lo = max(LBound[k],(population[speciesInfo[s].species_seed_index][k] - 0.025 * (UBound[k] - LBound[k])));
				double b = min(rb->UB[k], (population[speciesInfo[s].species_seed_index][k] + 0.025 * (UBound[k] - LBound[k])));
				double up = min(UBound[k],(population[speciesInfo[s].species_seed_index][k] + 0.025 * (UBound[k] - LBound[k])));
				LB_local.push_back(lo);
				UB_local.push_back(up);
			}*/

	/*		for (int dd = 0; dd < dim; dd++)
			{
				cout << rb->LB[dd] << "   "<< rb->UB[dd]<<endl;
			}*/
				
			
			LB_local.assign(rb->LB.begin(), rb->LB.end());
			UB_local.assign(rb->UB.begin(), rb->UB.end());
			if (need_print)
			{
				cout << "----------model LB   UB-------------" << endl;
				for (int k = 0; k < dim; k++)
				{
					cout << LB_local[k] << "   ";
				}
				cout << endl;
				for (int k = 0; k < dim; k++)
				{
					cout << UB_local[k] << "   ";
				}
				cout << endl;
			}

			for (int i = species_begin_index; i < (species_begin_index + species_length); i++)
			{
				//对种群中每个个体进行DE
				if(s==0)
				if (need_print)
				{
					cout << "----------DE-------------" << endl;
					cout << "the mother is  ";
					for (int print = 0; print < dim; print++)
					{
						cout << population[i][print] << "    ";
					}
					cout << results[i] << endl;
				}
		
				/*找每个个体的rbf model
				for (int k = 0; k < dim; k++)
				{
					axis_data[k] = (int)((double)(population[i][k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
				}
				rb = FindRB(population[i], axis_data,dim, &(*cur_GA).NRS_Info);*/
				trial.clear(); trial_fit.clear();
				for (tr = 0;tr<trial_num;tr++)
				{
					do {
						r1 = (int)(random_real_num_u() * species_length) + species_begin_index;
					} while (r1 == i);
						do {
						r2 = (int)(random_real_num_u() * species_length) + species_begin_index;
					} while (r2 == i || r2 == r1);
					do {
						r3 = (int)(random_real_num_u() * species_length) + species_begin_index;
					} while (r3 == i || r3 == r2 || r3 == r1);

					int n = (int)(random_real_num_u() * dim);//任选一个维度
					for (int L = 0; L < dim; L++)
					{
						if (random_real_num_u() < CR || L == (dim - 1))
							individual_trial[n] = population[r1][n] + F * (population[r2][n] - population[r3][n]);
						else
							individual_trial[n] = population[i][n];						
						n = (n + 1) % dim;
					}
					// Check boundaries and correct
					
		
					for (int j = 0; j < dim; j++)
					{
						if (individual_trial[j] < LBound[j])
							individual_trial[j] = LBound[j];
						else
							if (individual_trial[j] > UBound[j])
								individual_trial[j] = UBound[j];
					}
					/*找每个trial individial的rbf model
					for (int k = 0; k < dim; k++)
					{
						axis_data[k] = (int)((double)(individual_trial[k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
					}
					rb = FindRB(individual_trial, axis_data, dim, &(*cur_GA).NRS_Info);*/

					for (int j = 0; j < dim; j++)
					{
						t.in[j] = individual_trial[j];
					}
					trial.push_back(t.in);									
					
					double rbfit = rb->predictValue(t.in);
					//double grbfit = grb->predictValue(t.in);
					//double sumgrbfit = (rbfit + grbfit) / 2;
					//trial_fit.push_back( (rbfit + grbfit) / 2);
					trial_fit.push_back(rbfit);

				//	if(s==0)
					if (need_print)
					{
						double tFitness = Fitness(individual_trial, Fes, pFunc);
			
						cout << "the child is  ";
						for (int print = 0; print < dim; print++)
						{
							cout << t.in[print] << "    ";
						}
					
						cout << "   rb:" << rbfit 
							//<< "    grb:" << grbfit
							//<< "    sumrb:" << trial_fit[tr]
							<<"     real:"<< tFitness<< endl;
					}
					
				}
				
				rbFitVec.clear();
				for (int j = 0;j < trial_num; j++)
				{
					
					nType.data = trial_fit[j];
					nType.id = j;
					rbFitVec.push_back(nType);
					
				}
				sort(rbFitVec.begin(), rbFitVec.end(), Compare_NewType_Des);//降序排列
				for (int fi = 0; fi < dim; fi++)
				{
					individual_trial[fi] = trial[rbFitVec[0].id][fi];
				}
				
				double RFitness = Fitness(individual_trial, Fes, pFunc);
				if (RFitness > results[i])
				{
					memcpy(population[i], individual_trial, sizeof(double) * dim);
					results[i] = RFitness;
					count++;

					niche_count++;
					
					if (need_print)
					{
						cout << "!!!!!the winner is  ";
						for (int print = 0; print < dim; print++)
						{
							cout << population[i][print] << "    ";
						}
						cout << results[i] << endl;
					}				
				}
			}
		}	
	}

	void Niche_EA_V3(
		std::vector<std::vector<double> >& database, std::vector<double>& databaseArchive,
		struct Species_Info* speciesInfo,
		double** population, double** population_new, double* results, double* individual_trial,
		double* individual_best, double& individual_best_result, double* UBound, double* LBound,
		int population_size, int neighbor_size, double F, double CR, int dim, int& Fes, CEC2013* pFunc,
		boost::mt19937& generator, double** species, double* species_results,
		std::vector<std::vector<double> >& archive, std::vector<double>& fitnessArchive, double& maxFitness,
		double* mutated_Chromosome, vector<Selection_Strategy>& Leaf_Vector,
		NonRevisiting_GA* cur_GA, int axis_range, const double& radius)
	{
		bool need_print = false;

		vector<double> indiv(dim);
		indiv.assign(dim, 0);
		double* axis_data = new double[dim];

		int new_node = 0;
		// DE
		int species_num = population_size / neighbor_size;
		int r1, r2, r3;


		int tr;
		vector<NewType> rbFitVec;
		NewType nType;
		RBFNetwork* rb;
		RBFNetwork* grb = (*cur_GA).NRS_Info.Solution_Tree.Root->rb;
		struct individual_fitness t;
		t.in.assign(dim, 0);
		int trial_num = 100;
		vector<datapoint>trial;
		vector<double>trial_fit;

		vector<double>LB_local;
		vector<double>UB_local;

		boost::uniform_real<> uniform_real_generate_u(0.0, 1.0);
		boost::variate_generator< boost::mt19937&, boost::uniform_real<> > random_real_num_u(generator, uniform_real_generate_u);
		//变异交叉

		int count = 0;
		int niche_count = 0;

		for (int s = 0; s < 5; s++)
		{
			niche_count = 0;

			LB_local.clear();
			UB_local.clear();
			int species_begin_index = speciesInfo[s].beginIndex;
			int species_length = speciesInfo[s].length;

			//找seed的rbf model
			for (int k = 0; k < dim; k++)
			{
				axis_data[k] = (int)((double)(population[speciesInfo[s].species_seed_index][k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
			}
			rb = FindRB2( axis_data, dim, &(*cur_GA).NRS_Info);
			
			for (int dd = 0; dd < dim; dd++)
			{
				cout << rb->LB[dd] << "   " << rb->UB[dd] << endl;
			}

			LB_local.assign(rb->LB.begin(), rb->LB.end());
			UB_local.assign(rb->UB.begin(), rb->UB.end());
			if (need_print)
			{
				cout << "----------model LB   UB-------------" << endl;
				for (int k = 0; k < dim; k++)
				{
					cout << LB_local[k] << "   ";
				}
				cout << endl;
				for (int k = 0; k < dim; k++)
				{
					cout << UB_local[k] << "   ";
				}
				cout << endl;
			}

			for (int i = species_begin_index; i < (species_begin_index + species_length); i++)
			{
				//对种群中每个个体进行DE
				if (need_print)
				{
					cout << "----------DE-------------" << endl;
					cout << "the mother is  ";
					for (int print = 0; print < dim; print++)
					{
						cout << population[i][print] << "    ";
					}
					cout << results[i] << endl;
				}

				trial.clear(); trial_fit.clear();
				for (tr = 0; tr < trial_num; tr++)
				{
					do {
						r1 = (int)(random_real_num_u() * species_length) + species_begin_index;
					} while (r1 == i);
					do {
						r2 = (int)(random_real_num_u() * species_length) + species_begin_index;
					} while (r2 == i || r2 == r1);
					do {
						r3 = (int)(random_real_num_u() * species_length) + species_begin_index;
					} while (r3 == i || r3 == r2 || r3 == r1);

					int n = (int)(random_real_num_u() * dim);//任选一个维度
					for (int L = 0; L < dim; L++)
					{
						if (random_real_num_u() < CR || L == (dim - 1))
							individual_trial[n] = population[r1][n] + F * (population[r2][n] - population[r3][n]);
						else
							individual_trial[n] = population[i][n];
						n = (n + 1) % dim;
					}
					// Check boundaries and correct

					for (int j = 0; j < dim; j++)
					{
						if (individual_trial[j] < LB_local[j] || individual_trial[j] > UB_local[j])
							individual_trial[j] = random_real_num_u() * (UB_local[j] - LB_local[j]) + LB_local[j];
					}

					for (int j = 0; j < dim; j++)
					{
						t.in[j] = individual_trial[j];
					}
					trial.push_back(t.in);

					double rbfit = rb->predictValue(t.in);
					trial_fit.push_back(rbfit);
					if (need_print)
					{
						double tFitness = Fitness(individual_trial, Fes, pFunc);

						cout << "the child is  ";
						for (int print = 0; print < dim; print++)
						{
							cout << t.in[print] << "    ";
						}

						cout << "   rb:" << rbfit
							<< "     real:" << tFitness << endl;
					}

				}

				rbFitVec.clear();
				for (int j = 0; j < trial_num; j++)
				{

					nType.data = trial_fit[j];
					nType.id = j;
					rbFitVec.push_back(nType);

				}
				sort(rbFitVec.begin(), rbFitVec.end(), Compare_NewType_Des);//降序排列
				for (int fi = 0; fi < dim; fi++)
				{
					individual_trial[fi] = trial[rbFitVec[0].id][fi];
				}

				double RFitness = Fitness(individual_trial, Fes, pFunc);
				if (RFitness > results[i])
				{
					memcpy(population[i], individual_trial, sizeof(double) * dim);
					results[i] = RFitness;
					count++;

					niche_count++;

					if (need_print)
					{
						cout << "!!!!!the winner is  ";
						for (int print = 0; print < dim; print++)
						{
							cout << population[i][print] << "    ";
						}
						cout << results[i] << endl;
					}

				}
			}
			cout << "the " << s << "   niche count is  " << niche_count << endl;
		}
		cout << "成功进化率：  " << count << endl;
	}



	void NicheMaintenance(
		std::vector<std::vector<double> >& database, std::vector<double>& databaseArchive,
		double** population, double** population_new, double* population_result, double* individual_trial,
		double* individual_best, double& individual_best_result, double* UBound, double* LBound,
		int population_size, int m, double F, double CR, int dim, int& Fes, CEC2013* pFunc,
		boost::mt19937& generator, double** species, double* species_results,
		std::vector<std::vector<double> >& archive, std::vector<double>& fitnessArchive, double& maxFitness,
		double* mutated_Chromosome, vector<Selection_Strategy>& Leaf_Vector,
		NonRevisiting_GA* cur_GA, int axis_range, const double& inner_radius, const double& inter_radius)
	{
		int vv;
		vector<double> indiv(dim);
		indiv.assign(dim, 0);

		double Dist_inner_cluster = inner_radius;
		double Dist_inter_cluster = inter_radius;
		int strategy;
		double radius = 0.0;
		int visitTimes = 0;
		int best_Archive_Index;
		int group_num = population_size / m;
		int randIndex;
		double dist;
		double mean_dist = 0.0;
		//double Cur_Chromosome_Fitness;

		Species_Info2* species_info = new Species_Info2[group_num];
		double* tmp_individual = new double[dim];
		vector<int> not_convergen_index;

		//种群初始化并检查各个种群有没有收敛
		int pos = 0;
		for (int s = 0; s < group_num; s++)
		{
			species_info[s].beginIndex = pos;
			species_info[s].length = m;
			species_info[s].center_pos = new double[dim];
			species_info[s].overlap_index = -1;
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

				if (i == pos || population_result[i] > species_info[s].best_fitness)
				{
					species_info[s].best_fitness = population_result[i];
					species_info[s].best_index = i;
				}
			}	//	for (int i = pos; i < pos + species_info[s].length; i++)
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
				species_info[s].isConvergence = false;
				species_info[s].isReInitialize = false;
				//			not_convergen_index.push_back(s);
			}
		}	//for (int s = 0; s < group_num; s++)

		//将每个种群中的最优秀个体存储起来，降序排列
		vector<NewType> fitness_vec; // group index, min dist
		NewType nt;
		for (int s = 0; s < group_num; s++)
		{
			nt.id = s;
			nt.data = species_info[s].best_fitness;
			fitness_vec.push_back(nt);
		}
		sort(fitness_vec.begin(), fitness_vec.end(), Compare_NewType_Des);


		// calculate min dist
		int better_counts, middle_counts, worse_counts;
		better_counts = middle_counts = worse_counts = 0;
		int pos_seed, pos_ind;
		for (int s = 0; s < group_num - 1; s++)
		{
			pos_seed = fitness_vec[s].id;
			for (int ss = s + 1; ss < group_num; ss++)
			{
				pos_ind = fitness_vec[ss].id;
				if (species_info[pos_ind].isReInitialize == true)//发现该niche内部收敛
					continue;

				dist = Distance(species_info[pos_seed].center_pos, species_info[pos_ind].center_pos, dim);
				if (dist > Dist_inter_cluster)//没有重叠
					continue;

				//找valley
				//找两个niche的最有个体的中间个体
				for (int j = 0; j < dim; j++)
				{
					tmp_individual[j] = (population[species_info[pos_seed].best_index][j]
						+ population[species_info[pos_ind].best_index][j]) / 2.0;
				}
				double tmp_fitness = Fitness(tmp_individual, Fes, pFunc);
	
				if (tmp_fitness > individual_best_result)
				{
					for (vv = 0; vv < dim; vv++)
					{
						individual_best[vv] = tmp_individual[vv];
					}
					individual_best_result = tmp_fitness;
				}
				for (vv = 0; vv < dim; vv++)
				{
					indiv[vv] = tmp_individual[vv];
				}
				database.push_back(indiv);
				databaseArchive.push_back(tmp_fitness);

				if (tmp_fitness >= species_info[pos_seed].best_fitness)
				{//y高于p,q

					int worstIndex = pos = species_info[pos_seed].beginIndex;
					//找到result最差的那个index为worstIndex，用tmp_individual替换worst的那个
					for (int k = pos + 1; k < pos + species_info[pos_seed].length; k++)
					{
						worstIndex = population_result[k] < population_result[worstIndex] ? k : worstIndex;
					}
					memcpy(population[worstIndex], tmp_individual, sizeof(double) * dim);
					population_result[worstIndex] = tmp_fitness;

					species_info[pos_seed].best_fitness = tmp_fitness;
					species_info[pos_seed].best_index = worstIndex;

					species_info[pos_ind].isReInitialize = true;

					better_counts++;
					BetterCounts++;
				}
				else if (tmp_fitness < species_info[pos_ind].best_fitness)//谷
				{//存在谷
					int worstIndex = pos = species_info[pos_ind].beginIndex;
					for (int k = pos + 1; k < pos + species_info[pos_ind].length; k++)
					{
						worstIndex = population_result[k] < population_result[worstIndex] ? k : worstIndex;
					}
					if (tmp_fitness > population_result[worstIndex])
					{
						memcpy(population[worstIndex], tmp_individual, sizeof(double) * dim);
						population_result[worstIndex] = tmp_fitness;
					}
					worse_counts++;
					WorseCounts++;
				}
				else
				{//y高于q,低于p 
					int worstIndex = pos = species_info[pos_seed].beginIndex;
					for (int k = pos + 1; k < pos + species_info[pos_seed].length; k++)
					{
						worstIndex = population_result[k] < population_result[worstIndex] ? k : worstIndex;
					}
					memcpy(population[worstIndex], tmp_individual, sizeof(double) * dim);
					population_result[worstIndex] = tmp_fitness;

					species_info[pos_ind].best_fitness = tmp_fitness;
					species_info[pos_ind].best_index = worstIndex;

					species_info[pos_ind].isReInitialize = true;

					MiddleCounts++;
					middle_counts++;
				}
			}
		}
		double mutation_ratio;
		//record 用更新后的种群更新E-BSP
		for (int i = 0; i < population_size; i++)
		{
			//Cur_Chromosome_Fitness = population_result[j];
			for (int k = 0; k < dim; k++)
			{
				(*cur_GA).GA_Info.cur_Population[i][k] = (int)((double)(population[i][k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
			}

			/*
			VisitStrateg_Record((*cur_GA).GA_Info.cur_Population[i], population_result[i], i,
				cur_GA, &(*cur_GA).NRS_Info.Solution_Tree.Current_ID, (*cur_GA).NRS_Info.Solution_Tree.cur_Interval, Leaf_Vector);
			*/
			bool ifRFE = true;
			VisitStrateg_Record_V2(ifRFE, generator, population[i],
				(*cur_GA).GA_Info.cur_Population[i], population_result[i], i,
				cur_GA, &(*cur_GA).NRS_Info.Solution_Tree.Current_ID, (*cur_GA).NRS_Info.Solution_Tree.cur_Interval, Leaf_Vector);
		}

		for (int s = 0; s < group_num; s++)
		{//对低效niche进行reinitialize
			if (species_info[s].isReInitialize != true)
				continue;
			pos = species_info[s].beginIndex;

			Converge_Times++;
			best_Archive_Index = pos;
			//找到本种群中的最优fitness对应的个体
			for (int i = pos + 1; i < pos + species_info[s].length; i++)
			{
				best_Archive_Index = population_result[i] > population_result[best_Archive_Index] ? i : best_Archive_Index;
			}
			//将本种群目前最优的个体存入archive里
			Archive(population[best_Archive_Index], population_result[best_Archive_Index], archive, fitnessArchive, maxFitness, dim, radius);

			double* trial = new double[dim];
			for (int i = pos; i < pos + species_info[s].length; i++)
			{//对需要reinitialization的niche中的每个个体都要reintialization
				strategy = VisitStrategy_Reintialization((*cur_GA).GA_Info.cur_Population[i], mutated_Chromosome,
					visitTimes, i, cur_GA, axis_range, dim,
					LBound, UBound, generator, Leaf_Vector, mutation_ratio, Fes, pFunc->get_maxfes());
				for (int k = 0; k < dim; k++)
				{
					trial[k] = mutated_Chromosome[k] / (double)(axis_range - 1) * (UBound[k] - LBound[k]) + LBound[k];
					if (trial[k] < LBound[k])
						trial[k] = LBound[k];
					if (trial[k] > UBound[k])
						trial[k] = UBound[k];
				}
				//population_result[i] = Fitness(population[i], Fes, pFunc);
				//After Mutate
				//VisitStrateg_Record((*cur_GA).GA_Info.cur_Population[i], population_result[i], i,
				//	cur_GA, &(*cur_GA).NRS_Info.Solution_Tree.Current_ID, (*cur_GA).NRS_Info.Solution_Tree.cur_Interval, Leaf_Vector);
				
				for (int k = 0; k < dim; k++)
				{
					(*cur_GA).GA_Info.cur_Population[i][k] = (int)((double)(trial[k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
				}
				bool ifRFE = false;
				double RFitness = VisitStrateg_Record_V3(Fes, pFunc,
					ifRFE, generator, trial,
					(*cur_GA).GA_Info.cur_Population[i], i,
					&(*cur_GA), &(*cur_GA).NRS_Info.Solution_Tree.Current_ID, (*cur_GA).NRS_Info.Solution_Tree.cur_Interval, Leaf_Vector);

				//对RFE过的个体进行处理
				
				if (ifRFE)
				{
					if (RFitness > population_result[i])
					{
						memcpy(population[i], trial, sizeof(double) * dim);
						population_result[i] = RFitness;
					}
					if (RFitness > individual_best_result)
					{
						for (vv = 0; vv < dim; vv++)
						{
							individual_best[vv] = trial[vv];
						}
						individual_best_result = RFitness;
					}
					
					for (vv = 0; vv < dim; vv++)
					{
						indiv[vv] = trial[vv];
					}
					database.push_back(indiv);
					databaseArchive.push_back(RFitness);

				}
			
			}
		}
		
		for (int i = 0; i < group_num; i++)
			delete[]species_info[i].center_pos;
		delete[]species_info;
		delete[]tmp_individual;
	}


	//version for BSP-SMs-NEA
	void NicheMaintenance_V2(std::vector<individual_fitness>& convergence,
		std::vector<std::vector<double> >& database, std::vector<double>& databaseArchive,
		double** population, double** population_new, double* population_result, double* individual_trial,
		double* individual_best, double& individual_best_result, double* UBound, double* LBound,
		int population_size, int m, double F, double CR, int dim, int& Fes, CEC2013* pFunc,
		boost::mt19937& generator, double** species, double* species_results,
		std::vector<std::vector<double> >& archive, std::vector<double>& fitnessArchive, double& maxFitness,
		double* mutated_Chromosome, vector<Selection_Strategy>& Leaf_Vector,
		NonRevisiting_GA* cur_GA, int axis_range, const double& inner_radius, const double& inter_radius)
	{
		individual_fitness help; help.in.assign(dim, 0);
		int vv;
		vector<double> indiv(dim);
		indiv.assign(dim, 0);

		double Dist_inner_cluster = inner_radius;
		double Dist_inter_cluster = inter_radius;
		int strategy;
		double radius = 0.0;
		int visitTimes = 0;
		int best_Archive_Index;
		int group_num = population_size / m;
		int randIndex;
		double dist;
		double mean_dist = 0.0;
		//double Cur_Chromosome_Fitness;

		Species_Info2* species_info = new Species_Info2[group_num];
		double* tmp_individual = new double[dim];
		vector<int> not_convergen_index;
		int pos = 0;

		
		for (int s = 0; s < group_num; s++)
		{
			species_info[s].beginIndex = pos;
			species_info[s].length = m;
			species_info[s].center_pos = new double[dim];
			species_info[s].overlap_index = -1;
			species_info[s].isReInitialize = false;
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

				if (i == pos || population_result[i] > species_info[s].best_fitness)
				{
					species_info[s].best_fitness = population_result[i];
					species_info[s].best_index = i;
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

			if (dist < Dist_inner_cluster)
			{
				species_info[s].isConvergence = true;
				species_info[s].isReInitialize = true;
				for (int dd = 0; dd < dim; dd++)
				{
					help.in[dd] = population[species_info[s].best_index][dd];
				}
				help.fit = population_result[species_info[s].best_index];
				convergence.push_back(help);
			}
			else
			{
				species_info[s].isConvergence = false;
				species_info[s].isReInitialize = false;
			}
		}	
		
		vector<NewType> fitness_vec; // group index, min dist
		NewType nt;
		for (int s = 0; s < group_num; s++)
		{
			nt.id = s;
			nt.data = species_info[s].best_fitness;
			fitness_vec.push_back(nt);
		}
		sort(fitness_vec.begin(), fitness_vec.end(), Compare_NewType_Des);


		// calculate min dist
		int better_counts, middle_counts, worse_counts;
		better_counts = middle_counts = worse_counts = 0;
		int pos_seed, pos_ind;
		for (int s = 0; s < group_num - 1; s++)
		{
			pos_seed = fitness_vec[s].id;
			for (int ss = s + 1; ss < group_num; ss++)
			{
				pos_ind = fitness_vec[ss].id;
				if (species_info[pos_ind].isReInitialize == true)
					continue;

				dist = Distance(species_info[pos_seed].center_pos, species_info[pos_ind].center_pos, dim);
				if (dist > Dist_inter_cluster)
					continue;

				
				for (int j = 0; j < dim; j++)
				{
					tmp_individual[j] = (population[species_info[pos_seed].best_index][j]
						+ population[species_info[pos_ind].best_index][j]) / 2.0;
				}
				double tmp_fitness = Fitness(tmp_individual, Fes, pFunc);

				if (tmp_fitness > individual_best_result)
				{
					for (vv = 0; vv < dim; vv++)
					{
						individual_best[vv] = tmp_individual[vv];
					}
					individual_best_result = tmp_fitness;
				}
				for (vv = 0; vv < dim; vv++)
				{
					indiv[vv] = tmp_individual[vv];
				}
				database.push_back(indiv);
				databaseArchive.push_back(tmp_fitness);

				if (tmp_fitness >= species_info[pos_seed].best_fitness)
				{

					int worstIndex = pos = species_info[pos_seed].beginIndex;
					
					for (int k = pos + 1; k < pos + species_info[pos_seed].length; k++)
					{
						worstIndex = population_result[k] < population_result[worstIndex] ? k : worstIndex;
					}
					memcpy(population[worstIndex], tmp_individual, sizeof(double) * dim);
					population_result[worstIndex] = tmp_fitness;

					species_info[pos_seed].best_fitness = tmp_fitness;
					species_info[pos_seed].best_index = worstIndex;

					species_info[pos_ind].isReInitialize = true;

					better_counts++;
					BetterCounts++;
				}
				else if (tmp_fitness < species_info[pos_ind].best_fitness)//谷
				{
					int worstIndex = pos = species_info[pos_ind].beginIndex;
					for (int k = pos + 1; k < pos + species_info[pos_ind].length; k++)
					{
						worstIndex = population_result[k] < population_result[worstIndex] ? k : worstIndex;
					}
					if (tmp_fitness > population_result[worstIndex])
					{
						memcpy(population[worstIndex], tmp_individual, sizeof(double) * dim);
						population_result[worstIndex] = tmp_fitness;
					}
					worse_counts++;
					WorseCounts++;
				}
				else
				{
					int worstIndex = pos = species_info[pos_seed].beginIndex;
					for (int k = pos + 1; k < pos + species_info[pos_seed].length; k++)
					{
						worstIndex = population_result[k] < population_result[worstIndex] ? k : worstIndex;
					}
					memcpy(population[worstIndex], tmp_individual, sizeof(double) * dim);
					population_result[worstIndex] = tmp_fitness;

					species_info[pos_ind].best_fitness = tmp_fitness;
					species_info[pos_ind].best_index = worstIndex;

					species_info[pos_ind].isReInitialize = true;

					MiddleCounts++;
					middle_counts++;
				}
			}
		}
		double mutation_ratio;
		
		for (int i = 0; i < population_size; i++)
		{
			
			for (int k = 0; k < dim; k++)
			{
				(*cur_GA).GA_Info.cur_Population[i][k] = (int)((double)(population[i][k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
			}

			bool ifRFE = true;
			VisitStrateg_Record_V4(ifRFE, generator, population[i],
				(*cur_GA).GA_Info.cur_Population[i], population_result[i],
				cur_GA, &(*cur_GA).NRS_Info.Solution_Tree.Current_ID, (*cur_GA).NRS_Info.Solution_Tree.cur_Interval, Leaf_Vector);
		}

		for (int s = 0; s < group_num; s++)
		{
			if (species_info[s].isReInitialize != true)
				continue;
			pos = species_info[s].beginIndex;

			Converge_Times++;
			best_Archive_Index = pos;
			
			for (int i = pos + 1; i < pos + species_info[s].length; i++)
			{
				best_Archive_Index = population_result[i] > population_result[best_Archive_Index] ? i : best_Archive_Index;
			}
			
			Archive(population[best_Archive_Index], population_result[best_Archive_Index], archive, fitnessArchive, maxFitness, dim, radius);

			double* trial = new double[dim];
			for (int i = pos; i < pos + species_info[s].length; i++)
			{
				strategy = VisitStrategy_Reintialization((*cur_GA).GA_Info.cur_Population[i], mutated_Chromosome,
					visitTimes, i, cur_GA, axis_range, dim,
					LBound, UBound, generator, Leaf_Vector, mutation_ratio, Fes, pFunc->get_maxfes());
				for (int k = 0; k < dim; k++)
				{
					trial[k] = mutated_Chromosome[k] / (double)(axis_range - 1) * (UBound[k] - LBound[k]) + LBound[k];
					if (trial[k] < LBound[k])
						trial[k] = LBound[k];
					if (trial[k] > UBound[k])
						trial[k] = UBound[k];
				}
				

				for (int k = 0; k < dim; k++)
				{
					(*cur_GA).GA_Info.cur_Population[i][k] = (int)((double)(trial[k] - LBound[k]) * (double)(axis_range - 1) / (double)(UBound[k] - LBound[k]));
				}

				memcpy(population[i], trial, sizeof(double) * dim);
					population_result[i] = Fitness(population[i], Fes, pFunc);
				bool ifRFE = true;
				VisitStrateg_Record_V4(ifRFE, generator, population[i],
					(*cur_GA).GA_Info.cur_Population[i], population_result[i],
					cur_GA, &(*cur_GA).NRS_Info.Solution_Tree.Current_ID, (*cur_GA).NRS_Info.Solution_Tree.cur_Interval, Leaf_Vector);
			}
		}

		for (int i = 0; i < group_num; i++)
			delete[]species_info[i].center_pos;
		delete[]species_info;
		delete[]tmp_individual;
	}







