#include"DE.h"

DE::DE(int PNum,int itr,int dim, const int alpha, const double CR, const double F, vector<double> low, vector<double>  up, RBFNetwork* rbfn)
	:
	PNum(PNum),itr(itr),dim(dim),alpha(alpha), CR(CR), F(F), low(low), up(up), rbfn(rbfn)
{
}

DE::DE()
{
}

DE::~DE()
{
}

bool cmp1(individual_fitness a, individual_fitness b)
{
	return a.fit > b.fit;
}
void DE::Init(boost::mt19937& generator)
{

	boost::uniform_real<> uniform_real_generate_x(0, 1);
	boost::variate_generator< boost::mt19937&, boost::uniform_real<> > random_real_num_x(generator, uniform_real_generate_x);
	
	individual_fitness t;
	t.in.assign(dim, 0);
	vector<double>part, help; double p;
	vector<vector<double>>dimension;
	help.assign(PNum, 0);
	int i, j;


	for (i = 0; i < dim; i++)
	{
		p = (up[i] - low[i]) / (PNum);
		part.push_back(p);
	}
	for (j = 0; j < dim; j++)
	{
		for (i = 0; i < PNum; i++)
		{			
			help[i] = random_real_num_x()*(part[j] * (i + 1) - part[j] * (i)) + low[j] + part[j] * (i);
		}
		random_shuffle(help.begin(), help.end());
		dimension.push_back(help);
	}
	for (i = 0; i < PNum; ++i)
	{
		for (j = 0; j < dim; ++j)
		{
			t.in[j] = dimension[j][i];
		}
		t.fit = rbfn->predictValue(t.in);
		P.push_back(t);
	}
	//sort(P.begin(), P.end(), cmp1);
	
/*	for (int k = 0; k < PNum; k++)
	{
		for (int kk = 0; kk < dim; kk++)
		{
			cout  << P[k].in[kk] <<"   ";
		}
		std::cout << " fit = " << P[k].fit << endl;
	}*/
}


datapoint DE::getBest(boost::mt19937& generator, int dim)
{	
	std::vector<datapoint> T;//变异种群
	datapoint h;
	h.assign(dim, 0);
	T.assign(alpha, h);

	Init(generator);
	for (int k = 0; k < 10; k++)
	{
		for (int j = 0; j < PNum; j++)               //对每一个个体进行操作
		{
			vector<int>index;

			ParentSelection(generator, index,T);

			Mutation(generator, index, j, dim,T);

			BinCrossover(generator, j, dim,T);

		}
		CalculateFitness( T);//计算适应值
	}
	sort(P.begin(), P.end(), cmp1);
	/*
	cout << "-------------DE--------------" << endl;
	for (int k = 0; k < P.size(); k++)
	{
		for (int d = 0; d < dim; d++)
		{
			cout << P[k].in[d] << "   ";
		}
		cout << P[k].fit << endl;
	}*/
	return P[0].in;
}

void DE::CalculateFitness( std::vector<datapoint> &T)//计算适应值
{
	struct individual_fitness t;
	for (int i = 0; i < PNum; i++)
	{
		t.fit = rbfn->predictValue(T[i]);
		if (t.fit > P[i].fit)
		{
				P[i].in.assign(T[i].begin(), T[i].end());
				P[i].fit = t.fit;
		}
		
	}
}

void DE::ParentSelection(boost::mt19937& generator, vector<int>& index, std::vector<datapoint> &T)//挑选三个不同的父亲个体的索引
{
	boost::uniform_real<> uniform_real_generate_u(0.0, 1.0);
	boost::variate_generator< boost::mt19937&, boost::uniform_real<> > random_real_num_u(generator, uniform_real_generate_u);
	for (int i = 0; i < 2; i++)
	{
		int r(0);
		bool flag(false);
		do
		{
			flag = false;
			r = (int)(random_real_num_u() *PNum);
			//r = RandInt(0, mother.size() - 1);
			for (auto var : index)
				if (r == var)flag = true;

		} while (flag);
		index.push_back(r);
	}
}
void DE::Mutation(boost::mt19937& generator, vector<int>& index, int i, int dim, std::vector<datapoint> &T)
{
	int r1 = index[0], r2 = index[1];
	for (int j = 0; j < dim; j++)
	{
		//根据差分变异算子进行变异
		T[i][j] = P[i].in[j] + F * (P[r1].in[j] - P[r2].in[j]);
		//如果越界，随机取一个值
		if (T[i][j] < low[j] || T[i][j] > up[j])
		{
			boost::uniform_real<> uniform_real_generate_u(low[j], up[j]);
			boost::variate_generator< boost::mt19937&, boost::uniform_real<> > random_real_num_u(generator, uniform_real_generate_u);
			//T[i][j] = RandReal(low[j], up[j]);
			T[i][j] = random_real_num_u();

		}
	}
}
void DE::BinCrossover(boost::mt19937& generator, int i, int dim, std::vector<datapoint> &T)
{
	//设置一个temp值，保证子个体不会与父个体完全相同
	boost::uniform_real<> uniform_real_generate_u(0.0, 1);
	boost::variate_generator< boost::mt19937&, boost::uniform_real<> > random_real_num_u(generator, uniform_real_generate_u);
	int temp = random_real_num_u() * dim;
	//int temp = RandInt(0, mother[0].in.size() - 1);
	for (int j = 0; j < PNum; j++)
	{
		int t = random_real_num_u();
		if (t > CR && j != temp)
		{
			T[i][j] = P[i].in[j];
		}
	}
}
