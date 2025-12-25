#include "meanshift.h"


MeanShiftClass::MeanShiftClass(double _bandwidth, std::vector<struct individual_fitness>& O, double* LBound, double* UBound, int dimm, double FB, double MF)
{
	point_num = O.size();
	kernel_bandwidth = _bandwidth;
	stop = false;
	LB = LBound;
	UB = UBound;
	fitBound = FB;
	minfit = MF;
	dim = dimm;
	LoadData(O);
}

MeanShiftClass::MeanShiftClass(double _bandwidth, double** population, double* results, int population_size,
	double* LBound, double* UBound, int dimm)
{
	point_num = population_size;
	kernel_bandwidth = _bandwidth;
	stop = false;
	LB = LBound;
	UB = UBound;
	dim = dimm;
	LoadData2(population,results,population_size);
}


MeanShiftClass::~MeanShiftClass()
{
}

void MeanShiftClass::DoMeanShiftCluster(std::vector<struct individual_fitness>& Center, std::vector<std::vector<struct individual_fitness>>& C)
{
	for (int i = 0; i < point_num; i++)
	{
		stop = false;
		while (!stop)
		{
			//Sleep(20);
			ShiftOnce(dataset[i]);
		}
		//cout << "(" << dataset[i].shift[0]  << ")" << endl;//输出聚类中心
	}
	LabelClusters(Center, C);

	//cout << Center.size() << endl;
	//ShowClusterResult();
	//还缺把标签还给O的部分
}

//得到两点间距离的
double MeanShiftClass::GetDistance_up(struct individual_fitness& a, struct individual_fitness& b)
{
	double dist = 0;
	for (int i = 0; i < a.in.size(); i++)
		dist += (a.shift[i] - b.in[i]) * (a.shift[i] - b.in[i]);
	dist += (a.fit_shift - b.fit) * (a.fit_shift - b.fit);

	return sqrt(dist);
}
double MeanShiftClass::GetDistance_up2(struct individual_fitness& a, datapoint& b)//a.shift到move
{
	double dist = 0;
	int i;
	for (i = 0; i < a.in.size(); i++)
		dist += (a.shift[i] - b[i]) * (a.shift[i] - b[i]);
	dist += (a.fit_shift - b[i]) * (a.fit_shift - b[i]);
	return sqrt(dist);
}
double MeanShiftClass::GetDistance_la(struct individual_fitness& a, struct individual_fitness& b)
{
	double dist = 0;
	for (int i = 0; i < a.in.size(); i++)
		dist += (a.shift[i] - b.shift[i]) * (a.shift[i] - b.shift[i]);
	dist += (a.fit_shift - b.fit_shift) * (a.fit_shift - b.fit_shift);
	return sqrt(dist);
}


double MeanShiftClass::GaussianKernel(double distance, double bandwidth)
{
	return exp(-0.5 * (distance * distance) / (bandwidth * bandwidth));
	//return exp(-0.5 * distance  / (bandwidth * bandwidth));
}

void MeanShiftClass::ShiftOnce(struct individual_fitness& p)
{
	int i, j;
	datapoint move;
	move.assign(p.in.size() + 1, 0);
	move.assign(p.in.size() + 1, 0);
	double weight_sum = 0;
	for (i = 0; i < point_num; i++)
	{
		double tmp_distance = GetDistance_up(p, dataset[i]);//先得到距离为获取参数做努力,距离越大权值越小
		double weight = GaussianKernel(tmp_distance, kernel_bandwidth);
		for (j = 0; j < p.in.size(); j++)
		{
			move[j] += dataset[i].in[j] * weight;//x_sum += dataset[i].pos.x * weight;//y_sum += dataset[i].pos.y * weight;
		}
		move[j] += dataset[i].fit * weight;
		weight_sum += weight;
	}
	for (i = 0; i < move.size(); i++)
	{
		move[i] = move[i] / weight_sum;
	}//Point2f shift_vector(x_sum / weight_sum, y_sum / weight_sum);

	double shift_distance = GetDistance_up2(p, move);
	if (shift_distance < EPSILON)
	{
		stop = true;

		if (printt)
		{
			printf("node\n");
			for (int kk = 0; kk < p.in.size(); kk++)
				cout << "x = " << p.in[kk] << "    ";
			cout << "P.fit = " << p.fit << endl;
			for (int kk = 0; kk < p.in.size(); kk++)
				cout << "shift = " << move[kk] << "    ";
			cout << move[dim] << endl;
			cout << endl;
		}
	}
	for (i = 0; i < dim; i++)
	{
		p.shift[i] = move[i];
	}
	p.fit_shift = move[i];

}

void MeanShiftClass::LabelClusters(std::vector<struct individual_fitness>& Centerr, std::vector<std::vector<struct individual_fitness>>& Cc)
{
	std::vector<struct individual_fitness> Center;
	std::vector<std::vector<struct individual_fitness>> C;

	int current_label = -1;
	struct individual_fitness t;
	t.in.assign(dim, 0);
	for (int i = 0; i < point_num; i++)
	{
		if (dataset[i].label != -1)//若已经有分类则跳过
			continue;
		current_label++;
		//存储Center
		t.label = current_label;
		//center的in和fit都是漂移的结果，是虚拟值
		t.in.assign(dataset[i].shift.begin(), dataset[i].shift.end());
		t.fit = dataset[i].fit_shift;
		Center.push_back(t);
		std::vector<struct individual_fitness> v;
		C.push_back(v);
		for (int j = 0; j < point_num; j++)
		{
			//if (GetDistance_la(dataset[i], dataset[j])  == 0)
			if (GetDistance_la(dataset[i], dataset[j]) < CLUSTER_EPSILON)
			{
				dataset[j].label = current_label;
				C[current_label].push_back(dataset[j]);
			}
		}
	}
	Centerr.assign(Center.begin(), Center.end());
	Cc.assign(C.begin(), C.end());
}

void MeanShiftClass::LoadData(std::vector<struct individual_fitness>& O)
{
	individual_fitness help;
	help.in.assign(dim, 0);
	for (int i = 0; i < O.size(); i++)
	{
		O[i].shift.assign(O[i].in.begin(), O[i].in.end());
		O[i].fit_shift = O[i].fit;
		O[i].label = -1;
		dataset.push_back(O[i]);
	}
}

void MeanShiftClass::LoadData2(double** population, double* results, int population_size)
{
	std::vector<struct individual_fitness> P;
	individual_fitness help;
	help.in.assign(dim, 0);
	P.assign(population_size, help);
	for (int i = 0; i < population_size; i++)
	{
		for (int d = 0; d < dim; d++)
		{
			P[i].in[d] = population[i][d];
		}
		P[i].fit = results[i];
		P[i].shift.assign(P[i].in.begin(), P[i].in.end());
		P[i].fit_shift = P[i].fit;
		P[i].label = -1;
		dataset.push_back(P[i]);
	}
}