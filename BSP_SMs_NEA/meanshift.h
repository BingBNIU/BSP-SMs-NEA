#pragma once
#include <iostream>
#include <windows.h>
#include"DE.h"
#define PI 3.1415926535898
#define EPSILON 0.00001
#define CLUSTER_EPSILON 0.1

using namespace std;


class MeanShiftClass
{
public:
	MeanShiftClass(double _bandwidth, double** population, double* results, int population_size,
		double* LBound, double* UBound, int dimm);
	MeanShiftClass(double _bandwidth, std::vector<struct individual_fitness>& O, double* LBound, double* UBound, int dimm, double FB, double MF);
	~MeanShiftClass();
	void DoMeanShiftCluster(std::vector<struct individual_fitness>& Center, std::vector<std::vector<struct individual_fitness>>& C);



private:

	bool printt = false;

	//std::vector<struct individual_fitness>& P;
	bool stop;
	int point_num;//数据集大小
	int cluster_num;//簇的大小
	double kernel_bandwidth;

	double* LB;
	double* UB;
	double fitBound;
	double minfit;
	int dim;

	std::vector<struct individual_fitness> original_dataset;//用于聚类的数据点们
	std::vector<struct individual_fitness> dataset;//用于聚类的数据点们

	void LabelClusters(std::vector<struct individual_fitness>& Centerr, std::vector<std::vector<struct individual_fitness>>& Cc);
	//void ShowClusterResult();
	void ShiftOnce(struct individual_fitness& p);
	double GetDistance_up(struct individual_fitness& a, struct individual_fitness& b);
	double GetDistance_up2(struct individual_fitness& a, datapoint& b);
	double GetDistance_la(struct individual_fitness& a, struct individual_fitness& b);
	double GaussianKernel(double distance, double bandwidth);
	void LoadData(std::vector<struct individual_fitness>& dataset);
	void LoadData2(double** population, double* results, int population_size);

};
#pragma once


