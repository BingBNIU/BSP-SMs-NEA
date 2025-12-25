#include "RBFnetwork.h"

using namespace std;

RBFNetwork::RBFNetwork(int dim, const vector<datapoint>& training_data, const vector<double>& training_values)
    : training_data(training_data), training_values(training_values), random_real_gen(-1, 1), random_engine(rd())
{
    //bestData = new double[dim];
    //type = rbfntOneSigmaPerCentre;
    type = cubic;
    sameCount = 0;
    //bestData = NULL;
    bestFit = -9999;
    //type = cubic;

}

RBFNetwork::RBFNetwork()
    : random_real_gen(-1, 1), random_engine(rd())
{
    //type = rbfntOneSigmaPerDir;
    sameCount = 0;
    //bestData = NULL;
    bestFit = -9999;
    type = cubic;
}

RBFNetwork::RBFNetwork(const vector<datapoint>& training_data, const vector<double>& training_values,
    const vector<datapoint>& testing_data, const vector<double>& testing_values)
    : training_data(training_data), training_values(training_values),
    testing_data(testing_data), testing_values(testing_values),
    random_real_gen(-1, 1), random_engine(rd())
{
    //type = rbfntOneSigmaPerCentre;
    sameCount = 0;
    //bestData = NULL;
    bestFit = -9999;
    type = cubic;
}

RBFNetwork::~RBFNetwork(void)
{
    //type = rbfntOneSigmaPerCentre;
    type = cubic;
    sameCount = 0;
   // bestData = NULL;
    bestFit = -9999;
}

void RBFNetwork::reset()
{
    training_data.clear();
    testing_data.clear();
    training_values.clear();
    testing_values.clear();
}

tFitness RBFNetwork::training(int num_rbf_units, double learning_rate, int num_iterations, bool print_flag)
{

    if (training_data.size() == 0)
    {
        cout << "Not enough patterns in rbfn training" << endl;
        exit(1);
    }

    int dimension = training_data[0].size();

    if (print_flag)
    {
        printf("Starting RBF Network Training with %d units and learning rate=%f...\n", num_rbf_units, learning_rate);
        printf("Getting RBF Centroids using K-means++...\n");
    }

    if (num_rbf_units = training_data.size())//不用聚类中心了，全部点都是中心
    {
        rbf_centroids.clear();
        rbf_centroids.assign(training_data.begin(), training_data.end());
    }
    else
    {
        // Calculate RBF Centroids
        KmeansPP KMPP(training_data);
        rbf_centroids.clear();
        KMPP.RunKMeansPP(num_rbf_units, rbf_centroids);
    }

    if (type == rbfntOneSigmaPerCentre)
    {
        initSigma();//高斯函数次方的分母
    }


    if (print_flag)
        printf("Building the basis function values...\n");

    vector<int> indexes(training_data.size());
    for (int i = 0; i < training_data.size(); ++i)
        indexes[i] = i;


    Eigen::MatrixXd designMatrix(num_rbf_units, num_rbf_units + 1);
    for (size_t i = 0; i < num_rbf_units; ++i) {
        for (int j = 0; j < num_rbf_units; ++j) {
            designMatrix(i, j) = pow(sqrdistance(training_data[i], rbf_centroids[j]), 3);
        }
        designMatrix(i, num_rbf_units) = 1.0; // 偏置项
    }
    // 计算权重矩阵
    weights = (designMatrix.transpose() * designMatrix).ldlt().solve(designMatrix.transpose() * Eigen::VectorXd::Map(training_values.data(), training_values.size()));

    // 输出权重矩阵
    if (print_flag)
        std::cout << "Weights: \n" << weights << std::endl;

    /*
    for (int i = 0; i < training_data.size(); i++)
    {
        double fi = predictValue(training_data[i]);
        std::cout << training_values[i] << "\t" << fi << std::endl;
    }*/
    
    if (print_flag)
        printf("\n----------------------------\n");

    //return mse;
    return 0;
}


//我猜hxc指的是A=BY中的B
void RBFNetwork::build_hxc()
{
    //total_centroids_dist.clear();
    //total_centroids_dist.assign(rbf_centroids.size(),0);
    //// Calculate total distance for each centroid
    //for(int i = 0 ; i<rbf_centroids.size() ; i++)
    //	for(auto &data_point : training_data)
    //		total_centroids_dist[i] += distance(data_point,rbf_centroids[i]);

    // Build RBF Units
    hxc.assign(training_data.size(), vector<tFitness>());
    for (int i = 0; i < training_data.size(); i++)
    {
        for (int j = 0; j < rbf_centroids.size(); j++)
        {
            hxc[i].push_back(basisFunction(training_data[i], j));
        }

    }
}

//输入：测试点，质心的序数
//基函数
tFitness RBFNetwork::basisFunction(const datapoint& data_point, const int centroidIndex)
{
    if (type == rbfntOneSigmaPerCentre)
    {
        //exp函数用来计算以自然常数e为底的指数。即：exp(n)表示e的n次方
        //高斯函数
        return exp(-sqrdistance(data_point, rbf_centroids[centroidIndex]) / (2 * sigma[centroidIndex] * sigma[centroidIndex]));
    }

    else if (type == rbfntOneSigmaPerDir)
    {
        //return exp(-sqrdistance_sigmadir(data_point, rbf_centroids[centroidIndex]));
        return exp(-sqrdistance_sigmadir_center(data_point, rbf_centroids[centroidIndex], centroidIndex));
    }
    else if (type == cubic)
    {
        //printf("cubic");
       // cout << pow(sqrdistance(data_point, rbf_centroids[centroidIndex]), 3) << endl;
       // printf("pow\n");
        return pow(sqrdistance(data_point, rbf_centroids[centroidIndex]), 3);
    }
    else
    {
        cout << "Unknown rbfn type" << endl;
        exit(1);
    }

}

//两点间距离的平方的三种方法
double RBFNetwork::sqrdistance(const datapoint& a, const datapoint& b)
{
    double dist = 0;
    for (int i = 0; i < a.size(); i++)
        dist += (a[i] - b[i]) * (a[i] - b[i]);
    //printf("jvli\n");
    //cout << sqrt(dist) << endl;
    return sqrt(dist);
}

double RBFNetwork::sqrdistance_sigmadir(const datapoint& a, const datapoint& b)
{
    double dist = 0;
    for (int i = 0; i < a.size(); i++)
        dist += (a[i] - b[i]) * (a[i] - b[i]) / (2 * sigma[i] * sigma[i]);
    return dist;
}

double RBFNetwork::sqrdistance_sigmadir_center(const datapoint& x, const datapoint& c, const int centroidIndex)
{
    double dist = 0;
    int dimension = x.size();
    for (int i = 0; i < dimension; i++)
    {
        double s = sigma[centroidIndex * dimension + i];
        dist += (x[i] - c[i]) * (x[i] - c[i]) / (2 * s * s);
    }
    return dist;
}

tFitness RBFNetwork::predictValue(const datapoint& data_point)
{
    double v = 0;
    vector<tFitness> cur_rbf_unit;
    for (int j = 0; j < rbf_centroids.size(); j++)
        //cur_rbf_unit.push_back(basisFunction(data_point, j));
        v += pow(sqrdistance(data_point, rbf_centroids[j]), 3) * weights[j];
   // tFitness v = Utility::multiplyVectors(cur_rbf_unit, layer2_weights);
    v += weights[rbf_centroids.size()]; // 加上偏置项
    return v;
}


void RBFNetwork::initSigma()
{
    double variance = -1;
    for (int i = 0; i < rbf_centroids.size(); ++i)
        for (int j = i + 1; j < rbf_centroids.size(); ++j)
            variance = std::max(variance, sqrdistance(rbf_centroids[i], rbf_centroids[j]));
    variance *= (1.0 / ((double)rbf_centroids.size()));

    if (type == rbfntOneSigmaPerCentre)
        sigma.assign(rbf_centroids.size(), sqrt(variance));
    else if (type == rbfntOneSigmaPerDir)
        //sigma.assign(rbf_centroids[0].size(), sqrt(variance));
        sigma.assign(rbf_centroids.size() * rbf_centroids[0].size(), sqrt(variance));
    else if (type == cubic)
        sigma.assign(rbf_centroids.size(), sqrt(variance));
    else
    {
        cout << "Unknown rbfn type" << endl;
        exit(1);
    }
}


void RBFNetwork::testing(const std::vector<datapoint>& testing_data, const std::vector<tFitness>& testing_values)
{
    printf("Testing...\n");
    tFitness mse = 0, err = 0;
    for (int i = 0; i < testing_data.size(); i++)
    {
        err = predictValue(testing_data[i]) - testing_values[i];
        mse += err * err;
    }
    mse *= (1.0 / (double)testing_data.size());
    printf("Testing Results MSE = %.6f\n", mse);
    printf("------------------------------\n");
}
