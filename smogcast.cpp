#include <iostream>
#include <vector>
#include <chrono>
#include <cmath>
#include <algorithm>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <stdexcept>

using namespace std;
using namespace chrono;

const double K = 50.0;
const double LAMBDA = 0.00001;
const double U = 1.5; // m/s; capped design wind for stable comparable baseline
const double V = 1.5; // m/s

struct DatasetSummary {
    double lahoreMeanPM25 = 0.0;
    double lahoreMaxPM25 = 0.0;
    double meanWindSpeed = 0.0;
    double meanWindDirection = 0.0;
    size_t rows = 0;
};

// Reads the supplied Kaggle CSV and uses Lahore observations only.
// CSV columns required: city, pm2_5, wind_speed, wind_direction.
DatasetSummary loadLahoreDataset(const string& filename) {
    ifstream file(filename);
    if (!file) throw runtime_error("Cannot open dataset: " + filename);

    string line;
    if (!getline(file, line)) throw runtime_error("Dataset is empty.");

    vector<string> headers;
    string token;
    stringstream hs(line);
    while (getline(hs, token, ',')) headers.push_back(token);

    unordered_map<string, size_t> col;
    for (size_t i = 0; i < headers.size(); ++i) col[headers[i]] = i;
    for (const string& required : {"city", "pm2_5", "wind_speed", "wind_direction"}) {
        if (!col.count(required)) throw runtime_error("Missing CSV column: " + required);
    }

    DatasetSummary s;
    double sum = 0.0, windSum = 0.0, dirSin = 0.0, dirCos = 0.0;
    while (getline(file, line)) {
        if (line.empty()) continue;
        vector<string> fields;
        stringstream ss(line);
        while (getline(ss, token, ',')) fields.push_back(token);
        size_t need = max({col["city"], col["pm2_5"], col["wind_speed"], col["wind_direction"]});
        if (fields.size() <= need || fields[col["city"]] != "Lahore") continue;
        try {
            double pm = stod(fields[col["pm2_5"]]);
            double ws = stod(fields[col["wind_speed"]]);
            double wd = stod(fields[col["wind_direction"]]);
            if (!isfinite(pm) || !isfinite(ws) || !isfinite(wd) || pm < 0) continue;
            sum += pm;
            s.lahoreMaxPM25 = max(s.lahoreMaxPM25, pm);
            windSum += ws;
            double rad = wd * M_PI / 180.0;
            dirSin += sin(rad); dirCos += cos(rad);
            ++s.rows;
        } catch (...) { /* skip malformed or missing numeric rows */ }
    }
    if (s.rows == 0) throw runtime_error("No valid Lahore rows found in CSV.");
    s.lahoreMeanPM25 = sum / s.rows;
    s.meanWindSpeed = windSum / s.rows;
    s.meanWindDirection = atan2(dirSin, dirCos) * 180.0 / M_PI;
    if (s.meanWindDirection < 0) s.meanWindDirection += 360.0;
    return s;
}

void runSimulation(int n, int steps, double dx, const string& tier,
                   const DatasetSummary& data) {
    int total = n * n;
    vector<double> current(total, data.lahoreMeanPM25);
    vector<double> next(total, data.lahoreMeanPM25);
    vector<double> source(total, 0.0);

    // Data-informed initial condition: Lahore's observed dataset mean.
    // A small central enhancement provides a reproducible spatial test field;
    // it is a modelling assumption, not a measured gridded observation.
    for (int y = 0; y < n; ++y) for (int x = 0; x < n; ++x) {
        int id = y*n+x;
        double r2 = (x-n/2.0)*(x-n/2.0) + (y-n/2.0)*(y-n/2.0);
        current[id] += 0.05 * data.lahoreMeanPM25 * exp(-r2 / (0.02*n*n));
        source[id] = 0.0001 * data.lahoreMeanPM25;
    }
    next = current;

    double dt = (48.0 * 3600.0) / steps;
    double stabilityLimit = 0.9 / ((abs(U)+abs(V))/dx + 4.0*K/(dx*dx));
    cout << "\nRunning " << tier << "...\n"
         << "Grid: " << n << " x " << n << "\n"
         << "Time steps: " << steps << "\n"
         << "Dataset: Lahore observations (" << data.rows << " rows)\n"
         << "Lahore mean PM2.5: " << data.lahoreMeanPM25 << "\n"
         << "Time step: " << dt << " seconds\n"
         << "Stability limit: " << stabilityLimit << " seconds\n";
    if (dt > stabilityLimit) {
        cout << "ERROR: Time step is unstable!\n";
        return;
    }

    auto start = high_resolution_clock::now();
    for (int t = 0; t < steps; ++t) {
        for (int y = 0; y < n; ++y) for (int x = 0; x < n; ++x) {
            int id = y*n+x;
            int left=y*n+max(0,x-1), right=y*n+min(n-1,x+1);
            int top=max(0,y-1)*n+x, bottom=min(n-1,y+1)*n+x;
            double c=current[id];
            double diffusion=K*(current[left]+current[right]+current[top]+current[bottom]-4*c)/(dx*dx);
            double dcdx=(U>=0)?(c-current[left])/dx:(current[right]-c)/dx;
            double dcdy=(V>=0)?(c-current[top])/dx:(current[bottom]-c)/dx;
            double advection=U*dcdx+V*dcdy;
            next[id]=c+dt*(diffusion-advection-LAMBDA*c+source[id]);
        }
        current.swap(next);
    }
    auto stop=high_resolution_clock::now();
    double sum=0.0, maximum=0.0;
    for(double value:current){sum+=value; maximum=max(maximum,value);}
    cout<<fixed<<setprecision(6)
        <<"Average concentration: "<<sum/total<<"\n"
        <<"Maximum concentration: "<<maximum<<"\n"
        <<"Execution time: "<<duration<double>(stop-start).count()<<" seconds\n"
        <<"Simulation completed.\n";
}

int main(int argc, char* argv[]) {
    string csvPath = (argc > 1) ? argv[1] : "data/pakistan_air_quality_final_clean_v2.csv";
    try {
        DatasetSummary data=loadLahoreDataset(csvPath);
        cout<<"SMOGCAST CCP1 - DATASET-DRIVEN SERIAL BASELINE\n"
            <<"Loaded CSV: "<<csvPath<<"\n"
            <<"Lahore records: "<<data.rows<<"\n"
            <<"Lahore mean PM2.5: "<<data.lahoreMeanPM25<<"\n"
            <<"Mean wind speed (dataset units): "<<data.meanWindSpeed<<"\n"
            <<"Circular mean wind direction: "<<data.meanWindDirection<<" degrees\n";
        runSimulation(120,1200,1000.0,"Tier S",data);
        runSimulation(480,5232,250.0,"Tier M",data);
    } catch(const exception& e) {
        cerr<<"Input error: "<<e.what()<<"\n";
        return 1;
    }
    return 0;
}
