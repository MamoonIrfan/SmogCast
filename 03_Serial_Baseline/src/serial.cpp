#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using namespace chrono;

struct Config {
    string tier;
    int rows = 64;
    int cols = 64;
    int hours = 48;
    int stepsPerHour = 25;
    double dx = 1000.0;
    double dt = 144.0;
    string datasetDir = "03_Serial_Baseline/dataset/SmogCast_Dataset/";
    string outputDir = "03_Serial_Baseline/output/dev/";
};

struct Forcing {
    double emission = 0.0;
    double windU = 0.0;
    double windV = 0.0;
    double temperature = 0.0;
    double humidity = 0.0;
};

vector<string> splitCSVLine(const string& line) {
    vector<string> fields;
    string value;
    stringstream ss(line);
    while (getline(ss, value, ',')) fields.push_back(value);
    return fields;
}

Config makeConfig(const string& tier) {
    Config c;
    c.tier = tier;

    if (tier == "dev") {
        // Preserve the existing verified development dataset and settings.
        c.datasetDir = "03_Serial_Baseline/dataset/SmogCast_Dataset/";
        c.outputDir = "03_Serial_Baseline/output/dev/";
        c.rows = 64; c.cols = 64; c.dx = 1000.0;
        c.dt = 144.0; c.stepsPerHour = 25;
    } else if (tier == "S") {
        c.datasetDir = "03_Serial_Baseline/dataset/SmogCast_Datasets/S/";
        c.outputDir = "03_Serial_Baseline/output/S/";
        c.rows = 120; c.cols = 120; c.dx = 1000.0;
        c.dt = 144.0; c.stepsPerHour = 25;
    } else if (tier == "M") {
        c.datasetDir = "03_Serial_Baseline/dataset/SmogCast_Datasets/M/";
        c.outputDir = "03_Serial_Baseline/output/M/";
        c.rows = 480; c.cols = 480; c.dx = 250.0;
        c.dt = 172800.0 / 5232.0;
        c.stepsPerHour = 109; // 48*109=5232
    } else {
        throw runtime_error("Usage: serial.exe dev | S | M");
    }
    return c;
}

void loadInitial(const Config& c, vector<double>& grid) {
    ifstream file(c.datasetDir + "initial_conditions.csv");
    if (!file) throw runtime_error("Cannot open " + c.datasetDir + "initial_conditions.csv");
    string line;
    getline(file, line);
    int count = 0;
    while (getline(file, line)) {
        if (line.empty()) continue;
        auto f = splitCSVLine(line);
        if (f.size() != 3) throw runtime_error("Invalid initial-condition CSV row.");
        int r = stoi(f[0]), col = stoi(f[1]);
        if (r < 0 || r >= c.rows || col < 0 || col >= c.cols)
            throw runtime_error("Initial-condition coordinate out of range.");
        grid[static_cast<size_t>(r) * c.cols + col] = stod(f[2]);
        ++count;
    }
    if (count != c.rows * c.cols)
        throw runtime_error("Initial-condition record count does not match selected tier.");
}

void loadForcing(const Config& c, vector<vector<Forcing>>& forcing) {
    ifstream file(c.datasetDir + "hourly_forcing.csv");
    if (!file) throw runtime_error("Cannot open " + c.datasetDir + "hourly_forcing.csv");
    string line;
    getline(file, line);
    long long count = 0;
    while (getline(file, line)) {
        if (line.empty()) continue;
        auto f = splitCSVLine(line);
        if (f.size() != 8) throw runtime_error("Invalid hourly-forcing CSV row.");
        int h = stoi(f[0]), r = stoi(f[1]), col = stoi(f[2]);
        if (h < 0 || h >= c.hours || r < 0 || r >= c.rows || col < 0 || col >= c.cols)
            throw runtime_error("Hourly-forcing coordinate out of range.");
        size_t idx = static_cast<size_t>(r) * c.cols + col;
        forcing[h][idx] = {stod(f[3]), stod(f[4]), stod(f[5]), stod(f[6]), stod(f[7])};
        ++count;
    }
    const long long expected = static_cast<long long>(c.hours) * c.rows * c.cols;
    if (count != expected) throw runtime_error("Hourly-forcing record count does not match selected tier.");
}

void calculateNext(const Config& c, const vector<double>& current,
                   vector<double>& next, const vector<Forcing>& forcing) {
    const double dx2 = c.dx * c.dx;
    for (int r = 0; r < c.rows; ++r) {
        const int north = max(r - 1, 0), south = min(r + 1, c.rows - 1);
        for (int col = 0; col < c.cols; ++col) {
            const int west = max(col - 1, 0), east = min(col + 1, c.cols - 1);
            const size_t idx = static_cast<size_t>(r) * c.cols + col;
            const double center = current[idx];
            const double n = current[static_cast<size_t>(north) * c.cols + col];
            const double s = current[static_cast<size_t>(south) * c.cols + col];
            const double w = current[static_cast<size_t>(r) * c.cols + west];
            const double e = current[static_cast<size_t>(r) * c.cols + east];

            const double diffusion = 50.0 * (e + w + s + n - 4.0 * center) / dx2;
            const Forcing& f = forcing[idx];
            const double dCdx = (f.windU >= 0.0) ? (center - w) / c.dx : (e - center) / c.dx;
            const double dCdy = (f.windV >= 0.0) ? (center - n) / c.dx : (s - center) / c.dx;
            const double advection = f.windU * dCdx + f.windV * dCdy;
            const double emissionPerSecond = f.emission / 3600.0;
            const double lambda = 0.01 / 3600.0;
            next[idx] = center + c.dt * (diffusion - advection - lambda * center + emissionPerSecond);
        }
    }
}

void saveSummary(const vector<double>& grid, ofstream& out, int hour) {
    double mn = grid[0], mx = grid[0], sum = 0.0;
    for (double v : grid) { mn = min(mn, v); mx = max(mx, v); sum += v; }
    out << hour << ',' << mn << ',' << mx << ',' << sum / grid.size() << '\n';
}

void saveFinal(const Config& c, const vector<double>& grid) {
    ofstream out(c.outputDir + "final_pm25.csv");
    if (!out) throw runtime_error("Cannot create final output file.");
    out << "row,col,pm25_ug_m3\n" << fixed << setprecision(6);
    for (int r = 0; r < c.rows; ++r)
        for (int col = 0; col < c.cols; ++col)
            out << r << ',' << col << ',' << grid[static_cast<size_t>(r)*c.cols+col] << '\n';
}

int main(int argc, char* argv[]) {
    try {
        if (argc != 2) throw runtime_error("Usage: serial.exe dev | S | M");
        Config c = makeConfig(argv[1]);
        const size_t cells = static_cast<size_t>(c.rows) * c.cols;
        vector<double> current(cells, 0.0), next(cells, 0.0);
        vector<vector<Forcing>> forcing(c.hours, vector<Forcing>(cells));

        cout << "\n========================================\n"
             << "       SMOGCAST SERIAL BASELINE\n"
             << "========================================\n";
        cout << "Selected tier: " << c.tier << "\nLoading datasets...\n";
        loadInitial(c, current);
        loadForcing(c, forcing);

        if (c.tier == "M") {
            // M-tier's 5232 steps are distributed evenly across 48 hours:
            // 109 substeps/hour; dt is 172800/5232 seconds.
            cout << "M-tier uses 109 steps/hour (5232 total).\n";
        }

        // Create the tier-specific output directory.
        #ifdef _WIN32
        string mkdirCommand = "if not exist \"" + c.outputDir + "\" mkdir \"" + c.outputDir + "\"";
        #else
        string mkdirCommand = "mkdir -p \"" + c.outputDir + "\"";
        #endif
        if (system(mkdirCommand.c_str()) != 0) throw runtime_error("Could not create output directory.");

        ofstream summary(c.outputDir + "hourly_summary.csv");
        if (!summary) throw runtime_error("Cannot create hourly summary.");
        summary << "hour,min_pm25,max_pm25,mean_pm25\n" << fixed << setprecision(6);

        cout << "Grid: " << c.rows << " x " << c.cols
             << "\nForecast duration: " << c.hours << " hours"
             << "\nGrid spacing: " << c.dx << " meters"
             << "\nTime step: " << c.dt << " seconds"
             << "\nSteps per hour: " << c.stepsPerHour
             << "\nTotal time steps: " << c.hours * c.stepsPerHour
             << "\nStarting simulation...\n";

        auto start = high_resolution_clock::now();
        for (int hour = 0; hour < c.hours; ++hour) {
            for (int step = 0; step < c.stepsPerHour; ++step) {
                calculateNext(c, current, next, forcing[hour]);
                current.swap(next);
            }
            saveSummary(current, summary, hour + 1);
            cout << "Completed hour " << hour + 1 << " / " << c.hours << '\n';
        }
        auto end = high_resolution_clock::now();
        summary.close();
        saveFinal(c, current);
        cout << "Simulation execution time: "
             << duration<double>(end - start).count() << " seconds\n";
        cout << "Outputs: " << c.outputDir << "\nSERIAL FORECASTING: SUCCESS\n";
    } catch (const exception& e) {
        cerr << "\nERROR: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
