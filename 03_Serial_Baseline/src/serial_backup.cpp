
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <stdexcept>
#include <iomanip>
#include <chrono>
#include <algorithm>
#include <cmath>

using namespace std;
using namespace chrono;

// --------------------------------------------------
// SMOGCAST: SERIAL PM2.5 FORECASTING BASELINE
// --------------------------------------------------

// Grid configuration
const int ROWS = 64;
const int COLS = 64;
const int HOURS = 48;

const int STEPS_PER_HOUR = 25;
const int TOTAL_STEPS = HOURS * STEPS_PER_HOUR;

// Physical and numerical parameters
const double DX = 1000.0;              // Assumed grid spacing (meters)
const double K = 50.0;                 // Diffusion coefficient (m^2/s)
const double DT = 144.0;               // Time step (seconds)

const double DECAY_RATE_PER_HOUR = 0.01; 
const double LAMBDA = DECAY_RATE_PER_HOUR / 3600.0;

// Dataset paths (run program from project root)
const string DATASET_DIR =
    "03_Serial_Baseline/dataset/SmogCast_Dataset/";

const string INITIAL_FILE =
    DATASET_DIR + "initial_conditions.csv";

const string FORCING_FILE =
    DATASET_DIR + "hourly_forcing.csv";

const string OUTPUT_DIR =
    "03_Serial_Baseline/output/";

const string FINAL_OUTPUT =
    OUTPUT_DIR + "final_pm25.csv";

const string SUMMARY_OUTPUT =
    OUTPUT_DIR + "hourly_summary.csv";

// --------------------------------------------------
// STRUCTURE FOR HOURLY FORCING DATA
// --------------------------------------------------

struct Forcing {
    double emission = 0.0;
    double windU = 0.0;
    double windV = 0.0;
    double temperature = 0.0;
    double humidity = 0.0;
};

// --------------------------------------------------
// CSV PARSING HELPER
// --------------------------------------------------

vector<string> splitCSVLine(const string& line) {

    vector<string> values;
    stringstream ss(line);
    string value;

    while (getline(ss, value, ',')) {
        values.push_back(value);
    }

    return values;
}

// --------------------------------------------------
// LOAD INITIAL PM2.5 CONDITIONS
// --------------------------------------------------

void loadInitialConditions(
    vector<vector<double>>& currentGrid
) {

    ifstream file(INITIAL_FILE);

    if (!file.is_open()) {
        throw runtime_error(
            "Unable to open initial_conditions.csv"
        );
    }

    string line;

    // Skip CSV header
    getline(file, line);

    int recordsLoaded = 0;

    while (getline(file, line)) {

        if (line.empty()) {
            continue;
        }

        vector<string> fields = splitCSVLine(line);

        if (fields.size() != 3) {
            throw runtime_error(
                "Invalid initial conditions CSV record."
            );
        }

        int row = stoi(fields[0]);
        int col = stoi(fields[1]);
        double concentration = stod(fields[2]);

        if (row < 0 || row >= ROWS ||
            col < 0 || col >= COLS) {

            throw runtime_error(
                "Invalid grid coordinates in initial conditions."
            );
        }

        currentGrid[row][col] = concentration;
        recordsLoaded++;
    }

    if (recordsLoaded != ROWS * COLS) {
        throw runtime_error(
            "Initial conditions record count is incorrect."
        );
    }

    file.close();

    cout << "Initial conditions loaded: "
         << recordsLoaded << endl;
}

// --------------------------------------------------
// LOAD HOURLY FORCING DATA
// --------------------------------------------------

void loadHourlyForcing(
    vector<vector<Forcing>>& hourlyForcing
) {

    ifstream file(FORCING_FILE);

    if (!file.is_open()) {
        throw runtime_error(
            "Unable to open hourly_forcing.csv"
        );
    }

    string line;

    // Skip CSV header
    getline(file, line);

    int recordsLoaded = 0;

    while (getline(file, line)) {

        if (line.empty()) {
            continue;
        }

        vector<string> fields = splitCSVLine(line);

        if (fields.size() != 8) {
            throw runtime_error(
                "Invalid hourly forcing CSV record."
            );
        }

        int hour = stoi(fields[0]);
        int row = stoi(fields[1]);
        int col = stoi(fields[2]);

        if (hour < 0 || hour >= HOURS ||
            row < 0 || row >= ROWS ||
            col < 0 || col >= COLS) {

            throw runtime_error(
                "Invalid hourly forcing coordinates."
            );
        }

        int index = row * COLS + col;

        Forcing f;

        f.emission = stod(fields[3]);
        f.windU = stod(fields[4]);
        f.windV = stod(fields[5]);
        f.temperature = stod(fields[6]);
        f.humidity = stod(fields[7]);

        hourlyForcing[hour][index] = f;

        recordsLoaded++;
    }

    if (recordsLoaded != HOURS * ROWS * COLS) {
        throw runtime_error(
            "Hourly forcing record count is incorrect."
        );
    }

    file.close();

    cout << "Hourly forcing records loaded: "
         << recordsLoaded << endl;
}

// --------------------------------------------------
// CALCULATE ONE SIMULATION TIME STEP
// --------------------------------------------------

void calculateNextGrid(
    const vector<vector<double>>& currentGrid,
    vector<vector<double>>& nextGrid,
    const vector<Forcing>& forcing
) {

    const double dxSquared = DX * DX;

    for (int row = 0; row < ROWS; row++) {

        for (int col = 0; col < COLS; col++) {

            // Current cell concentration
            double center = currentGrid[row][col];

            // Zero-gradient boundary condition:
            // Clamp neighbor coordinates to grid edges.

            int north = max(row - 1, 0);
            int south = min(row + 1, ROWS - 1);

            int west = max(col - 1, 0);
            int east = min(col + 1, COLS - 1);

            double northValue = currentGrid[north][col];
            double southValue = currentGrid[south][col];

            double westValue = currentGrid[row][west];
            double eastValue = currentGrid[row][east];

            // Five-point stencil for diffusion
            double diffusion =
                K * (
                    eastValue +
                    westValue +
                    southValue +
                    northValue -
                    4.0 * center
                ) / dxSquared;

            // Hourly forcing for this cell
            int index = row * COLS + col;

            const Forcing& f = forcing[index];

            double u = f.windU;
            double v = f.windV;

            // First-order upwind derivative in X direction
            double dCdx;

            if (u >= 0.0) {
                dCdx = (center - westValue) / DX;
            }
            else {
                dCdx = (eastValue - center) / DX;
            }

            // First-order upwind derivative in Y direction
            double dCdy;

            if (v >= 0.0) {
                dCdy = (center - northValue) / DX;
            }
            else {
                dCdy = (southValue - center) / DX;
            }

            // Advection term
            double advection =
                u * dCdx + v * dCdy;

            // Convert hourly emission to per-second rate
            double emissionPerSecond =
                f.emission / 3600.0;

            // PM2.5 concentration update
            double updatedValue =
                center +
                DT * (
                    diffusion
                    - advection
                    - LAMBDA * center
                    + emissionPerSecond
                );

            // Store result in next grid
            nextGrid[row][col] = updatedValue;
        }
    }
}

// --------------------------------------------------
// SAVE FINAL PM2.5 GRID
// --------------------------------------------------

void saveFinalGrid(
    const vector<vector<double>>& grid
) {

    ofstream file(FINAL_OUTPUT);

    if (!file.is_open()) {
        throw runtime_error(
            "Unable to create final_pm25.csv"
        );
    }

    file << "row,col,pm25_ug_m3\n";

    file << fixed << setprecision(6);

    for (int row = 0; row < ROWS; row++) {

        for (int col = 0; col < COLS; col++) {

            file << row << ","
                 << col << ","
                 << grid[row][col] << "\n";
        }
    }

    file.close();

    cout << "Final PM2.5 grid saved: "
         << FINAL_OUTPUT << endl;
}

// --------------------------------------------------
// SAVE HOURLY STATISTICS
// --------------------------------------------------

void saveHourlySummary(
    const vector<vector<double>>& grid,
    ofstream& file,
    int hour
) {

    double minimum = grid[0][0];
    double maximum = grid[0][0];
    double total = 0.0;

    for (int row = 0; row < ROWS; row++) {

        for (int col = 0; col < COLS; col++) {

            double value = grid[row][col];

            minimum = min(minimum, value);
            maximum = max(maximum, value);

            total += value;
        }
    }

    double mean = total / (ROWS * COLS);

    file << hour << ","
         << minimum << ","
         << maximum << ","
         << mean << "\n";
}

// --------------------------------------------------
// MAIN FUNCTION
// --------------------------------------------------

int main() {

    try {

        cout << "\n";
        cout << "========================================\n";
        cout << "       SMOGCAST SERIAL BASELINE\n";
        cout << "========================================\n";

        // Allocate two separate grids
        vector<vector<double>> currentGrid(
            ROWS, vector<double>(COLS, 0.0)
        );

        vector<vector<double>> nextGrid(
            ROWS, vector<double>(COLS, 0.0)
        );

        // Allocate hourly forcing
        vector<vector<Forcing>> hourlyForcing(
            HOURS,
            vector<Forcing>(ROWS * COLS)
        );

        // Load input datasets
        cout << "\nLoading datasets...\n";

        loadInitialConditions(currentGrid);
        loadHourlyForcing(hourlyForcing);

        cout << "\nDataset loading successful.\n";

        cout << "\nSimulation configuration:\n";

        cout << "Grid: "
             << ROWS << " x " << COLS << endl;

        cout << "Forecast duration: "
             << HOURS << " hours\n";

        cout << "Time step: "
             << DT << " seconds\n";

        cout << "Steps per hour: "
             << STEPS_PER_HOUR << endl;

        cout << "Total time steps: "
             << TOTAL_STEPS << endl;

        cout << "Diffusion coefficient K: "
             << K << endl;

        cout << "Grid spacing: "
             << DX << " meters\n";

        // Prepare hourly summary file
        ofstream summaryFile(SUMMARY_OUTPUT);

        if (!summaryFile.is_open()) {
            throw runtime_error(
                "Unable to create hourly_summary.csv"
            );
        }

        summaryFile
            << "hour,min_pm25,max_pm25,mean_pm25\n";

        summaryFile << fixed << setprecision(6);

        // Start simulation timer
        auto startTime = high_resolution_clock::now();

        int completedSteps = 0;

        // 48-hour simulation
        for (int hour = 0; hour < HOURS; hour++) {

            // Hold hourly forcing constant
            // for 25 substeps.

            for (int step = 0;
                 step < STEPS_PER_HOUR;
                 step++) {

                // Calculate every cell using currentGrid.
                // Results are written to nextGrid.

                calculateNextGrid(
                    currentGrid,
                    nextGrid,
                    hourlyForcing[hour]
                );

                // Swap only after the complete grid update.
                currentGrid.swap(nextGrid);

                completedSteps++;
            }

            // Record statistics after each simulated hour
            saveHourlySummary(
                currentGrid,
                summaryFile,
                hour + 1
            );

            cout << "Completed hour "
                 << hour + 1
                 << " / " << HOURS << endl;
        }

        auto endTime = high_resolution_clock::now();

        summaryFile.close();

        double simulationTime =
            duration<double>(endTime - startTime).count();

        // Save final concentration grid
        saveFinalGrid(currentGrid);

        cout << "\n========================================\n";
        cout << "       SIMULATION COMPLETED\n";
        cout << "========================================\n";

        cout << "Completed time steps: "
             << completedSteps << endl;

        cout << "Simulation execution time: "
             << fixed << setprecision(6)
             << simulationTime << " seconds\n";

        cout << "Hourly summary saved: "
             << SUMMARY_OUTPUT << endl;

        cout << "\nSERIAL FORECASTING: SUCCESS\n";

    }
    catch (const exception& e) {

        cerr << "\nERROR: "
             << e.what() << endl;

        return 1;
    }

    return 0;
}
