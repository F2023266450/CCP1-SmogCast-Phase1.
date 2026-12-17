
#include <iostream>
#include <vector>
#include <chrono>
#include <cmath>
#include <algorithm>
#include <iomanip>

using namespace std;
using namespace chrono;

const double K = 50.0;
const double LAMBDA = 0.00001;
const double U = 1.5;
const double V = 1.5;

void runSimulation(int n, int steps, double dx,
                   const string& tier) {

    int total = n * n;

    vector<double> current(total, 0.0);
    vector<double> next(total, 0.0);
    vector<double> source(total, 0.0);

    // Synthetic development initialization.
    // Replace with instructor-supplied data when available.
    for (int y = 0; y < n; y++) {
        for (int x = 0; x < n; x++) {
            int id = y * n + x;

            current[id] = 20.0 +
                5.0 * exp(-((x-n/2.0)*(x-n/2.0)
                +(y-n/2.0)*(y-n/2.0))/200.0);

            source[id] = 0.001 *
                (1.0 + ((x + y) % 5));
        }
    }

    double dt = (48.0 * 3600.0) / steps;

    double stabilityLimit =
        0.9 / ((abs(U) + abs(V)) / dx
        + 4.0 * K / (dx * dx));

    cout << "\nRunning " << tier << "...\n";
    cout << "Grid: " << n << " x " << n << "\n";
    cout << "Time steps: " << steps << "\n";
    cout << "Time step: " << dt << " seconds\n";
    cout << "Stability limit: " << stabilityLimit
         << " seconds\n";

    if (dt > stabilityLimit) {
        cout << "ERROR: Time step is unstable!\n";
        return;
    }

    auto start = high_resolution_clock::now();

    for (int t = 0; t < steps; t++) {

        for (int y = 0; y < n; y++) {
            for (int x = 0; x < n; x++) {

                int id = y * n + x;

                int left   = y*n + max(0, x-1);
                int right  = y*n + min(n-1, x+1);
                int top    = max(0, y-1)*n + x;
                int bottom = min(n-1, y+1)*n + x;

                double c = current[id];

                // Diffusion (5-point stencil)
                double diffusion =
                    K * (current[left] +
                         current[right] +
                         current[top] +
                         current[bottom] -
                         4.0*c) / (dx*dx);

                // First-order upwind advection
                double dcdx = (U >= 0)
                    ? (c-current[left])/dx
                    : (current[right]-c)/dx;

                double dcdy = (V >= 0)
                    ? (c-current[top])/dx
                    : (current[bottom]-c)/dx;

                double advection = U*dcdx + V*dcdy;

                // Reaction / decay and emission source
                next[id] = c + dt *
                    (diffusion - advection
                     - LAMBDA*c + source[id]);
            }
        }

        // Double buffering
        current.swap(next);
    }

    auto stop = high_resolution_clock::now();

    double elapsed =
        duration<double>(stop-start).count();

    double sum = 0.0;
    double maximum = 0.0;

    for (double value : current) {
        sum += value;
        maximum = max(maximum, value);
    }

    cout << fixed << setprecision(6);
    cout << "Average concentration: "
         << sum/total << "\n";

    cout << "Maximum concentration: "
         << maximum << "\n";

    cout << "Execution time: "
         << elapsed << " seconds\n";

    cout << "Simulation completed.\n";
}

int main() {

    cout << "================================\n";
    cout << "       SMOGCAST - CCP1\n";
    cout << "       SERIAL BASELINE\n";
    cout << "================================\n";

    runSimulation(120, 1200, 1000.0, "Tier S");

    runSimulation(480, 5232, 250.0, "Tier M");

    return 0;
}
