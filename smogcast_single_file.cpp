// ============================================================================
// SmogCast - Phase 1 serial baseline (CC425 PDC, CCP-1)
//
// 48-hour PM2.5 forecast on a 120 km x 120 km region around Lahore.
// Solves  dC/dt + u dC/dx + v dC/dy = K lap(C) - lambda C + S(x,y,t)
// with a 5-point stencil and first-order upwind advection.
//
// Build : g++ -std=c++17 -O3 -ffp-contract=off -Wall -Wextra
//             smogcast_serial.cpp -o smogcast   (one line)
// Run   : ./smogcast                  self-tests, then tier S
//         ./smogcast --help           all options
//
// Sections: 1 constants  2 options  3 time step  4 weather input
//           5 generated grids  6 ensemble  7 stencil  8 reductions
//           9 one-member run  10 output files  11 self-tests
//           12 performance model  13 compare  14 main
// ============================================================================
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// ---------------------------------------------------------------------------
// 1. Constants. Values marked [G] come from the guidelines; [A] are assumptions.
// ---------------------------------------------------------------------------
constexpr double DOMAIN_M  = 120000.0;  // [G] region side, metres
constexpr double WIND_MAX  = 3.0;       // [G] |u|, |v| <= 3 m/s
constexpr double K_DIFF    = 50.0;      // [G] diffusion, m^2/s
constexpr double CFL       = 0.9;       // [G] safety factor
constexpr double LAMBDA    = 1.0e-5;    // [A] decay, 1/s (lifetime about 28 h)
constexpr double THRESH1   = 150.0;     // [G] client example, ug/m^3
constexpr double THRESH2   = 250.0;     // [G] client example, ug/m^3
constexpr int    DISTRICTS = 9;         // [G]
constexpr int    HOTSPOTS  = 20;        // [G]
constexpr int    MAP_N     = 120;       // [G] public map: 120 x 120 cells of 1 km
constexpr double PI        = 3.14159265358979323846;

using Field = std::vector<double>;

// Wall-clock timer. steady_clock never jumps when the system time changes.
class Timer {
    using Clock = std::chrono::steady_clock;
    Clock::time_point t0 = Clock::now();
public:
    double lap() {                       // seconds since the previous lap
        auto t = Clock::now();
        double s = std::chrono::duration<double>(t - t0).count();
        t0 = t;
        return s;
    }
};

// ---------------------------------------------------------------------------
// 2. Command-line options
// ---------------------------------------------------------------------------
struct Options {
    std::string tier = "S";
    int hours = 48, members = 1, reps = 1;
    std::uint64_t seed = 425;
    std::string data  = "dataset/original/pakistan_air_quality_final_clean_v2.csv";
    std::string start = "2026-01-14 18:00:00";
    std::string out;                     // empty: write no files
    std::string cmpA, cmpB;
    double atol = 1e-9, rtol = 1e-9;
    bool synthetic = false, selftest = false, model = false;
};

int gridSize(const std::string& tier) {
    if (tier == "S")  return 120;
    if (tier == "M")  return 480;
    if (tier == "L")  return 1200;
    if (tier == "XL") return 2400;
    throw std::runtime_error("unknown tier '" + tier + "' (use S, M, L or XL)");
}

void printHelp() {
    std::cout <<
    "SmogCast serial baseline\n"
    "  --tier S|M|L|XL     grid: 1 km, 250 m, 100 m, 50 m (default S)\n"
    "  --members N         ensemble members, 1-32 (default 1)\n"
    "  --hours N           forecast hours, 1-48 (default 48)\n"
    "  --reps N            repeat the timed run, report the minimum\n"
    "  --data FILE         Kaggle CSV (Lahore rows are used)\n"
    "  --start \"T\"         forecast start, e.g. \"2026-01-14 18:00:00\"\n"
    "  --synthetic         ignore the CSV and use generated weather\n"
    "  --seed N            seed for the wind perturbations\n"
    "  --out DIR           write CSV results into an existing folder\n"
    "  --selftest          run the correctness tests only\n"
    "  --model             performance model and Amdahl table (runs S and M)\n"
    "  --compare A B       compare two result CSVs cell by cell\n"
    "  --atol X --rtol X   tolerances for --compare\n";
}

int parseInt(const std::string& s, const std::string& name, int lo, int hi) {
    std::size_t used = 0; int v = 0;
    try { v = std::stoi(s, &used); } catch (const std::exception&) { used = 0; }
    if (used == 0 || used != s.size() || v < lo || v > hi)
        throw std::runtime_error(name + " must be a whole number from " +
                                 std::to_string(lo) + " to " + std::to_string(hi));
    return v;
}
double parseDouble(const std::string& s, const std::string& name) {
    std::size_t used = 0; double v = 0;
    try { v = std::stod(s, &used); } catch (const std::exception&) { used = 0; }
    if (used == 0 || used != s.size() || !std::isfinite(v))
        throw std::runtime_error("bad number '" + s + "' for " + name);
    return v;
}

Options parseOptions(int argc, char** argv) {
    Options o;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (++i >= argc) throw std::runtime_error("missing value after " + a);
            return argv[i];
        };
        if      (a == "--tier")      o.tier = next();
        else if (a == "--members")   o.members = parseInt(next(), a, 1, 32);
        else if (a == "--hours")     o.hours = parseInt(next(), a, 1, 48);
        else if (a == "--reps")      o.reps = parseInt(next(), a, 1, 1000);
        else if (a == "--seed")      o.seed = parseInt(next(), a, 0, 2000000000);
        else if (a == "--data")      o.data = next();
        else if (a == "--start")     o.start = next();
        else if (a == "--out")       o.out = next();
        else if (a == "--atol")      o.atol = parseDouble(next(), a);
        else if (a == "--rtol")      o.rtol = parseDouble(next(), a);
        else if (a == "--synthetic") o.synthetic = true;
        else if (a == "--selftest")  o.selftest = true;
        else if (a == "--model")     o.model = true;
        else if (a == "--compare") { o.cmpA = next(); o.cmpB = next(); }
        else if (a == "--help")    { printHelp(); std::exit(0); }
        else throw std::runtime_error("unknown option " + a + " (try --help)");
    }
    gridSize(o.tier);                    // validates the tier name
    return o;
}

// ---------------------------------------------------------------------------
// 3. Grid and stable time step
// ---------------------------------------------------------------------------
struct Grid {
    int n;                // interior cells per side
    double dx;            // cell size, m
    int stepsPerHour;
    double dt;            // seconds
    // Arrays carry a one-cell halo, so a row holds n + 2 values.
    // i = 1..n goes west to east, j = 1..n goes south to north.
    std::size_t stride() const { return static_cast<std::size_t>(n) + 2; }
    std::size_t size()   const { return stride() * stride(); }
    std::size_t at(int i, int j) const {
        return static_cast<std::size_t>(j) * stride() + static_cast<std::size_t>(i);
    }
    double centre(int i) const { return (i - 0.5) * dx; }
};

Grid makeGrid(int n) {
    Grid g{};
    g.n  = n;
    g.dx = DOMAIN_M / n;
    // Guideline limit: dt <= 0.9 / ((|u|+|v|)/dx + 4K/dx^2)
    double dtMax = CFL / (2.0 * WIND_MAX / g.dx + 4.0 * K_DIFF / (g.dx * g.dx));
    // Round the step count UP so that dt never exceeds the limit. The tiny
    // offset stops an exact 320 stored as 320.0000000001 from becoming 321.
    g.stepsPerHour = static_cast<int>(std::ceil(3600.0 / dtMax - 1e-9));
    g.dt = 3600.0 / g.stepsPerHour;
    return g;
}

// ---------------------------------------------------------------------------
// 4. Weather input: hourly wind and one background PM2.5 value
// ---------------------------------------------------------------------------
struct Weather {
    std::vector<double> u, v;            // m/s, one value per forecast hour
    double background = 60.0;            // ug/m^3
    std::string source;
};

double clampWind(double w) { return std::max(-WIND_MAX, std::min(WIND_MAX, w)); }

// Hours since 1970 from "YYYY-MM-DD HH:MM:SS" (standard civil-date formula).
long long hourIndex(const std::string& t) {
    int y, m, d, h;
    if (std::sscanf(t.c_str(), "%d-%d-%d %d", &y, &m, &d, &h) != 4 ||
        m < 1 || m > 12 || d < 1 || d > 31 || h < 0 || h > 23)
        throw std::runtime_error("bad timestamp '" + t + "'");
    y -= m <= 2;
    long long era = y / 400, yoe = y - era * 400;
    long long doy = (153 * (m + (m > 2 ? -3 : 9)) + 2) / 5 + d - 1;
    long long doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    return (era * 146097 + doe - 719468) * 24 + h;
}

std::vector<std::string> splitCsv(std::string line) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    std::vector<std::string> cells;
    std::stringstream ss(line);
    std::string c;
    while (std::getline(ss, c, ',')) cells.push_back(c);
    if (!line.empty() && line.back() == ',') cells.push_back("");
    return cells;
}

Weather loadWeather(const Options& o) {
    std::ifstream in(o.data);
    if (!in) throw std::runtime_error("cannot open data file " + o.data);
    std::string line;
    if (!std::getline(in, line)) throw std::runtime_error("data file is empty");
    auto head = splitCsv(line);
    auto col = [&](const std::string& name) {
        auto it = std::find(head.begin(), head.end(), name);
        if (it == head.end()) throw std::runtime_error("missing column " + name);
        return static_cast<std::size_t>(it - head.begin());
    };
    const auto cT = col("timestamp"), cC = col("city"), cP = col("pm2_5"),
               cS = col("wind_speed"), cD = col("wind_direction");

    struct Row { double pm, speed, dir; };
    std::map<long long, Row> rows;
    while (std::getline(in, line)) {
        auto c = splitCsv(line);
        if (c.size() != head.size() || c[cC] != "Lahore") continue;
        rows[hourIndex(c[cT])] = { parseDouble(c[cP], "pm2_5"),
                                   parseDouble(c[cS], "wind_speed"),
                                   parseDouble(c[cD], "wind_direction") };
    }
    auto get = [&](long long h) -> const Row& {
        auto it = rows.find(h);
        if (it == rows.end())
            throw std::runtime_error("CSV has no Lahore row for an hour needed by --start " + o.start);
        return it->second;
    };

    Weather w;
    const long long h0 = hourIndex(o.start);
    // Background: mean of the 24 hours BEFORE the start, so that the run never
    // uses pollution readings from the period it is forecasting.
    double sum = 0;
    for (int h = 1; h <= 24; ++h) sum += get(h0 - h).pm;
    w.background = 0.5 * sum / 24.0;     // [A] half is regional, half is local
    for (int h = 0; h < o.hours; ++h) {
        const Row& r = get(h0 + h);
        double speed = r.speed / 3.6;    // [A] the CSV wind is in km/h
        double a = r.dir * PI / 180.0;   // direction the wind blows FROM
        w.u.push_back(clampWind(-speed * std::sin(a)));
        w.v.push_back(clampWind(-speed * std::cos(a)));
    }
    w.source = "Kaggle CSV, Lahore rows from " + o.start;
    return w;
}

Weather syntheticWeather(int hours) {
    Weather w;
    for (int h = 0; h < hours; ++h) {    // light easterly wind, daily cycle
        double day = 2.0 * PI * h / 24.0;
        w.u.push_back(clampWind(-1.4 - 0.6 * std::sin(day)));
        w.v.push_back(clampWind(0.5 * std::cos(day)));
    }
    w.source = "generated (no CSV)";
    return w;
}

// ---------------------------------------------------------------------------
// 5. Generated grids: emissions, crop-burning band, population, districts.
//    All are functions of position in metres, so every tier describes the
//    same city. They are SYNTHETIC: the CSV has only one point for Lahore.
// ---------------------------------------------------------------------------
struct City {
    Field emission;                      // steady sources, ug/m^3/s
    Field crop;                          // crop-burning band shape, ug/m^3/s
    Field population;                    // people per cell
    std::vector<std::uint8_t> district;  // 0..8
    std::vector<double> cropInflow;      // eastern boundary shape, 0..1
};

double bump(double x, double y, double cx, double cy, double w) {
    double dx = x - cx, dy = y - cy;
    return std::exp(-(dx * dx + dy * dy) / (2.0 * w * w));
}

City makeCity(const Grid& g) {
    City c;
    c.emission.assign(g.size(), 0.0);
    c.crop.assign(g.size(), 0.0);
    c.population.assign(g.size(), 0.0);
    c.district.assign(g.size(), 0);
    c.cropInflow.assign(g.stride(), 0.0);
    const double mid = DOMAIN_M / 2;
    // Kilns and factories: x, y (m) and strength
    const std::array<std::array<double, 3>, 6> plants = {{
        {{78000, 72000, 0.016}}, {{42000, 48000, 0.014}}, {{66000, 36000, 0.018}},
        {{88000, 54000, 0.015}}, {{50000, 84000, 0.012}}, {{30000, 66000, 0.010}} }};
    for (int j = 1; j <= g.n; ++j) {
        const double y = g.centre(j);
        for (int i = 1; i <= g.n; ++i) {
            const double x = g.centre(i);
            const std::size_t k = g.at(i, j);
            const double urban = bump(x, y, mid, mid, 14000);
            // Two main roads crossing in the city, strongest in the centre
            const double road = std::exp(-std::pow((x - mid) / 1500, 2))
                              + std::exp(-std::pow((y - mid) / 1500, 2));
            double e = 0.0030 * urban + 0.0025 * road * bump(x, y, mid, mid, 25000);
            for (const auto& p : plants) e += p[2] * bump(x, y, p[0], p[1], 1500);
            c.emission[k] = e;
            c.crop[k] = 0.0040 * std::exp(-(DOMAIN_M - x) / 6000);
            const double km2 = g.dx * g.dx / 1e6;
            c.population[k] = (300.0 + 9000.0 * urban) * km2;
            const int di = std::min(2, static_cast<int>(3 * x / DOMAIN_M));
            const int dj = std::min(2, static_cast<int>(3 * y / DOMAIN_M));
            c.district[k] = static_cast<std::uint8_t>(3 * dj + di);
        }
        c.cropInflow[j] = 0.4 + 0.6 * std::exp(-std::pow((y - 0.6 * DOMAIN_M) / 25000, 2));
    }
    return c;
}

// Burning peaks in the evening. h is the forecast hour; hour 0 is 6 pm.
double cropActivity(int h) { return 0.5 + 0.5 * std::cos(2.0 * PI * (h - 2) / 24.0); }

// ---------------------------------------------------------------------------
// 6. Ensemble: member 0 is unperturbed, others rotate and scale the wind
// ---------------------------------------------------------------------------
Weather perturb(const Weather& base, int member, std::uint64_t seed) {
    if (member == 0) return base;
    std::mt19937_64 rng(seed * 1000003ULL + static_cast<std::uint64_t>(member));
    // Uniform numbers are built by hand because std::*_distribution may give
    // different values on different compilers.
    auto uniform = [&]() { return static_cast<double>(rng() >> 11) * (2.0 / 9007199254740992.0) - 1.0; };
    const double scale = 1.0 + 0.30 * uniform();          // +/- 30 % speed
    const double turn  = 25.0 * uniform() * PI / 180.0;   // +/- 25 degrees
    Weather w = base;
    for (std::size_t h = 0; h < w.u.size(); ++h) {
        const double u = base.u[h] * scale, v = base.v[h] * scale;
        w.u[h] = clampWind(u * std::cos(turn) - v * std::sin(turn));
        w.v[h] = clampWind(u * std::sin(turn) + v * std::cos(turn));
    }
    return w;
}

// ---------------------------------------------------------------------------
// 7. Boundary halo and the stencil update
// ---------------------------------------------------------------------------
// Where wind blows in, the halo holds the inflow concentration. Where it blows
// out, the halo copies the edge cell (zero gradient).
void fillHalo(const Grid& g, Field& C, double u, double v, double background,
              const std::vector<double>& eastInflow) {
    const int n = g.n;
    for (int k = 1; k <= n; ++k) {
        C[g.at(0, k)]     = u > 0 ? background    : C[g.at(1, k)];   // west
        C[g.at(n + 1, k)] = u < 0 ? eastInflow[k] : C[g.at(n, k)];   // east
        C[g.at(k, 0)]     = v > 0 ? background    : C[g.at(k, 1)];   // south
        C[g.at(k, n + 1)] = v < 0 ? background    : C[g.at(k, n)];   // north
    }
}

// One time step. Reads only `old` and writes only `next`: every cell needs its
// neighbours' values from the SAME earlier time, so two buffers are required.
// After that no cell depends on another cell of the same step.
void step(const Grid& g, const Field& old, Field& next, const Field& S,
          double u, double v, double K, double lambda) {
    const double diff = K / (g.dx * g.dx);
    // Upwind split: exactly one of each pair is non-zero, so no branch is
    // needed inside the loop.
    const double uw = std::max(u, 0.0) / g.dx, ue = std::min(u, 0.0) / g.dx;
    const double vs = std::max(v, 0.0) / g.dx, vn = std::min(v, 0.0) / g.dx;
    const double dt = g.dt;
    const std::size_t w = g.stride();
    for (int j = 1; j <= g.n; ++j) {
        const double* c   = old.data() + g.at(0, j);
        const double* src = S.data() + g.at(0, j);
        double*       out = next.data() + g.at(0, j);
        const double* so  = c - w;       // row to the south
        const double* no  = c + w;       // row to the north
        for (int i = 1; i <= g.n; ++i) {
            const double lap = c[i + 1] + c[i - 1] + no[i] + so[i] - 4.0 * c[i];
            const double adv = uw * (c[i] - c[i - 1]) + ue * (c[i + 1] - c[i])
                             + vs * (c[i] - so[i])    + vn * (no[i] - c[i]);
            out[i] = c[i] + dt * (diff * lap - adv - lambda * c[i] + src[i]);
        }
    }
}

// ---------------------------------------------------------------------------
// 8. Hourly reductions
// ---------------------------------------------------------------------------
struct Hotspot { double value; int i, j; };

struct HourStats {
    std::array<double, DISTRICTS> mean{}, max{};
    double exposure = 0;                 // population-weighted mean PM2.5
    long long above1 = 0, above2 = 0;    // cells above each threshold
    std::vector<Hotspot> top;            // highest first
};

// Higher value first; ties go to the southern, then western cell. A fixed tie
// rule keeps the list identical when later versions visit cells in any order.
bool hotter(const Hotspot& a, const Hotspot& b) {
    if (a.value != b.value) return a.value > b.value;
    if (a.j != b.j) return a.j < b.j;
    return a.i < b.i;
}

HourStats reduceField(const Grid& g, const Field& C, const City& city) {
    HourStats s;
    std::array<double, DISTRICTS> sum{};
    std::array<long long, DISTRICTS> cells{};
    double weighted = 0, people = 0;
    s.top.reserve(HOTSPOTS + 1);
    for (int j = 1; j <= g.n; ++j) {
        for (int i = 1; i <= g.n; ++i) {
            const std::size_t k = g.at(i, j);
            const double c = C[k];
            const int d = city.district[k];
            sum[d] += c;
            ++cells[d];
            s.max[d] = std::max(s.max[d], c);
            weighted += c * city.population[k];
            people   += city.population[k];
            s.above1 += c > THRESH1;
            s.above2 += c > THRESH2;
            // Heap of the 20 hottest cells, with the coolest of them in front
            const Hotspot h{c, i, j};
            if (s.top.size() < HOTSPOTS) {
                s.top.push_back(h);
                std::push_heap(s.top.begin(), s.top.end(), hotter);
            } else if (hotter(h, s.top.front())) {
                std::pop_heap(s.top.begin(), s.top.end(), hotter);
                s.top.back() = h;
                std::push_heap(s.top.begin(), s.top.end(), hotter);
            }
        }
    }
    std::sort(s.top.begin(), s.top.end(), hotter);
    for (int d = 0; d < DISTRICTS; ++d) s.mean[d] = cells[d] ? sum[d] / cells[d] : 0;
    s.exposure = people > 0 ? weighted / people : 0;
    return s;
}

// Average to the 1 km public grid and keep the highest hourly value per cell.
void updatePeakMap(const Grid& g, const Field& C, std::vector<double>& peak) {
    const int b = g.n / MAP_N;           // fine cells per 1 km cell
    for (int J = 0; J < MAP_N; ++J)
        for (int I = 0; I < MAP_N; ++I) {
            double sum = 0;
            for (int j = J * b + 1; j <= (J + 1) * b; ++j)
                for (int i = I * b + 1; i <= (I + 1) * b; ++i) sum += C[g.at(i, j)];
            double& p = peak[static_cast<std::size_t>(J) * MAP_N + I];
            p = std::max(p, sum / (b * b));
        }
}

// ---------------------------------------------------------------------------
// 9. Run one ensemble member
// ---------------------------------------------------------------------------
struct Profile {
    double source = 0, halo = 0, stencil = 0, reduce = 0;
    double total() const { return source + halo + stencil + reduce; }
};
struct Result {
    std::vector<HourStats> hourly;
    std::vector<double> peak;            // 1 km map of 48-hour maxima
    Field field;                         // final concentration
    Profile time;
};

Result runMember(const Grid& g, const City& city, const Weather& w) {
    Result r;
    Field cur(g.size(), w.background), next(g.size(), w.background), S(g.size(), 0.0);
    std::vector<double> inflow(g.stride(), w.background);
    r.peak.assign(static_cast<std::size_t>(MAP_N) * MAP_N, 0.0);
    r.hourly.reserve(w.u.size());
    Timer t;
    for (std::size_t h = 0; h < w.u.size(); ++h) {
        const double u = w.u[h], v = w.v[h], burn = cropActivity(static_cast<int>(h));
        for (std::size_t k = 0; k < S.size(); ++k) S[k] = city.emission[k] + burn * city.crop[k];
        for (int j = 1; j <= g.n; ++j)
            inflow[j] = w.background + 180.0 * burn * city.cropInflow[j];   // [A]
        r.time.source += t.lap();
        for (int s = 0; s < g.stepsPerHour; ++s) {
            fillHalo(g, cur, u, v, w.background, inflow);
            r.time.halo += t.lap();
            step(g, cur, next, S, u, v, K_DIFF, LAMBDA);
            std::swap(cur, next);        // pointer swap, no copying
            r.time.stencil += t.lap();
        }
        r.hourly.push_back(reduceField(g, cur, city));
        updatePeakMap(g, cur, r.peak);
        r.time.reduce += t.lap();
    }
    for (double c : cur)
        if (!std::isfinite(c)) throw std::runtime_error("field became NaN or infinite");
    r.field = std::move(cur);
    return r;
}

// ---------------------------------------------------------------------------
// 10. Output files. 17 significant digits reproduce a double exactly.
// ---------------------------------------------------------------------------
std::ofstream openOut(const std::string& path) {
    std::ofstream f(path);
    if (!f) throw std::runtime_error("cannot write " + path + " (does the folder exist?)");
    f.precision(17);
    return f;
}
void closeOut(std::ofstream& f, const std::string& path) {
    f.close();
    if (!f) throw std::runtime_error("write failed for " + path);
}

void writeResults(const Options& o, const Grid& g, const std::vector<Result>& all) {
    const std::string base = o.out + "/" + o.tier + "_";
    {
        const std::string path = base + "hourly_stats.csv";
        auto f = openOut(path);
        f << "member,hour,exposure,cells_above_150,cells_above_250";
        for (int d = 1; d <= DISTRICTS; ++d) f << ",mean_d" << d << ",max_d" << d;
        f << '\n';
        for (std::size_t m = 0; m < all.size(); ++m)
            for (std::size_t h = 0; h < all[m].hourly.size(); ++h) {
                const auto& s = all[m].hourly[h];
                f << m << ',' << h + 1 << ',' << s.exposure << ',' << s.above1 << ',' << s.above2;
                for (int d = 0; d < DISTRICTS; ++d) f << ',' << s.mean[d] << ',' << s.max[d];
                f << '\n';
            }
        closeOut(f, path);
    }
    {
        const std::string path = base + "hotspots.csv";
        auto f = openOut(path);
        f << "member,hour,rank,x_km,y_km,pm2_5\n";
        for (std::size_t m = 0; m < all.size(); ++m)
            for (std::size_t h = 0; h < all[m].hourly.size(); ++h) {
                int rank = 0;
                for (const auto& p : all[m].hourly[h].top)
                    f << m << ',' << h + 1 << ',' << ++rank << ',' << g.centre(p.i) / 1000
                      << ',' << g.centre(p.j) / 1000 << ',' << p.value << '\n';
            }
        closeOut(f, path);
    }
    {   // Share of members whose 1 km mean passes the threshold in any hour
        const std::string path = base + "exceedance_1km.csv";
        auto f = openOut(path);
        f << "x_km,y_km,p_above_150,p_above_250\n";
        for (int J = 0; J < MAP_N; ++J)
            for (int I = 0; I < MAP_N; ++I) {
                int a = 0, b = 0;
                for (const auto& r : all) {
                    const double p = r.peak[static_cast<std::size_t>(J) * MAP_N + I];
                    a += p > THRESH1;
                    b += p > THRESH2;
                }
                const double M = static_cast<double>(all.size());
                f << I + 0.5 << ',' << J + 0.5 << ',' << a / M << ',' << b / M << '\n';
            }
        closeOut(f, path);
    }
    if (g.n <= 480) {                    // final field of member 0, small tiers only
        const std::string path = base + "final_field.csv";
        auto f = openOut(path);
        f << "i,j,pm2_5\n";
        for (int j = 1; j <= g.n; ++j)
            for (int i = 1; i <= g.n; ++i)
                f << i << ',' << j << ',' << all[0].field[g.at(i, j)] << '\n';
        closeOut(f, path);
    }
}

// ---------------------------------------------------------------------------
// 11. Self-tests
// ---------------------------------------------------------------------------
int failures = 0;
void check(const std::string& name, bool ok, const std::string& detail) {
    std::cout << (ok ? "  [PASS] " : "  [FAIL] ") << name << " - " << detail << '\n';
    failures += !ok;
}
std::string num(double v, int digits = 3) {
    std::ostringstream s; s.precision(digits); s << v; return s.str();
}
double maxDiff(const Grid& g, const Field& a, const Field& b) {
    double m = 0;
    for (int j = 1; j <= g.n; ++j)
        for (int i = 1; i <= g.n; ++i) m = std::max(m, std::fabs(a[g.at(i, j)] - b[g.at(i, j)]));
    return m;
}

// Second implementation, written directly from the guideline formula with a
// plain wind-direction test. It shares no arithmetic with step().
void stepDirect(const Grid& g, const Field& C, Field& N, const Field& S, double u, double v) {
    for (int i = 1; i <= g.n; ++i)
        for (int j = 1; j <= g.n; ++j) {
            const double c = C[g.at(i, j)], e = C[g.at(i + 1, j)], w = C[g.at(i - 1, j)],
                         n = C[g.at(i, j + 1)], s = C[g.at(i, j - 1)];
            double A = 0;
            if (u >= 0) A += u * (c - w) / g.dx; else A += u * (e - c) / g.dx;
            if (v >= 0) A += v * (c - s) / g.dx; else A += v * (n - c) / g.dx;
            N[g.at(i, j)] = c + g.dt * (K_DIFF * (e + w + n + s - 4 * c) / (g.dx * g.dx)
                                        - A - LAMBDA * c + S[g.at(i, j)]);
        }
}

// Error against the exact moving and spreading Gaussian after 4 hours.
double gaussianError(int n) {
    Grid g = makeGrid(n);
    const double u = 1.5, v = -1.0, s0 = 8000, x0 = 45000, y0 = 70000, T = 4 * 3600.0;
    Field a(g.size(), 0.0), b(g.size(), 0.0), zero(g.size(), 0.0);
    std::vector<double> in(g.stride(), 0.0);
    for (int j = 1; j <= n; ++j)
        for (int i = 1; i <= n; ++i) a[g.at(i, j)] = 100 * bump(g.centre(i), g.centre(j), x0, y0, s0);
    for (int k = 0; k < 4 * g.stepsPerHour; ++k) {
        fillHalo(g, a, u, v, 0.0, in);
        step(g, a, b, zero, u, v, K_DIFF, 0.0);
        std::swap(a, b);
    }
    const double var = s0 * s0 + 2 * K_DIFF * T;
    double err = 0;
    for (int j = 1; j <= n; ++j)
        for (int i = 1; i <= n; ++i) {
            const double exact = 100 * s0 * s0 / var *
                bump(g.centre(i), g.centre(j), x0 + u * T, y0 + v * T, std::sqrt(var));
            err += std::fabs(a[g.at(i, j)] - exact);
        }
    return err / (static_cast<double>(n) * n);
}

bool selfTests() {
    failures = 0;
    std::cout << "Self-tests\n";
    {   // T1: guideline work table
        const int n[4] = {120, 480, 1200, 2400}, want[4] = {1200, 5232, 15360, 38400};
        bool ok = true; std::string got;
        for (int k = 0; k < 4; ++k) {
            const int s = makeGrid(n[k]).stepsPerHour * 48;
            ok = ok && s == want[k];
            got += (k ? ", " : "") + std::to_string(s);
        }
        check("T1 steps for 48 h match the guideline table", ok, got);
    }
    const Grid g = makeGrid(120);
    const City city = makeCity(g);
    {   // T2: a uniform field with no source or decay must not change
        Field a(g.size(), 75.0), b = a, zero(g.size(), 0.0);
        std::vector<double> in(g.stride(), 75.0);
        for (int k = 0; k < 200; ++k) {
            fillHalo(g, a, 2, -1, 75.0, in);
            step(g, a, b, zero, 2, -1, K_DIFF, 0.0); std::swap(a, b);
        }
        const double d = maxDiff(g, a, Field(g.size(), 75.0));
        check("T2 uniform field stays uniform", d < 1e-9, "max change " + num(d));
    }
    {   // T3: decay only has the exact discrete answer C0 (1 - lambda dt)^k
        Field a(g.size(), 100.0), b = a, zero(g.size(), 0.0);
        std::vector<double> in(g.stride(), 0.0);
        for (int k = 0; k < 200; ++k) {
            fillHalo(g, a, 0, 0, 0.0, in);
            step(g, a, b, zero, 0, 0, K_DIFF, LAMBDA); std::swap(a, b);
        }
        const double want = 100 * std::pow(1 - LAMBDA * g.dt, 200);
        const double d = maxDiff(g, a, Field(g.size(), want));
        check("T3 decay matches the exact discrete value", d < 1e-9, "max error " + num(d));
    }
    {   // T4: with closed edges, no wind and no decay, mass is conserved
        Field a = city.emission, b = a, zero(g.size(), 0.0);
        std::vector<double> in(g.stride(), 0.0);
        auto mass = [&](const Field& f) {
            double m = 0;
            for (int j = 1; j <= g.n; ++j) for (int i = 1; i <= g.n; ++i) m += f[g.at(i, j)];
            return m;
        };
        const double m0 = mass(a);
        for (int k = 0; k < 500; ++k) {
            fillHalo(g, a, 0, 0, 0.0, in);
            step(g, a, b, zero, 0, 0, K_DIFF, 0.0); std::swap(a, b);
        }
        const double rel = std::fabs(mass(a) / m0 - 1);
        check("T4 diffusion conserves mass", rel < 1e-12, "relative change " + num(rel));
    }
    {   // T5: fast kernel against the direct one, all four wind quadrants
        double worst = 0;
        for (int q = 0; q < 4; ++q) {
            const double u = q & 1 ? -2.3 : 2.3, v = q & 2 ? -1.1 : 1.1;
            Field a(g.size(), 50.0), b = a, c = a, d = a;
            std::vector<double> in(g.stride(), 120.0);
            for (int k = 0; k < 100; ++k) {
                fillHalo(g, a, u, v, 50.0, in); step(g, a, b, city.emission, u, v, K_DIFF, LAMBDA); std::swap(a, b);
                fillHalo(g, c, u, v, 50.0, in); stepDirect(g, c, d, city.emission, u, v);          std::swap(c, d);
            }
            worst = std::max(worst, maxDiff(g, a, c));
        }
        check("T5 kernel agrees with a second implementation", worst < 1e-9, "max difference " + num(worst));
    }
    {   // T6: error must fall as the grid is refined (first-order scheme)
        const double e1 = gaussianError(120), e2 = gaussianError(240), e3 = gaussianError(480);
        check("T6 converges to the exact Gaussian", e2 < 0.7 * e1 && e3 < 0.7 * e2,
              "mean error " + num(e1) + " -> " + num(e2) + " -> " + num(e3));
    }
    {   // T7: dependence evidence - updating in place gives a different answer
        Field a(g.size(), 50.0), b = a, c = a;
        std::vector<double> in(g.stride(), 120.0);
        for (int k = 0; k < 100; ++k) {
            fillHalo(g, a, 2.3, 1.1, 50.0, in); step(g, a, b, city.emission, 2.3, 1.1, K_DIFF, LAMBDA); std::swap(a, b);
            fillHalo(g, c, 2.3, 1.1, 50.0, in); stepDirect(g, c, c, city.emission, 2.3, 1.1);
        }
        const double d = maxDiff(g, a, c);
        check("T7 in-place update is wrong (two buffers needed)", d > 1e-6, "differs by up to " + num(d) + " ug/m^3");
    }
    {   // T8: reductions on a field with known answers
        Field f(g.size(), 10.0);
        f[g.at(5, 7)] = 300; f[g.at(100, 90)] = 200; f[g.at(3, 7)] = 200; f[g.at(1, 1)] = 150;
        const HourStats s = reduceField(g, f, city);
        const bool ok = s.above1 == 3 && s.above2 == 1 && s.max[0] == 300 && s.top.size() == 20 &&
                        s.top[0].i == 5 && s.top[1].i == 3 && s.top[2].i == 100 && s.top[3].value == 150 &&
                        std::fabs(s.mean[4] - 10) < 1e-12 && std::fabs(s.mean[0] - (1600 * 10 + 290 + 190 + 140) / 1600.0) < 1e-9;
        check("T8 reductions, thresholds and tie rule", ok, "known field gives known answers");
    }
    {   // T9: full run is repeatable, finite and non-negative
        const Weather w = syntheticWeather(6);
        const Result a = runMember(g, city, w), b = runMember(g, city, w);
        const double lo = *std::min_element(a.field.begin(), a.field.end());
        check("T9 repeat run is bit-identical, no negatives", a.field == b.field && lo >= 0, "minimum " + num(lo));
    }
    std::cout << (failures ? "  SELF-TESTS FAILED\n" : "  All self-tests passed\n") << '\n';
    return failures == 0;
}

// ---------------------------------------------------------------------------
// 12. Timing, performance model and Amdahl table
// ---------------------------------------------------------------------------
// Runs member 0 `reps` times and keeps the fastest run's profile.
Result timedRun(const Grid& g, const City& c, const Weather& w, int reps) {
    Result best = runMember(g, c, w);
    for (int r = 1; r < reps; ++r) {
        Result x = runMember(g, c, w);
        if (x.time.total() < best.time.total()) best = std::move(x);
    }
    return best;
}

void printProfile(const Profile& p, double cellUpdates) {
    auto line = [&](const char* name, double s) {
        std::printf("    %-22s %10.4f s  %6.2f %%\n", name, s, 100 * s / p.total());
    };
    line("stencil", p.stencil);
    line("halo", p.halo);
    line("hourly reductions", p.reduce);
    line("source update", p.source);
    std::printf("    %-22s %10.4f s\n", "total", p.total());
    std::printf("    stencil speed          %10.1f million cell updates/s\n", cellUpdates / p.stencil / 1e6);
}

// Calibrate cost per operation on tier S, predict tier M, then measure tier M.
void performanceModel(const Weather& w, int reps) {
    const Grid gs = makeGrid(120), gm = makeGrid(480);
    const Result s = timedRun(gs, makeCity(gs), w, reps);
    const double H = static_cast<double>(w.u.size());
    auto cells   = [](const Grid& g) { return static_cast<double>(g.n) * g.n; };
    auto updates = [&](const Grid& g) { return cells(g) * g.stepsPerHour * H; };
    auto edges   = [&](const Grid& g) { return 4.0 * g.n * g.stepsPerHour * H; };
    const double a = s.time.stencil / updates(gs);
    const double b = s.time.halo / edges(gs);
    const double r = (s.time.reduce + s.time.source) / (cells(gs) * H);
    auto predict = [&](const Grid& g) { return a * updates(g) + b * edges(g) + r * cells(g) * H; };

    std::printf("Performance model  T = a*updates + b*edge_cells + r*cells*hours\n");
    std::printf("  calibrated on tier S (minimum of %d runs): a = %.3f ns, b = %.3f ns, r = %.3f ns\n",
                reps, a * 1e9, b * 1e9, r * 1e9);
    const Result m = timedRun(gm, makeCity(gm), w, reps);
    std::printf("  tier S measured  %8.3f s\n", s.time.total());
    std::printf("  tier M predicted %8.3f s, measured %.3f s, prediction error %+.1f %%\n",
                predict(gm), m.time.total(), 100 * (predict(gm) / m.time.total() - 1));
    // For the big tiers use the cost measured on M, whose arrays are larger
    const double am = m.time.stencil / updates(gm);
    for (const char* t : {"L", "XL"}) {
        const Grid g = makeGrid(gridSize(t));
        std::printf("  tier %-2s estimate  %8.1f s per member (cost taken from M; not measured here)\n",
                    t, am * updates(g) + b * edges(g) + r * cells(g) * H);
    }
    std::printf("  tier M profile\n");
    printProfile(m.time, updates(gm));

    // Case A: only the stencil runs in parallel. Everything else is serial.
    const double f = 1 - m.time.stencil / m.time.total();
    std::printf("Amdahl bound, tier M, if only the stencil is parallel: f = %.4f\n", f);
    std::printf("      p   speedup   efficiency\n");
    for (int p : {2, 4, 8, 16, 32})
        std::printf("    %3d  %8.2f  %9.1f %%\n", p, 1 / (f + (1 - f) / p), 100 / (f + (1 - f) / p) / p);
    std::printf("    limit %7.1f\n", 1 / f);
}

// ---------------------------------------------------------------------------
// 13. Compare two CSV files (for the instructor's reference output)
// ---------------------------------------------------------------------------
int compareFiles(const Options& o) {
    std::ifstream A(o.cmpA), B(o.cmpB);
    if (!A) throw std::runtime_error("cannot open " + o.cmpA);
    if (!B) throw std::runtime_error("cannot open " + o.cmpB);
    std::string la, lb;
    long long row = 0, bad = 0, values = 0;
    double worst = 0;
    while (true) {
        const bool ga = static_cast<bool>(std::getline(A, la)), gb = static_cast<bool>(std::getline(B, lb));
        if (!ga && !gb) break;
        ++row;
        if (ga != gb) { std::cout << "different number of rows, first at line " << row << "\nMISMATCH\n"; return 1; }
        const auto ca = splitCsv(la), cb = splitCsv(lb);
        if (ca.size() != cb.size()) { std::cout << "different number of columns at line " << row << "\nMISMATCH\n"; return 1; }
        for (std::size_t k = 0; k < ca.size(); ++k) {
            ++values;
            char *ea = nullptr, *eb = nullptr;
            const double x = std::strtod(ca[k].c_str(), &ea), y = std::strtod(cb[k].c_str(), &eb);
            const bool numeric = ea != ca[k].c_str() && *ea == '\0' && eb != cb[k].c_str() && *eb == '\0';
            const double diff = numeric ? std::fabs(x - y) : 0;
            // Written so that a NaN counts as a mismatch
            const bool same = numeric ? diff <= o.atol + o.rtol * std::fabs(y) : ca[k] == cb[k];
            if (numeric) worst = std::max(worst, diff);
            if (!same && ++bad <= 5)
                std::cout << "  line " << row << " column " << k + 1 << ": " << ca[k] << " vs " << cb[k] << '\n';
        }
    }
    std::cout << values << " values compared, " << bad << " outside tolerance, largest difference " << worst << '\n';
    const bool ok = bad == 0 && values > 0;
    std::cout << (ok ? "MATCH\n" : "MISMATCH\n");
    return ok ? 0 : 1;
}

// ---------------------------------------------------------------------------
// 14. Main
// ---------------------------------------------------------------------------
int main(int argc, char** argv) try {
    const Options o = parseOptions(argc, argv);
    if (!o.cmpA.empty()) return compareFiles(o);
    if (o.selftest) return selfTests() ? 0 : 1;
    if (argc == 1 && !selfTests()) return 1;

    Timer clock;
    Weather base;
    if (o.synthetic) {
        base = syntheticWeather(o.hours);
    } else if (argc == 1 && !std::ifstream(o.data)) {
        // Plain run in an online IDE without the CSV. With any option given, a
        // missing file is an error instead, so it cannot go unnoticed.
        std::cout << "NOTE: " << o.data << " not found, using generated weather.\n\n";
        base = syntheticWeather(o.hours);
    } else {
        base = loadWeather(o);
    }
    if (o.model) { performanceModel(base, o.reps); return 0; }

    const Grid g = makeGrid(gridSize(o.tier));
    const City city = makeCity(g);
    const double tInput = clock.lap();

    std::cout << "SmogCast serial run\n  weather    " << base.source << '\n';
    std::printf("  background %.1f ug/m^3\n", base.background);
    std::printf("  tier %s     %d x %d cells, dx = %.0f m, dt = %.3f s, %d steps/hour\n",
                o.tier.c_str(), g.n, g.n, g.dx, g.dt, g.stepsPerHour);
    std::printf("  members    %d, hours %d, repetitions %d\n\n", o.members, o.hours, o.reps);

    std::vector<Result> all;
    Profile sum;
    for (int m = 0; m < o.members; ++m) {
        all.push_back(timedRun(g, city, perturb(base, m, o.seed), o.reps));
        const Profile& p = all.back().time;
        sum.source += p.source; sum.halo += p.halo; sum.stencil += p.stencil; sum.reduce += p.reduce;
        if (m > 0) { all.back().field.clear(); all.back().field.shrink_to_fit(); }
    }
    clock.lap();
    if (!o.out.empty()) writeResults(o, g, all);
    const double tOutput = clock.lap();

    const auto& hr = all[0].hourly;
    std::cout << "  Member 0, every 6 hours\n    hour  exposure  cells>150  cells>250   hottest cell (km east, km north)\n";
    for (std::size_t h = 0; h < hr.size(); ++h)
        if ((h + 1) % 6 == 0 || h + 1 == hr.size())
            std::printf("    %4zu  %8.2f  %9lld  %9lld   %7.2f at (%.2f, %.2f)\n", h + 1, hr[h].exposure,
                        hr[h].above1, hr[h].above2, hr[h].top[0].value,
                        g.centre(hr[h].top[0].i) / 1000, g.centre(hr[h].top[0].j) / 1000);
    std::cout << "\n  Final hour, district mean / max (ug/m^3)\n";
    for (int d = 0; d < DISTRICTS; ++d)
        std::printf("    district %d  %7.2f / %7.2f\n", d + 1, hr.back().mean[d], hr.back().max[d]);

    const double updates = static_cast<double>(g.n) * g.n * g.stepsPerHour * o.hours * o.members;
    std::printf("\n  Profile (fastest repetition, all members, %.4g cell updates)\n", updates);
    printProfile(sum, updates);
    std::printf("    input and grid setup   %10.4f s\n    output files           %10.4f s\n", tInput, tOutput);
    return 0;
} catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << '\n';
    return 2;
}
