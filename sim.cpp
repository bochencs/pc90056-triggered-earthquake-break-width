#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
constexpr int bins = 300, models = 16;
constexpr double widths[] = {0,  .02, .05, .1,  .15, .2, .3, .4,
                             .6, .8,  1,   1.5, 2,   3,  5,  -1};
constexpr double ky = 111.195, kx = ky * cos(34.25 * M_PI / 180), eps = .000285;
double offset;
struct Seed {
  double time, east, north, mag, retention;
};
vector<Seed> design;
struct Event {
  double time, east, north, mag;
  bool target;
  double scale, rate;
};
struct Pair {
  int index;
  double mass;
};
struct Row {
  int bin, quarter, mask;
  double bg;
  vector<Pair> mix;
};
struct Setting {
  int truth;
  double delta = .417, noise = 0, location = 0, shift = 0, factor = 1;
  bool physical = false, hyp = false;
};
double shape(double diff, double width, bool hyp) {
  if (width < 0)
    return 0;
  if (hyp)
    return hypot(diff, width / 2);
  return abs(diff) >= width / 2 ? abs(diff) : diff * diff / width + width / 4;
}
double square(double value) { return value * value; }
int cell(const Event &event) {
  return int(event.east * 2 / kx) + 8 * int(event.north * 2 / ky);
}
struct Catalog {
  mt19937_64 rng;
  normal_distribution<double> gaussian;
  Setting setting;
  vector<Event> events;
  vector<Row> rows;
  vector<int> centers;
  double uniform() { return generate_canonical<double, 53>(rng); }
  double normal() { return gaussian(rng); }
  double draw(double parent) {
    double delta = parent < 0 ? 0 : setting.delta,
           beta = parent < 0 ? 2.261758 : 2.175761;
    double slope = beta - delta, width = widths[setting.truth];
    while (true) {
      double value =
          floor(-100 * log(1 - uniform() * (1 - exp(-3 * slope))) / slope) /
          100;
      if (uniform() <
          exp(-delta *
              (value + shape(value + 1.5 - parent, width, setting.hyp) -
               shape(1.5 - parent, width, setting.hyp))))
        return value + 1.5;
    }
  }
  void generate() {
    vector<Seed> pool, large;
    for (auto seed : design)
      if (seed.mag >= 4)
        large.push_back(seed);
    pool = large;
    for (auto seed : design)
      if (seed.mag < 4) {
        int count =
            poisson_distribution<int>(.70 / max(.07, seed.retention))(rng);
        while (count--) {
          Seed point = seed;
          point.mag = draw(-1);
          point.time += normal() * .00002;
          point.east += .12 * normal();
          point.north += .12 * normal();
          pool.push_back(point);
        }
      }
    for (size_t idx = 0; idx < pool.size(); idx++) {
      Seed parent = pool[idx];
      int count =
          poisson_distribution<int>(.18 * exp(.871 * (parent.mag - 1.5)))(rng);
      while (count--) {
        double lag = pow(pow(eps, .064) + uniform() * (pow(300 + eps, .064) -
                                                       pow(eps, .064)),
                         1 / .064) -
                     eps;
        double scale = .005 * exp(.8 * (parent.mag - 1.5)), prob = uniform(),
               radius = sqrt(scale * prob / (1 - prob + scale / 2500)),
               angle = 2 * M_PI * uniform();
        if (parent.time + lag < 3653)
          pool.push_back({parent.time + lag, parent.east + radius * cos(angle),
                          parent.north + radius * sin(angle), draw(parent.mag),
                          1});
      }
    }
    for (auto point : pool) {
      double east = point.east + setting.location * normal(),
             north = point.north + setting.location * normal();
      double mark = round(100 * (point.mag + setting.noise * normal())) / 100;
      if (point.time < 0 || east < 0 || north < 0 || east >= 4 * kx ||
          north >= 2.5 * ky || mark < 1.5)
        continue;
      double level = 0;
      for (auto main : large) {
        double lag = point.time - main.time;
        if (lag > 0 && lag <= 1 &&
            square(point.east - main.east) + square(point.north - main.north) <=
                400)
          level = max(level, main.mag - .75 * log10(lag));
      }
      if (level > 0 &&
          uniform() >
              .04 + .48 * erfc((level - offset - setting.shift - point.mag) /
                               (.2 * sqrt(2))))
        continue;
      int method = uniform() < .91 ? 0 : (uniform() < 5. / 1079 ? 1 : 3);
      bool gc = method == 0;
      double horizontal = (gc ? .18 : .6) * abs(normal()),
             rms = .18 * abs(normal());
      if (gc ? horizontal >= 1 : horizontal >= 2 || rms >= .4)
        continue;
      bool target = gc && uniform() < .99 && mark < 4.5 && point.mag < 4;
      events.push_back({point.time, east, north, mark, target});
    }
    sort(events.begin(), events.end(),
         [](auto &left, auto &right) { return left.time < right.time; });
  }
  void weights() {
    double background[40] = {};
    for (auto &event : events)
      if (event.target && event.time < 1096)
        background[cell(event)]++;
    map<int, int> lookup;
    size_t start = 0;
    vector<double> mass(1000);
    for (size_t idx = 0; idx < events.size(); idx++) {
      Event &event = events[idx];
      if (event.target) {
        while (event.time - events[start].time > 300)
          start++;
        double bg = (background[cell(event)] + 1) * .5 / (1096 * .25 * kx * ky),
               total = bg * setting.factor;
        int mask = 0;
        fill_n(mass.begin(), centers.size(), 0.);
        for (size_t prev = start; prev < idx; prev++) {
          auto &source = events[prev];
          double lag = event.time - source.time;
          double radius = square(event.east - source.east) +
                          square(event.north - source.north);
          if (radius > 2500 || lag <= 0)
            continue;
          if (radius <= 400 && source.mag >= 4 && lag <= 1)
            mask = max(mask, lag <= 1. / 24 ? 2 : 1);
          double weight = source.rate * pow(lag + eps, -.936) /
                          square(radius + source.scale);
          mass[index[prev]] += weight;
          total += weight;
        }
        double sample = uniform() * (total - bg * setting.factor + bg) - bg,
               parent = -1;
        Row row{0,
                int(upper_bound(quarters.begin(), quarters.end(), event.time) -
                    quarters.begin()) -
                    1,
                mask, bg * setting.factor / total};
        for (int col = 0; col < int(centers.size()); col++)
          if (mass[col] > 0) {
            if (sample >= 0 && sample < mass[col])
              parent = centers[col] / 100.;
            sample -= mass[col];
            row.mix.push_back({col, mass[col] / total});
          }
        if (!setting.physical)
          event.mag = draw(parent);
        row.bin = lround(event.mag * 100) - 150;
        if (event.time >= 300)
          rows.push_back(move(row));
      }
      int mark = lround(event.mag * 100);
      if (!lookup.count(mark)) {
        lookup[mark] = centers.size();
        centers.push_back(mark);
      }
      event.scale = .005 * exp(.8 * (event.mag - 1.5));
      event.rate = .297 * exp(.871 * (event.mag - 1.5)) * .064 /
                   (pow(300 + eps, .064) - pow(eps, .064)) * event.scale *
                   (2500 + event.scale) / (2500 * M_PI);
      event.mag = mark / 100.;
      index.push_back(lookup[mark]);
    }
  }
  vector<int> index;
  vector<int> quarters = {1096, 1186, 1277, 1369, 1461, 1552, 1643,
                          1735, 1827, 1917, 2008, 2100, 2192, 2282,
                          2373, 2465, 2557, 2647, 2738, 2830, 2922,
                          3013, 3104, 3196, 3288, 3378, 3469, 3561};
  using Params = array<double, 3>;
  struct Law {
    double prob[bins], hinge[bins], mean, expected, var, cov, spread;
  };
  vector<Law> table;
  void update(Params params) {
    for (int col = 0; col <= int(centers.size()); col++) {
      auto &law = table[col];
      double norm = 0, mean = 0, expected = 0, var = 0, cov = 0, spread = 0;
      double slope = col ? params[1] : params[0];
      for (int bin = 0; bin < bins; bin++) {
        double value = bin * .01, hinge = law.hinge[bin],
               prob = exp(-slope * value - params[2] * hinge);
        law.prob[bin] = prob;
        norm += prob;
        mean += prob * value;
        expected += prob * hinge;
        var += prob * value * value;
        cov += prob * value * hinge;
        spread += prob * hinge * hinge;
      }
      law.mean = mean / norm;
      law.expected = expected / norm;
      law.var = var / norm - square(law.mean);
      law.cov = cov / norm - law.mean * law.expected;
      law.spread = spread / norm - square(law.expected);
      for (auto &prob : law.prob)
        prob /= norm;
    }
  }
  Params fit(int model, Params params) {
    for (int col = 0; col < int(table.size()); col++)
      for (int bin = 0; bin < bins; bin++)
        table[col].hinge[bin] =
            col ? shape((bin + 150 - centers[col - 1]) * .01, widths[model],
                        setting.hyp)
                : 0;
    if (model == 15)
      params[2] = 0;
    for (int iteration = 0; iteration < 22; iteration++) {
      update(params);
      double grad0 = 0, grad1 = 0, grad2 = 0, info0 = 0, info1 = 0, info2 = 0,
             cross = 0;
      for (auto &row : rows) {
        if (row.quarter >= 0)
          break;
        int bin = row.bin;
        double back = row.bg * table[0].prob[bin], total = back, first = 0,
               second = 0, var = 0, cov = 0, spread = 0;
        for (auto pair : row.mix) {
          auto &law = table[1 + pair.index];
          double weight = pair.mass * law.prob[bin];
          total += weight;
          first += weight * (law.mean - bin * .01);
          second += weight * (law.expected - law.hinge[bin]);
          var += weight * law.var;
          cov += weight * law.cov;
          spread += weight * law.spread;
        }
        grad0 += back / total * (table[0].mean - bin * .01);
        grad1 += first / total;
        grad2 += second / total;
        info0 += back / total * table[0].var;
        info1 += var / total;
        info2 += spread / total;
        cross += cov / total;
      }
      double delta =
          model == 15
              ? 0
              : clamp(params[2] + (grad2 - cross * grad1 / info1) /
                                      max(1e-8, info2 - cross * cross / info1),
                      0., 1.);
      Params next = {
          clamp(params[0] + grad0 / info0, 1.1, 4.5),
          clamp(params[1] + (grad1 - cross * (delta - params[2])) / info1, 1.1,
                4.5),
          delta};
      double diff = 0;
      for (int idx = 0; idx < 3; idx++)
        diff += abs(next[idx] - params[idx]);
      if (diff < 2e-6)
        return params;
      params = next;
    }
    update(params);
    return params;
  }
  string run() {
    generate();
    weights();
    if (getenv("DUMP_SELECTED")) {
      ofstream dump("selected.txt");
      dump << setprecision(17);
      for (const auto &event : events)
        dump << event.time << ' ' << event.east << ' ' << event.north << ' '
             << event.mag << ' ' << event.target << '\n';
    }
    table.resize(centers.size() + 1);
    double scores[models][28] = {}, masked[models][2] = {};
    Params params = {2.26, 2.18, .35};
    ostringstream output;
    output << setprecision(7) << events.size();
    int count[2] = {}, early = 0, high = 0;
    for (auto &row : rows)
      if (row.quarter >= 0) {
        count[row.quarter >= 16]++;
        if (row.mask == 2 && row.quarter < 16) {
          early++;
          high += row.bin >= 50;
        }
      }
    output << ' ' << count[0] << ' ' << count[1] << ' ' << early << ' ' << high;
    for (int model = 0; model < models; model++) {
      params = fit(model, params);
      if (!model)
        output << ' ' << params[2];
      for (auto &row : rows)
        if (row.quarter >= 0) {
          double mass = row.bg * table[0].prob[row.bin];
          for (auto pair : row.mix)
            mass += pair.mass * table[1 + pair.index].prob[row.bin];
          double score = log(mass);
          scores[model][row.quarter] += score;
          if (row.quarter < 16) {
            if (row.mask < 2)
              masked[model][0] += score;
            if (!row.mask)
              masked[model][1] += score;
          }
        }
    }
    for (int mask = 0; mask < 2; mask++)
      output << ' ' << masked[0][mask] - masked[15][mask];
    for (int period = 0; period < 3; period++) {
      int first = period == 1 ? 16 : 0, last = period == 0 ? 16 : 28;
      for (int model = 0; model < models; model++) {
        double best = 0;
        for (int other = 0; other < models; other++) {
          double sum = 0, norm = 1;
          for (int quarter = first; quarter < last; quarter++) {
            double diff = scores[other][quarter] - scores[model][quarter];
            sum += diff;
            norm += diff * diff;
          }
          best = max(best, sum / sqrt(norm));
          if (model == 15 && !other)
            output << ' ' << sum;
        }
        output << ' ' << best;
      }
    }
    return output.str();
  }
};
int main(int argc, char **argv) {
  ifstream input("design.txt");
  input >> offset;
  Seed seed;
  while (input >> seed.time >> seed.east >> seed.north >> seed.mag >>
         seed.retention) {
    design.push_back(seed);
    if (seed.time < 1096) {
      seed.time += 2557;
      design.push_back(seed);
    }
  }
  assert(design.size() == 20726);
  int reps = stoi(argv[1]);
  vector<Setting> scenarios;
  for (int model = 0; model < 16; model++)
    scenarios.push_back({model, model == 15 ? 0. : .417});
  scenarios.push_back({0, .2085});
  scenarios.push_back({15, 0, 0, 0, 0, 1, true});
  scenarios.push_back({15, 0, 0, 0, 10, 1, true});
  for (double noise : {.05, .1, .15, .2})
    scenarios.push_back({0, .417, noise, 0, 0, 1, true});
  for (double location : {.5, 1., 2.})
    scenarios.push_back({0, .417, 0, location, 0, 1, true});
  for (double shift : {-.25, .25})
    scenarios.push_back({15, 0, 0, 0, shift, 1, true});
  for (double factor : {.25, 4.})
    scenarios.push_back({0, .417, 0, 0, 0, factor});
  for (int model = 0; model < 16; model++)
    scenarios.push_back(
        {model, model == 15 ? 0. : .417, 0, 0, 0, 1, false, true});
  for (int model = 0; model < 15; model++)
    scenarios.push_back({model, .417, 0, 0, 0, 1, true});
  scenarios.push_back({0, .2085, 0, 0, 0, 1, true});
  for (int scenario = stoi(argv[2]); scenario < stoi(argv[3]); scenario++) {
    double start = omp_get_wtime();
    vector<string> results(reps);
#pragma omp parallel for schedule(dynamic)
    for (int rep = 0; rep < reps; rep++) {
      Catalog catalog;
      catalog.rng.seed(876123 + scenario * 100000 + rep);
      catalog.setting = scenarios.at(scenario);
      results[rep] = catalog.run();
    }
    for (int rep = 0; rep < reps; rep++)
      cout << scenario << ' ' << rep << ' ' << results[rep] << '\n';
    cout.flush();
    cerr << scenario << ' ' << omp_get_wtime() - start << endl;
  }
}
