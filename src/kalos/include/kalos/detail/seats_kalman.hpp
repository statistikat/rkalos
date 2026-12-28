#pragma once

// Exact diffuse smoothing of independent UCARIMA components. The observation
// is their sum, with no additional measurement noise. Holding the diffuse
// directions as a basis avoids choosing an arbitrary large initial variance.
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <vector>

#include "kalos/detail/seats_exact_forecasts.hpp"
#include "kalos/detail/seats_ucarima_model.hpp"

namespace kalos::detail::seats_kalman {
namespace xf = seats_xf;
using Matrix = xf::SMat;
using Vector = std::vector<double>;

inline double dot(const Vector& x, const Vector& y) {
  return std::inner_product(x.begin(), x.end(), y.begin(), 0.0);
}

inline Vector product(const Matrix& p, const Vector& x) {
  Vector result(p.n);
  for (int j = 0; j < p.n; ++j)
    for (int i = 0; i < p.n; ++i) result[i] += p.get(i, j) * x[j];
  return result;
}

struct Block {
  int offset;
  xf::ArimaDyn transition;
  Matrix initial, shock;
  Vector delta;
};

inline Block component(int offset, const seats_model::AModel& model, bool mean) {
  const bool empty = model.is_null();
  const Poly one{Vector{1.0}};
  const auto ar = empty ? one : model.ar;
  auto ma = empty ? one : model.get_ma().p;
  auto delta = empty ? one : model.delta;
  const double variance = empty ? 0.0 : model.get_iv();
  if (mean) {
    // One extra diffuse constant in the differenced trend.
    const Poly difference{Vector{1.0, -1.0}};
    delta = p_times(delta, difference);
    ma = p_times(ma, difference);
  }
  const auto full = p_times(ar, delta);
  const int dim = std::max(full.degree(), ma.degree() + 1);
  Matrix initial(dim);
  if (variance > 0) {
    auto acf = xf::Acf::of_polys(ma, ar, variance);
    initial = xf::p0_matrix(variance, acf.values(dim),
                            xf::RatFunc::of(ma, ar).coefficients(dim));
    if (delta.degree()) initial = xf::xsxt(initial, xf::sigma_matrix(delta.c, dim));
  }
  return {offset, {full.c, dim}, std::move(initial),
          xf::v_matrix(xf::RatFunc::of(ma, full).coefficients(dim), variance), delta.c};
}

struct System {
  std::vector<Block> blocks;
  int dim = 0;
  // State positions of trend, seasonal, irregular, series and adjusted series.
  std::array<std::vector<int>, 5> loadings;

  System(const seats_model::UcarimaModel& model, bool mean) {
    for (int i = 0; i < 3; ++i) {
      const bool drift = mean && i == 0;
      if (model.comps[i].is_null() && !drift) continue;
      blocks.push_back(component(dim, model.comps[i], drift));
      loadings[i].push_back(dim);
      loadings[3].push_back(dim);
      if (i != 1) loadings[4].push_back(dim);
      dim += blocks.back().transition.dim;
    }
  }

  void evolve(double* x, bool transpose = false) const {
    for (const auto& block : blocks) {
      auto* a = x + block.offset;
      const auto& t = block.transition;
      if (!transpose) {
        t.tx(a);
      } else {
        const double last = a[t.dim - 1];
        for (int j = t.dim - 1; j > 0; --j) a[j] = a[j - 1];
        a[0] = 0;
        for (int j = 1; j < static_cast<int>(t.phi.size()); ++j)
          a[t.dim - j] -= last * t.phi[j];
      }
    }
  }

  void evolve(Matrix& p, bool transpose = false) const {
    Vector row(dim);
    for (int j = 0; j < dim; ++j) evolve(&p.a[j * dim], transpose);
    for (int i = 0; i < dim; ++i) {
      for (int j = 0; j < dim; ++j) row[j] = p.get(i, j);
      evolve(row.data(), transpose);
      for (int j = 0; j < dim; ++j) p.set(i, j, row[j]);
    }
    for (int j = 0; j < dim; ++j)
      for (int i = 0; i < j; ++i) {
        const double v = (p.get(i, j) + p.get(j, i)) * 0.5;
        p.set(i, j, v);
        p.set(j, i, v);
      }
  }
};

struct Signal {
  double value = 0, variance = 0;
  Vector covariance, diffuse;
};

struct Step {
  std::array<Signal, 5> signals;
  Vector gain;
  double error = 0, variance = 0;
};

struct Output {
  Vector estimates, errors;
};

inline std::array<Output, 5> smooth(const seats_model::UcarimaModel& model, const Vector& y,
                                    bool mean, double scale, int nf, int nb) {
  const System system(model, mean);
  const int dim = system.dim;
  const auto& z = system.loadings[3];
  Matrix p(dim), q(dim);
  Vector state(dim);
  std::vector<Vector> basis;
  for (const auto& block : system.blocks) {
    const int m = block.transition.dim, offset = block.offset;
    for (int j = 0; j < m; ++j)
      for (int i = 0; i < m; ++i) {
        p.set(offset + i, offset + j, block.initial.get(i, j));
        q.set(offset + i, offset + j, block.shock.get(i, j));
      }
    const int d = static_cast<int>(block.delta.size()) - 1;
    for (int k = 0; k < d; ++k) {
      Vector column(dim);
      column[offset + k] = 1.0;
      for (int i = d; i < m; ++i)
        for (int j = 1; j <= d; ++j)
          column[offset + i] -= block.delta[j] * column[offset + i - j];
      basis.push_back(std::move(column));
    }
  }
  const int last = nb + static_cast<int>(y.size());
  const int n = last + nf;
  std::vector<Step> steps(n);
  int diffuse_end = -1;
  for (int t = 0; t < n; ++t) {
    auto& step = steps[t];
    const int rank = static_cast<int>(basis.size());
    if (rank) diffuse_end = t;
    for (int s = 0; s < 5; ++s) {
      auto& signal = step.signals[s];
      signal.covariance.resize(dim);
      signal.diffuse.resize(rank);
      for (int pos : system.loadings[s]) {
        signal.value += state[pos];
        for (int i = 0; i < dim; ++i) signal.covariance[i] += p.get(i, pos);
        for (int j = 0; j < rank; ++j) signal.diffuse[j] += basis[j][pos];
      }
      for (int pos : system.loadings[s]) signal.variance += signal.covariance[pos];
    }

    if (t >= nb && t < last) {
      // Finite and diffuse projections of the one-step observation.
      const auto& series = step.signals[3];
      const Vector projected = series.covariance;
      Vector direction = series.diffuse;
      const double f = step.variance = series.variance;
      const double error = step.error = y[t - nb] - series.value;
      const double infinity = dot(direction, direction);
      const bool diffuse = infinity > 1e-14;
      auto& gain = step.gain;
      gain.resize(dim);
      if (diffuse) {
        for (int j = 0; j < rank; ++j)
          for (int i = 0; i < dim; ++i) gain[i] += basis[j][i] * direction[j] / infinity;
      } else {
        if (!(f > 0)) throw xf::demetra_abort{};
        for (int i = 0; i < dim; ++i) gain[i] = projected[i] / f;
      }
      // During diffuse initialization carry the cross-covariance with
      // earlier signals. Once diffuse rank reaches zero only this time
      // point needs updating; the reverse pass handles all later data.
      for (int a = rank ? 0 : t; a <= t; ++a) {
        for (auto& signal : steps[a].signals) {
          auto& cross = signal.covariance;
          double c = 0;
          for (int pos : z) c += cross[pos];
          const double g = diffuse ? dot(signal.diffuse, direction) / infinity : c / f;
          signal.value += g * error;
          signal.variance += diffuse ? g * (f * g - 2 * c) : -g * c;
          for (int i = 0; i < dim; ++i)
            cross[i] += (diffuse ? (f * g - c) * gain[i] : 0) - g * projected[i];
        }
      }
      for (int j = 0; j < dim; ++j) {
        state[j] += gain[j] * error;
        for (int i = 0; i <= j; ++i) {
          double v = p.get(i, j) - gain[i] * projected[j];
          if (diffuse) v += (f * gain[i] - projected[i]) * gain[j];
          p.set(i, j, v);
          p.set(j, i, v);
        }
      }
      if (diffuse) {
        // Householder reflection isolates the resolved diffuse direction.
        direction[0] += std::copysign(std::sqrt(infinity), direction[0]);
        const double factor = 2.0 / dot(direction, direction);
        for (int a = 0; a <= t; ++a)
          for (auto& signal : steps[a].signals) {
            auto& u = signal.diffuse;
            const double v = factor * dot(u, direction);
            for (int j = 1; j < rank; ++j) u[j] -= v * direction[j];
            u.erase(u.begin());
          }
        for (int i = 0; i < dim; ++i) {
          double v = 0;
          for (int j = 0; j < rank; ++j) v += direction[j] * basis[j][i];
          for (int j = 1; j < rank; ++j) basis[j][i] -= factor * v * direction[j];
        }
        basis.erase(basis.begin());
      }
    }
    if (!basis.empty()) {
      for (auto& column : basis) system.evolve(column.data());
      for (int a = 0; a <= t; ++a)
        for (auto& signal : steps[a].signals) system.evolve(signal.covariance.data());
    }
    system.evolve(state.data());
    system.evolve(p);
    for (std::size_t i = 0; i < p.a.size(); ++i) p.a[i] += q.a[i];
  }
  if (!basis.empty()) throw xf::demetra_abort{};

  // Finite disturbance smoother. The signals in the diffuse prefix have
  // all been conditioned up to diffuse_end and share its backward weights.
  std::array<Output, 5> result;
  for (auto& output : result) {
    output.estimates.resize(n);
    output.errors.resize(n);
  }
  Vector r(dim);
  Matrix information(dim);
  for (int t = n - 1; t >= 0; --t) {
    system.evolve(r.data(), true);
    system.evolve(information, true);
    for (int a = t == diffuse_end ? 0 : t; a <= t; ++a)
      for (int s = 0; s < 5; ++s) {
        const auto& signal = steps[a].signals[s];
        const auto& c = signal.covariance;
        const double variance = signal.variance - dot(c, product(information, c));
        result[s].estimates[a] = signal.value + dot(c, r);
        result[s].errors[a] = std::sqrt(scale * std::max(0.0, variance));
      }
    if (t == diffuse_end) break;
    const auto& step = steps[t];
    if (step.gain.empty()) continue;
    const auto u = product(information, step.gain);
    const double correction = step.error / step.variance - dot(step.gain, r);
    const double precision = 1 / step.variance + dot(step.gain, u);
    for (int pos : z) {
      r[pos] += correction;
      for (int j = 0; j < dim; ++j) {
        information.set(pos, j, information.get(pos, j) - u[j]);
        information.set(j, pos, information.get(j, pos) - u[j]);
      }
      for (int j : z) information.set(pos, j, information.get(pos, j) + precision);
    }
  }
  return result;
}
}  // namespace kalos::detail::seats_kalman
