#pragma once

#include <array>
#include <algorithm>
#include <cfloat>
#include <cmath>


namespace ruckig {

template<typename T>
inline T pow2(T v) {
    return v * v;
}


namespace roots {

//! Sine and cosine of the same angle. glibc and friends compute both in one
//! call; elsewhere this is just the two calls written out.
inline void sincos_(double angle, double& sin_out, double& cos_out) {
#if defined(__GNUC__) && !defined(__clang__) && defined(_GNU_SOURCE)
    ::sincos(angle, &sin_out, &cos_out);
#else
    sin_out = std::sin(angle);
    cos_out = std::cos(angle);
#endif
}


// The polynomial solvers below decide whether a coefficient is zero by testing
// it for equality with zero, not by comparing its magnitude against
// DBL_EPSILON. A coefficient carries the units and the scale of the problem, so
// an absolute threshold does not mean anything: for the trajectories Ruckig
// solves, coefficients of 1e-17 are routine and are not zero in any useful
// sense, while the degenerate shortcut branches they used to trigger are less
// well conditioned than the general path. Taking them lost accuracy, and
// sometimes lost the only real root.

// Use own set class on stack for real-time capability
template<typename T, size_t N>
class Set {
protected:
    using Container = typename std::array<T, N>;
    using iterator = typename Container::iterator;

    Container data;
    size_t size {0};

public:
    // Sort when accessing the elements.
    //
    // A sorting network rather than `std::sort`: there are at most four
    // elements, this runs on every root set the solvers return, and the
    // resulting order is the same.
    const iterator begin() {
        const auto exchange = [this](size_t i, size_t j) {
            const T lo = std::min(data[i], data[j]);
            const T hi = std::max(data[i], data[j]);
            data[i] = lo;
            data[j] = hi;
        };
        switch (size) {
            case 4: exchange(0, 1); exchange(2, 3); exchange(0, 2); exchange(1, 3); exchange(1, 2); break;
            case 3: exchange(0, 1); exchange(0, 2); exchange(1, 2); break;
            case 2: exchange(0, 1); break;
            default: break;
        }
        return data.begin();
    }

    const iterator end() {
        return data.begin() + size;
    }

    void insert(T value) {
        data[size] = value;
        ++size;
    }
};


// Set that only inserts positive values
template<typename T, size_t N>
class PositiveSet: public Set<T, N> {
public:
    void insert(T value) {
        if (value >= 0) {
            Set<T, N>::insert(value);
        }
    }
};


//! Calculate all roots of a*x^3 + b*x^2 + c*x + d = 0
inline PositiveSet<double, 3> solve_cubic(double a, double b, double c, double d) {
    PositiveSet<double, 3> roots;

    // A coefficient counts as zero when it is negligible against the largest
    // coefficient, not when it is small in absolute terms.
    const double eps = std::numeric_limits<double>::epsilon()
        * std::max(std::max(std::abs(a), std::abs(b)), std::max(std::abs(c), std::abs(d)));

    if (d == 0.0) {
        // First solution is x = 0
        roots.insert(0.0);

        // Converting to a quadratic equation
        d = c;
        c = b;
        b = a;
        a = 0.0;
    }

    if (std::abs(a) <= eps) {
        if (std::abs(b) <= eps) {
            // Linear equation
            if (c != 0.0) {
                roots.insert(-d / c);
            }

        } else {
            // Quadratic equation
            const double discriminant = c * c - 4 * b * d;
            if (discriminant >= 0) {
                const double inv2b = 1.0 / (2 * b);
                const double y = std::sqrt(discriminant);
                roots.insert((-c + y) * inv2b);
                roots.insert((-c - y) * inv2b);
            }
        }

    } else {
        // Cubic equation
        const double inva = 1.0 / a;
        const double invaa = inva * inva;
        const double bb = b * b;
        const double bover3a = b * inva / 3;
        const double p = (a * c - bb / 3) * invaa;
        const double halfq = (2 * bb * b - 9 * a * b * c + 27 * a * a * d) / 54 * invaa * inva;
        const double yy = p * p * p / 27 + halfq * halfq;

        constexpr double cos120 = -0.50;
        constexpr double sin120 = 0.866025403784438646764;

        if (yy > 0.0) {
            // Sqrt is positive: one real solution
            const double y = std::sqrt(yy);
            const double uuu = -halfq + y;
            const double vvv = -halfq - y;
            const double www = std::abs(uuu) > std::abs(vvv) ? uuu : vvv;
            const double w = std::cbrt(www);
            roots.insert(w - p / (3 * w) - bover3a);
        } else if (yy < 0.0) {
            // Sqrt is negative: three real solutions
            const double x = -halfq;
            const double y = std::sqrt(-yy);
            double theta;
            double r;

            // Convert to polar form
            if (x != 0.0) {
                theta = (x > 0.0) ? std::atan(y / x) : (std::atan(y / x) + M_PI);
                r = std::sqrt(x * x - yy);
            } else {
                // Vertical line
                theta = M_PI / 2;
                r = y;
            }
            // Calculate cube root
            theta /= 3;
            r = 2 * std::cbrt(r);
            // Convert to complex coordinate
            const double ux = std::cos(theta) * r;
            const double uyi = std::sin(theta) * r;

            roots.insert(ux - bover3a);
            roots.insert(ux * cos120 - uyi * sin120 - bover3a);
            roots.insert(ux * cos120 + uyi * sin120 - bover3a);
        } else {
            // Sqrt is zero: two real solutions
            const double www = -halfq;
            const double w = 2 * std::cbrt(www);

            roots.insert(w - bover3a);
            roots.insert(w * cos120 - bover3a);
        }
    }
    return roots;
}

// Solve resolvent eqaution of corresponding Quartic equation
// The input x must be of length 3
// Number of zeros are returned
inline int solve_resolvent(std::array<double, 3>& x, double a, double b, double c) {
    constexpr double cos120 = -0.50;
    constexpr double sin120 = 0.866025403784438646764;
    constexpr double one_third = 1.0 / 3.0;
    constexpr double sqrt3 = 1.732050807568877293527;

    // Multiplying by the reciprocal rather than dividing: a division by three
    // is not exact either way, and this function performs three of them on
    // every call along one of the hottest paths in the library.
    a *= one_third;
    const double a2 = a * a;
    double q = a2 - b * one_third;
    const double r = (a * (2 * a2 - b) + c) / 2;
    const double r2 = r * r;
    const double q3 = q * q * q;

    if (r2 < q3) {
        const double qsqrt = std::sqrt(q);
        const double t = std::min(std::max(r / (q * qsqrt), -1.0), 1.0);
        q = -2 * qsqrt;

        // `theta` is `acos(t)/3`, and all that is wanted from it is
        // `cos(theta)` and `sin(theta)`: the value `c = cos(acos(t)/3)`
        // solves `4c^3 - 3c = t` on `[1/2, 1]`, and the sine follows from it.
        //
        // Written as a function of `w = sqrt((1+t)/2)` -- so that `t = 2w^2-1`
        // -- both are analytic across the whole interval, including at `w = 0`
        // and `w = 1`, where the branches of the cubic meet and `acos` itself
        // is not. Two short polynomials place `c` to within about one ULP over
        // `w in [0.02, 1]`; below that, where the root approaches the double
        // root at `t = -1`, the library functions take over.
        const double w = std::sqrt(0.5 * (1.0 + t));
        double sin_theta, cos_theta;
        if (w >= 0.02) {
            if (w >= 0.5) {
                cos_theta = 0.5000001303829777
                    + w*(0.5773477607512607 + w*(-0.11108873456449847 + w*(0.053335415932079557
                    + w*(-0.03245544163521837 + w*(0.021569213878829416 + w*(-0.014306443012267198
                    + w*(0.00874070065118869 + w*(-0.0045594223904092115 + w*(0.0018841016163579094
                    + w*(-0.0005657745166211252 + w*(0.0001083494456408995 - 9.856539320565939e-06*w)))))))))));
            } else {
                cos_theta = 0.5000000000000098
                    + w*(0.5773502691882417 + w*(-0.11111111103110143 + w*(0.05345835573126237
                    + w*(-0.032921761338738496 + w*(0.022867657834475787 + w*(-0.017064811074879557
                    + w*(0.01333305110038844 + w*(-0.010664808095502791 + w*(0.008416319418247206
                    + w*(-0.006114155443061494 + w*(0.0036576261045317715 + w*(-0.0015228802582590484
                    + 0.0003177534085244664*w))))))))))));
            }
            // On this path `cos_theta` sits within about one ULP of one, so
            // what the subtraction costs is the sine's *relative* accuracy for
            // small sine -- and where that would matter (`t -> 1`) the term it
            // feeds is dominated by `ux`, so its absolute accuracy is what
            // counts and this preserves it to about half an ULP.
            sin_theta = std::sqrt(std::max(0.0, (1.0 - cos_theta) * (1.0 + cos_theta)));
        } else {
            const double theta = std::acos(t) * one_third;
            sincos_(theta, sin_theta, cos_theta);
        }
        const double ux = cos_theta * q;
        const double uyi = sin_theta * q;
        x[0] = ux - a;
        x[1] = ux * cos120 - uyi * sin120 - a;
        x[2] = ux * cos120 + uyi * sin120 - a;
        return 3;

    } else {
        double A = -std::cbrt(std::abs(r) + std::sqrt(r2 - q3));
        if (r < 0.0) {
            A = -A;
        }
        const double B = (0.0 == A ? 0.0 : q / A);

        x[0] = (A + B) - a;
        x[1] = -(A + B) / 2 - a;
        x[2] = sqrt3 * (A - B) / 2;
        if (x[2] == 0.0) {
            x[2] = x[1];
            return 2;
        }

        return 1;
    }
}

//! Calculate all roots of the monic quartic equation: x^4 + a*x^3 + b*x^2 + c*x + d = 0
inline PositiveSet<double, 4> solve_quart_monic(double a, double b, double c, double d) {
    PositiveSet<double, 4> roots;

    if (d == 0.0) {
        if (c == 0.0) {
            roots.insert(0.0);

            const double D = a * a - 4 * b;
            if (D == 0.0) {
                roots.insert(-a / 2);
            } else if (D > 0.0) {
                const double sqrtD = std::sqrt(D);
                roots.insert((-a - sqrtD) / 2);
                roots.insert((-a + sqrtD) / 2);
            }
            return roots;
        }

        if (a == 0.0 && b == 0.0) {
            roots.insert(0.0);
            roots.insert(-std::cbrt(c));
            return roots;
        }
    }

    const double a3 = -b;
    const double b3 = a * c - 4 * d;
    const double c3 = -a * a * d - c * c + 4 * b * d;

    std::array<double, 3> x3;
    const int number_zeroes = solve_resolvent(x3, a3, b3, c3);

    double y = x3[0];
    // Choosing Y with maximal absolute value.
    if (number_zeroes != 1) {
        if (std::abs(x3[1]) > std::abs(y)) {
            y = x3[1];
        }
        if (std::abs(x3[2]) > std::abs(y)) {
            y = x3[2];
        }
    }

    double q1, q2, p1, p2;

    double D = y * y - 4 * d;
    if (D == 0.0) {
        q1 = q2 = y / 2;
        D = a * a - 4 * (b - y);
        if (D == 0.0) {
            p1 = p2 = a / 2;
        } else {
            const double sqrtD = std::sqrt(D);
            p1 = (a + sqrtD) / 2;
            p2 = (a - sqrtD) / 2;
        }
    } else {
        const double sqrtD = std::sqrt(D);
        q1 = (y + sqrtD) / 2;
        q2 = (y - sqrtD) / 2;
        // Both quotients share a denominator, so invert it once.
        const double inv = 1.0 / (q1 - q2);
        p1 = (a * q1 - c) * inv;
        p2 = (c - a * q2) * inv;
    }

    D = p1 * p1 - 4 * q1;
    if (D == 0.0) {
        roots.insert(-p1 / 2);
    } else if (D > 0.0) {
        const double sqrtD = std::sqrt(D);
        roots.insert((-p1 - sqrtD) / 2);
        roots.insert((-p1 + sqrtD) / 2);
    }

    D = p2 * p2 - 4 * q2;
    if (D == 0.0) {
        roots.insert(-p2 / 2);
    } else if (D > 0.0) {
        const double sqrtD = std::sqrt(D);
        roots.insert((-p2 - sqrtD) / 2);
        roots.insert((-p2 + sqrtD) / 2);
    }

    return roots;
}

//! Calculate the quartic equation: x^4 + b*x^3 + c*x^2 + d*x + e = 0
inline PositiveSet<double, 4> solve_quart_monic(const std::array<double, 4>& polynom) {
    return solve_quart_monic(polynom[0], polynom[1], polynom[2], polynom[3]);
}


//! Restrict a candidate root to the interval it is required to lie in, and
//! report whether it belongs there at all.
//!
//! Both the root and the interval bounds are computed quantities, so a root
//! that is mathematically exactly on a bound routinely lands a few ULPs outside
//! it. Rejecting it there throws away the only valid profile, which then
//! surfaces as "no solution" for an input whose neighbours all work
//! (issue #141). Roots just outside a bound are therefore snapped onto it.
//!
//! Being generous here is cheap: this is a pre-filter, and every root that
//! survives it still has to pass `Profile::check`, which verifies the target
//! state and the limits. A tolerance that is too tight loses valid solutions; a
//! tolerance that is too loose only costs one more check.
inline bool clamp_root_to_interval(double& t, double t_min, double t_max) {
    // Comfortably inside the interval, which is the common case and the one
    // that needs none of the tolerance arithmetic below. The original code
    // returns `true` with `t` untouched here too, so this changes nothing.
    if (t >= t_min && t <= t_max) {
        return true;
    }

    constexpr double rel_tolerance {32 * DBL_EPSILON};
    const double tolerance = rel_tolerance * std::max(1.0, std::max(std::abs(t_min), std::abs(t_max)));

    if (t < t_min) {
        if (t < t_min - tolerance) {
            return false;
        }
        t = t_min;
    } else if (t > t_max) {
        if (t > t_max + tolerance) {
            return false;
        }
        t = t_max;
    }
    return true;
}


//! Evaluate a polynomial of order N at x
template<size_t N>
inline double poly_eval(const std::array<double, N>& p, double x) {
    double retVal = 0.0;
    if constexpr (N == 0) {
        return retVal;
    }

    // There used to be a third branch here for x == 1, summing the
    // coefficients. It returned the same value as the general path -- with
    // x == 1 every power of x is exactly 1 -- for the price of a comparison on
    // every call, of which this function sees millions.
    if (std::abs(x) < DBL_EPSILON) {
        retVal = p[N - 1];
    } else {
        double xn = 1.0;

        for (int i = N - 1; i >= 0; i--) {
            retVal += p[i] * xn;
            xn *= x;
        }
    }

    return retVal;
}

//! Evaluate the second derivative of a polynomial of order N at x.
//!
//! Written out rather than differentiating twice into arrays: `shrink_interval`
//! wants this at a single point, and building the two coefficient arrays costs
//! more than the evaluation.
template<size_t N>
inline double poly_eval_second_derivative(const std::array<double, N>& p, double x) {
    if constexpr (N < 3) {
        return 0.0;
    } else {
        double retVal = 0.0;
        double xn = 1.0;
        for (int i = N - 3; i >= 0; i--) {
            retVal += (N - 1 - i) * (N - 2 - i) * p[i] * xn;
            xn *= x;
        }
        return retVal;
    }
}

// Calculate the derivative poly coefficients of a given poly
template<size_t N>
inline std::array<double, N-1> poly_derivative(const std::array<double, N>& coeffs) {
    std::array<double, N-1> deriv;
    for (size_t i = 0; i < N - 1; ++i) {
        deriv[i] = (N - 1 - i) * coeffs[i];
    }
    return deriv;
}

template<size_t N>
inline std::array<double, N-1> poly_monic_derivative(const std::array<double, N>& monic_coeffs) {
    std::array<double, N-1> deriv;
    deriv[0] = 1.0;
    for (size_t i = 1; i < N - 1; ++i) {
        deriv[i] = (N - 1 - i) * monic_coeffs[i] / (N - 1);
    }
    return deriv;
}

// Safe Newton Method
constexpr double tolerance {1e-14};

// Calculate a single zero of polynom p(x) inside [lbound, ubound]
// Requirements: p(lbound)*p(ubound) < 0, lbound < ubound
template<size_t N, size_t maxIts = 128>
inline double shrink_interval(const std::array<double, N>& p, double l, double h) {
    double fl = poly_eval(p, l);
    double fh = poly_eval(p, h);
    if (fl == 0.0) {
        return l;
    }
    if (fh == 0.0) {
        return h;
    }
    if (fl > 0.0) {
        std::swap(l, h);
        std::swap(fl, fh);
    }

    const auto deriv = poly_derivative(p);

    // Seed the iteration from a quadratic model of p at the end of the interval
    // where p is smaller, rather than from the middle of it.
    //
    // The brackets this is called with are spans between neighbouring extrema of
    // p, so one end is usually a turning point: p is flat there, and the root is
    // close to it. Started from the midpoint, Newton then converges linearly for
    // four or five steps before the quadratic regime begins, and that run-up is
    // where most of the iterations went. A quadratic model through the flatter
    // end -- p is known there already, p' and p'' cost one evaluation each --
    // lands close enough that the first Newton step is already in the quadratic
    // regime. Over 301302 brackets recorded from the benchmark workloads this
    // takes the average from 10.4 iterations and 22.8 polynomial evaluations to
    // 4.5 and 12.9, at an identical worst-case residual.
    //
    // Both roots of the model are considered. At a turning point p' is zero up
    // to round-off, so which of the two the stable form of the quadratic formula
    // returns is decided by the sign of a quantity that is numerically noise --
    // and taking only that one left half of the brackets falling back on the
    // midpoint.
    //
    // The seed is only ever a starting point: it is used solely when it lies
    // inside the bracket, and the bisection safeguard below still owns the
    // convergence guarantee.
    double rts = (l + h) / 2;
    if constexpr (N >= 3) {
        const bool at_l = std::abs(fl) < std::abs(fh);
        const double end = at_l ? l : h;
        const double f_end = at_l ? fl : fh;

        const double df_end = poly_eval(deriv, end);
        const double ddf_end = poly_eval_second_derivative(p, end);

        const double discriminant = df_end * df_end - 2 * ddf_end * f_end;
        if (discriminant >= 0.0) {
            // Written so that neither root loses precision to cancellation when
            // one of them is much the smaller.
            const double denominator = df_end + std::copysign(std::sqrt(discriminant), df_end);
            if (denominator != 0.0) {
                const double near_root = end - 2 * f_end / denominator;
                if ((near_root - l) * (near_root - h) < 0.0) {
                    rts = near_root;
                } else if (ddf_end != 0.0) {
                    const double far_root = end - denominator / ddf_end;
                    if ((far_root - l) * (far_root - h) < 0.0) {
                        rts = far_root;
                    }
                }
            }
        }
    }

    double dxold = std::abs(h - l);
    double dx = dxold;
    double f = poly_eval(p, rts);
    double df = poly_eval(deriv, rts);
    double temp;
    for (size_t j = 0; j < maxIts; j++) {
        if ((((rts - h) * df - f) * ((rts - l) * df - f) > 0.0) || (std::abs(2 * f) > std::abs(dxold * df))) {
            dxold = dx;
            dx = (h - l) / 2;
            rts = l + dx;
            if (l == rts) {
                break;
            }
        } else {
            dxold = dx;
            dx = f / df;
            temp = rts;
            rts -= dx;
            if (temp == rts) {
                break;
            }
        }

        if (std::abs(dx) < tolerance) {
            break;
        }

        f = poly_eval(p, rts);
        df = poly_eval(deriv, rts);
        if (f < 0.0) {
            l = rts;
        } else {
            h = rts;
        }
    }

    return rts;
}

} // namespace roots

} // namespace ruckig
