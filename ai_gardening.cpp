/*
 * File: gardening.cpp
 * Author: (you)
 * Date: 2026-02-01
 *
 * Purpose:
 *   Compute mixing proportions M1, M2, M3 for three fertilizer ingredients
 *   so that the final mix is "balanced": the total nitrogen (N), phosphorus
 *   (P), and potassium (K) proportions are equal. The program reads the NPK
 *   proportions of each ingredient, solves for M1, M2, M3 (which sum to 1),
 *   and prints the resulting mix and the final N, P, K totals.
 *
 * Notes:
 *   - Inputs n1, p1, k1, n2, p2, k2, n3, p3, k3 are floating-point numbers
 *     representing the proportion of N, P, K in each ingredient (values in
 *     [0, 1], but not required to sum to 1).
 *   - Outputs are:
 *       M1, M2, M3  (mixing proportions that sum to 1),
 *       total_N = M1*n1 + M2*n2 + M3*n3,
 *       total_P = M1*p1 + M2*p2 + M3*p3,
 *       total_K = M1*k1 + M2*k2 + M3*k3.
 *
 * Approach:
 *   We derive two equations from the equalities total_N = total_P and
 *   total_N = total_K, and use M3 = 1 - M1 - M2 to reduce the system to a
 *   2x2 linear system in M1, M2. We solve that system explicitly with a
 *   determinant (Cramer's rule on the reduced system). If that system is
 *   singular or ill-conditioned, we fall back to solving the original
 *   3x3 linear system with partial-pivot Gaussian elimination.
 *
 *   Derivation for the reduced 2x2:
 *     From total_N = total_P and total_N = total_K, after substituting
 *     M3 = 1 - M1 - M2 and simplifying, we obtain:
 *
 *       A11*M1 + A12*M2 = b1
 *       A21*M1 + A22*M2 = b2
 *
 *     where
 *       A11 = n1 - n3 + p3 - p1
 *       A12 = n2 - n3 + p3 - p2
 *       b1  = p3 - n3
 *
 *       A21 = n1 - n3 + k3 - k1
 *       A22 = n2 - n3 + k3 - k2
 *       b2  = k3 - n3
 *
 *     Then:
 *       denom = A11*A22 - A12*A21
 *       M1 = (b1*A22 - A12*b2) / denom
 *       M2 = (A11*b2 - b1*A21) / denom
 *       M3 = 1 - M1 - M2
 *
 * Style:
 *   - 4-space indentation, spaces (no tabs).
 *   - One True Brace Style (OTBS) variant required by prompt:
 *       * Function opening brace on a new line.
 *       * Braces for blocks inside functions on the same line.
 *       * Closing braces on their own line.
 *   - Descriptive names, minimal meaningful inline comments.
 */

#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>

namespace
{
    constexpr double EPSILON = 1e-12;

    struct Ingredient
    {
        double n;
        double p;
        double k;
    };

    struct MixResult
    {
        double m1;
        double m2;
        double m3;
        bool success;
        std::string message;
    };

    bool nearly_equal(double a, double b, double eps = EPSILON)
    {
        return std::fabs(a - b) <= eps *
            (1.0 + std::max(std::fabs(a), std::fabs(b)));
    }

    bool is_finite(double x)
    {
        return std::isfinite(x);
    }

    Ingredient read_ingredient(std::istream &in, int index)
    {
        Ingredient ing{};
        std::cout << "Enter n" << index << " (nitrogen proportion): ";
        in >> ing.n;

        std::cout << "Enter p" << index << " (phosphorus proportion): ";
        in >> ing.p;

        std::cout << "Enter k" << index << " (potassium proportion): ";
        in >> ing.k;

        return ing;
    }

    /*
     * Solve the reduced 2x2 linear system obtained after substituting
     * M3 = 1 - M1 - M2. This uses the explicitly derived coefficients.
     *
     * Returns success=false if the system is singular/ill-conditioned.
     */
    MixResult solve_with_reduced_system(const Ingredient &i1,
                                        const Ingredient &i2,
                                        const Ingredient &i3)
    {
        const double A11 = i1.n - i3.n + i3.p - i1.p;
        const double A12 = i2.n - i3.n + i3.p - i2.p;
        const double b1 = i3.p - i3.n;

        const double A21 = i1.n - i3.n + i3.k - i1.k;
        const double A22 = i2.n - i3.n + i3.k - i2.k;
        const double b2 = i3.k - i3.n;

        const double denom = A11 * A22 - A12 * A21;

        if (std::fabs(denom) < EPSILON)
        {
            return {0.0, 0.0, 0.0, false,
                    "Reduced 2x2 system is singular or ill-conditioned."};
        }

        const double m1 = (b1 * A22 - A12 * b2) / denom;
        const double m2 = (A11 * b2 - b1 * A21) / denom;
        const double m3 = 1.0 - m1 - m2;

        if (!is_finite(m1) || !is_finite(m2) || !is_finite(m3))
        {
            return {0.0, 0.0, 0.0, false,
                    "Non-finite result from reduced system."};
        }

        return {m1, m2, m3, true, ""};
    }

    /*
     * Solve the full 3x3 linear system:
     *
     *   (n1 - p1) * M1 + (n2 - p2) * M2 + (n3 - p3) * M3 = 0
     *   (n1 - k1) * M1 + (n2 - k2) * M2 + (n3 - k3) * M3 = 0
     *                M1 +               M2 +           M3 = 1
     *
     * using partial-pivot Gaussian elimination.
     */
    MixResult solve_with_gaussian(const Ingredient &i1,
                                  const Ingredient &i2,
                                  const Ingredient &i3)
    {
        double A[3][4] = {
            {i1.n - i1.p, i2.n - i2.p, i3.n - i3.p, 0.0},
            {i1.n - i1.k, i2.n - i2.k, i3.n - i3.k, 0.0},
            {1.0,         1.0,         1.0,         1.0}
        };

        for (int col = 0; col < 3; ++col)
        {
            int pivot_row = col;
            double max_abs = std::fabs(A[col][col]);

            for (int r = col + 1; r < 3; ++r)
            {
                const double val = std::fabs(A[r][col]);
                if (val > max_abs)
                {
                    max_abs = val;
                    pivot_row = r;
                }
            }

            if (max_abs < EPSILON)
            {
                return {0.0, 0.0, 0.0, false,
                        "3x3 system is singular or ill-conditioned."};
            }

            if (pivot_row != col)
            {
                for (int c = col; c < 4; ++c)
                {
                    std::swap(A[col][c], A[pivot_row][c]);
                }
            }

            const double pivot = A[col][col];
            for (int c = col; c < 4; ++c)
            {
                A[col][c] /= pivot;
            }

            for (int r = col + 1; r < 3; ++r)
            {
                const double factor = A[r][col];
                if (std::fabs(factor) < EPSILON)
                {
                    continue;
                }

                for (int c = col; c < 4; ++c)
                {
                    A[r][c] -= factor * A[col][c];
                }
            }
        }

        for (int r = 2; r >= 0; --r)
        {
            for (int c = 0; c < r; ++c)
            {
                const double factor = A[c][r];
                if (std::fabs(factor) < EPSILON)
                {
                    continue;
                }

                A[c][r] -= factor * A[r][r];
                A[c][3] -= factor * A[r][3];
            }
        }

        const double m1 = A[0][3];
        const double m2 = A[1][3];
        const double m3 = A[2][3];

        if (!is_finite(m1) || !is_finite(m2) || !is_finite(m3))
        {
            return {0.0, 0.0, 0.0, false,
                    "Non-finite result from Gaussian elimination."};
        }

        return {m1, m2, m3, true, ""};
    }

    void print_mix_and_totals(const MixResult &mix,
                              const Ingredient &i1,
                              const Ingredient &i2,
                              const Ingredient &i3)
    {
        const double total_n =
            mix.m1 * i1.n + mix.m2 * i2.n + mix.m3 * i3.n;

        const double total_p =
            mix.m1 * i1.p + mix.m2 * i2.p + mix.m3 * i3.p;

        const double total_k =
            mix.m1 * i1.k + mix.m2 * i2.k + mix.m3 * i3.k;

        std::cout << std::fixed << std::setprecision(6);

        std::cout << "\nMixing proportions (M1, M2, M3):\n";
        std::cout << "M1 = " << mix.m1 << "\n";
        std::cout << "M2 = " << mix.m2 << "\n";
        std::cout << "M3 = " << mix.m3 << "\n";

        std::cout << "\nFinal N, P, K proportions:\n";
        std::cout << "Total N = " << total_n << "\n";
        std::cout << "Total P = " << total_p << "\n";
        std::cout << "Total K = " << total_k << "\n";

        const double sum_m = mix.m1 + mix.m2 + mix.m3;

        if (!nearly_equal(sum_m, 1.0))
        {
            std::cout << "\n[Note] M1 + M2 + M3 = " << sum_m
                      << " (not exactly 1 due to rounding).\n";
        }

        auto in_range = [](double x)
        {
            return x >= -1e-9 && x <= 1.0 + 1e-9;
        };

        if (!in_range(mix.m1) || !in_range(mix.m2) || !in_range(mix.m3))
        {
            std::cout << "\n[Warning] One or more mixing proportions are "
                         "outside [0, 1].\n"
                      << "          This indicates a balanced mix is not "
                         "achievable with\n"
                      << "          non-negative proportions for the given "
                         "ingredients.\n";
        }
    }
}

int main()
{
    std::cout << "=== Balanced Fertilizer Mixer ===\n\n";

    const Ingredient ing1 = read_ingredient(std::cin, 1);
    std::cout << "\n";
    const Ingredient ing2 = read_ingredient(std::cin, 2);
    std::cout << "\n";
    const Ingredient ing3 = read_ingredient(std::cin, 3);

    MixResult mix = solve_with_reduced_system(ing1, ing2, ing3);

    if (!mix.success)
    {
        mix = solve_with_gaussian(ing1, ing2, ing3);
    }

    if (!mix.success)
    {
        std::cerr << "\nError: Unable to compute a unique mixing solution.\n"
                  << "Reason: " << mix.message << "\n";
        return 1;
    }

    print_mix_and_totals(mix, ing1, ing2, ing3);

    return 0;
}