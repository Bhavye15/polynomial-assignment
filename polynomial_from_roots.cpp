#include <iostream>
#include <vector>
#include <string>
#include <iomanip>
#include <boost/multiprecision/cpp_int.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <cmath>

using namespace boost::multiprecision;

// Use 100 decimal digits precision
using BigFloat = number<cpp_dec_float<100>>;
using BigInt = cpp_int;

// Convert string in given base to BigInt
BigInt to_decimal(const std::string& value, int base) {
    BigInt result = 0;
    for (char c : value) {
        int digit;
        if (c >= '0' && c <= '9') digit = c - '0';
        else if (c >= 'a' && c <= 'z') digit = 10 + (c - 'a');
        else if (c >= 'A' && c <= 'Z') digit = 10 + (c - 'A');
        else {
            std::cerr << "Invalid character: " << c << std::endl;
            digit = 0;
        }
        result = result * base + digit;
    }
    return result;
}

int main() {
    struct Root { int index; int base; std::string value; };

    // ----- TestCase 2 -----
    std::vector<Root> roots = {
        {1, 6,  "13444211440455345511"},
        {2, 15, "aed7015a346d635"},
        {3, 15, "6aeeb69631c227c"},
        {4, 16, "e1b5e05623d881f"},
        {5, 8,  "316034514573652620673"},
        {6, 3,  "2122212201122002221120200210011020220200"},
        {7, 3,  "20120221122211000100210021102001201112121"},
        {8, 6,  "20220554335330240002224253"},
        {9, 12, "45153788322a1255483"},
        {10,7,  "1101613130313526312514143"}
    };

    int k = 7; // number of points to use
    int m = k - 1;

    std::vector<BigFloat> x(k), y(k);
    for (int i = 0; i < k; ++i) {
        x[i] = to_decimal(roots[i].value, roots[i].base);
        y[i] = roots[i].index; // Use index as output
    }

    // Build Vandermonde matrix A[k][k] and B[k]
    std::vector<std::vector<BigFloat>> A(k, std::vector<BigFloat>(k));
    std::vector<BigFloat> B(k);

    for (int i = 0; i < k; ++i) {
        BigFloat term = 1;
        for (int j = 0; j < k; ++j) {
            A[i][j] = term;
            term *= x[i];
        }
        B[i] = y[i];
    }

    // Gaussian elimination with BigFloat
    for (int i = 0; i < k; ++i) {
        // Partial pivot
        int pivot = i;
        for (int j = i+1; j < k; ++j)
            if (abs(A[j][i]) > abs(A[pivot][i])) pivot = j;
        if (pivot != i) {
            std::swap(A[i], A[pivot]);
            std::swap(B[i], B[pivot]);
        }

        BigFloat factor = A[i][i];
        for (int j = i; j < k; ++j) A[i][j] /= factor;
        B[i] /= factor;

        for (int r = 0; r < k; ++r) {
            if (r == i) continue;
            BigFloat f = A[r][i];
            for (int j = i; j < k; ++j) A[r][j] -= f * A[i][j];
            B[r] -= f * B[i];
        }
    }

    // Print coefficients
    std::cout << std::fixed << std::setprecision(50);
    std::cout << "Polynomial coefficients (degree " << m << "):\n";
    for (int i = 0; i < k; ++i) {
        std::cout << "a" << i << " = " << B[i] << "\n";
    }

    return 0;
}

