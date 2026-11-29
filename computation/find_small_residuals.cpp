#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

using Integer = std::int64_t;

Integer sixth(Integer x) {
    const Integer cube = x * x * x;
    return cube * cube;
}

struct LocalTable {
    int modulus;
    Integer prime_sixth;
    std::vector<bool> allowed;
};

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "Usage: find_small_residuals bound\n";
        return 2;
    }
    const int bound = std::stoi(argv[1]);
    if (bound < 2 || bound > 1000) {
        std::cerr << "Require 2 <= bound <= 1000 for exact 64-bit arithmetic\n";
        return 2;
    }
    std::vector<Integer> powers(bound + 1);
    for (int i = 0; i <= bound; ++i) {
        powers[i] = sixth(i);
    }
    const std::vector<std::pair<int, int>> places = {
        {2, 8}, {3, 27}, {7, 7}, {19, 19}, {31, 31}, {43, 43},
        {67, 67}, {79, 79}, {139, 139}, {223, 223},
    };
    std::vector<LocalTable> tables;
    for (const auto& [prime, modulus] : places) {
        LocalTable table{modulus, sixth(prime), std::vector<bool>(modulus)};
        for (int a = 0; a < modulus; ++a) {
            if (a % prime == 0) {
                continue;
            }
            for (int b = 0; b < modulus; ++b) {
                table.allowed[(sixth(a) + sixth(b)) % modulus] = true;
            }
        }
        tables.push_back(std::move(table));
    }
    for (int f = 2; f <= bound; ++f) {
        for (int a = f - 1; a >= 1; --a) {
            for (int r = a; r >= 1; --r) {
                const Integer remainder = powers[f] - powers[a] - powers[r];
                if (remainder <= 1) {
                    continue;
                }
                const int common = std::gcd(f, std::gcd(a, r));
                for (int s = r; s >= 1; --s) {
                    const Integer residual = remainder - powers[s];
                    if (residual <= 0 || std::gcd(common, s) > 1) {
                        continue;
                    }
                    bool valid = true;
                    for (const auto& table : tables) {
                        Integer normalized = residual;
                        while (normalized % table.prime_sixth == 0) {
                            normalized /= table.prime_sixth;
                        }
                        if (!table.allowed[normalized % table.modulus]) {
                            valid = false;
                            break;
                        }
                    }
                    if (valid) {
                        std::cout << f << ' ' << a << ' ' << r << ' ' << s << ' ' << residual << '\n';
                    }
                }
            }
        }
    }
}
