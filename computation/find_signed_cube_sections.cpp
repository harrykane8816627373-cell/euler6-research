#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

using Integer = std::int64_t;

Integer cube(Integer x) {
    return x * x * x;
}

struct Target {
    Integer sum;
    int n;
    int z;
};

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "Usage: find_signed_cube_sections bound\n";
        return 2;
    }
    const int bound = std::stoi(argv[1]);
    if (bound < 1 || bound > 4000) {
        std::cerr << "Require 1 <= bound <= 4000\n";
        return 2;
    }
    std::vector<Target> targets;
    targets.reserve(static_cast<std::size_t>(bound) * bound);
    for (int n = 1; n <= bound; ++n) {
        for (int z = 1; z <= bound; ++z) {
            const Integer sum = cube(z) - 2 * cube(n);
            if (sum > 0) {
                targets.push_back({sum, n, z});
            }
        }
    }
    std::sort(targets.begin(), targets.end(), [](const Target& a, const Target& b) {
        if (a.sum != b.sum) {
            return a.sum < b.sum;
        }
        return a.n < b.n;
    });
    for (int i = -bound; i < bound; ++i) {
        if (!i) {
            continue;
        }
        for (int j = std::max(i + 1, 1 - i); j <= bound; ++j) {
            const Integer sum = cube(i) + cube(j);
            auto it = std::lower_bound(targets.begin(), targets.end(), sum,
                                       [](const Target& q, Integer value) { return q.sum < value; });
            for (; it != targets.end() && it->sum == sum; ++it) {
                if (std::gcd(std::gcd(i, j), std::gcd(it->n, it->z)) == 1) {
                    std::cout << i << ' ' << j << ' ' << it->n << ' ' << it->z << '\n';
                }
            }
        }
    }
}
