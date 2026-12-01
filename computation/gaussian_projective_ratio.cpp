#include <algorithm>
#include <atomic>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace {
using Int = std::int64_t;
using Wide = __int128_t;
using Count = __uint128_t;

struct Point {
    Int x, y;
};

struct Basis {
    Point a, b;
};

struct Filter {
    Int modulus;
    std::string allowed;

    bool accepts(Int x, Int y) const {
        return allowed[modulus * (x % modulus) + y % modulus] == '1';
    }
};

struct Result {
    Count vectors = 0;
    Count modular_passes = 0;
    std::vector<Point> primitive;
};

std::string decimal(Count value) {
    std::string digits;
    do {
        digits.push_back(static_cast<char>('0' + value % 10));
        value /= 10;
    } while (value);
    std::reverse(digits.begin(), digits.end());
    return digits;
}

Wide floor_div(Wide num, Wide den) {
    if (den <= 0) throw std::logic_error("floor_div requires positive denominator");
    Wide q = num / den;
    return q - (num % den < 0);
}

Wide ceil_div(Wide num, Wide den) {
    return -floor_div(-num, den);
}

bool intersect(Wide offset, Wide step, Wide top, Wide& lo, Wide& hi) {
    if (step == 0) return offset >= 1 && offset <= top;
    if (step > 0) {
        lo = std::max(lo, ceil_div(1 - offset, step));
        hi = std::min(hi, floor_div(top - offset, step));
    } else {
        lo = std::max(lo, ceil_div(offset - top, -step));
        hi = std::min(hi, floor_div(offset - 1, -step));
    }
    return lo <= hi;
}

void enumerate(const Basis& lattice, Int height, const std::vector<Filter>& filters, Result& out) {
    const auto [a, b] = lattice;
    const Wide det = Wide(a.x) * b.y - Wide(a.y) * b.x;
    const Wide low = ceil_div(Wide(height) * (std::min<Wide>(0, b.y) + std::min<Wide>(0, -Wide(b.x))), det);
    const Wide high = floor_div(Wide(height) * (std::max<Wide>(0, b.y) + std::max<Wide>(0, -Wide(b.x))), det);
    for (Wide m = low; m <= high; ++m) {
        const Wide x0 = m * a.x;
        const Wide y0 = m * a.y;
        Wide lo = -(Wide(1) << 100);
        Wide hi = Wide(1) << 100;
        if (!intersect(x0, b.x, height, lo, hi) || !intersect(y0, b.y, height, lo, hi) ||
            !intersect(x0 - y0, Wide(b.x) - b.y, height - 1, lo, hi)) continue;
        out.vectors += static_cast<Count>(hi - lo + 1);
        Wide bx = x0 + lo * b.x;
        Wide by = y0 + lo * b.y;
        for (Wide n = lo; n <= hi; ++n, bx += b.x, by += b.y) {
            const auto x = static_cast<Int>(bx);
            const auto y = static_cast<Int>(by);
            bool passed = true;
            for (const auto& filter : filters) {
                if (!filter.accepts(x, y)) {
                    passed = false;
                    break;
                }
            }
            if (!passed) continue;
            ++out.modular_passes;
            if (std::gcd(x, y) == 1) out.primitive.push_back({x, y});
        }
    }
}
}

int main() {
    std::ios::sync_with_stdio(false);
    Int height;
    std::size_t basis_count, filter_count, workers;
    if (!(std::cin >> height >> basis_count >> filter_count >> workers) || height < 2 || !workers) {
        std::cerr << "invalid search dimensions\n";
        return 1;
    }
    std::vector<Basis> bases(basis_count);
    for (auto& [a, b] : bases) {
        if (!(std::cin >> a.x >> a.y >> b.x >> b.y) || Wide(a.x)*b.y <= Wide(a.y)*b.x) {
            std::cerr << "invalid lattice basis\n";
            return 1;
        }
    }
    std::vector<Filter> filters(filter_count);
    for (auto& filter : filters) {
        if (!(std::cin >> filter.modulus >> filter.allowed) || filter.modulus < 2 || filter.modulus > 1000 ||
            filter.allowed.size() != static_cast<std::size_t>(filter.modulus*filter.modulus)) {
            std::cerr << "invalid residue table\n";
            return 1;
        }
    }
    workers = std::min(workers, std::max<std::size_t>(basis_count, 1));
    std::atomic<std::size_t> next{0};
    std::vector<Result> results(workers);
    std::vector<std::thread> threads;
    for (std::size_t i = 0; i < workers; ++i) {
        threads.emplace_back([&, i] {
            for (std::size_t index = next.fetch_add(1); index < bases.size(); index = next.fetch_add(1)) {
                enumerate(bases[index], height, filters, results[i]);
            }
        });
    }
    for (auto& thread : threads) thread.join();
    Count vectors = 0, modular = 0, primitive = 0;
    for (const auto& result : results) {
        vectors += result.vectors;
        modular += result.modular_passes;
        primitive += result.primitive.size();
    }
    std::cout << decimal(vectors) << ' ' << decimal(modular) << ' ' << decimal(primitive) << '\n';
    for (const auto& result : results) {
        for (const auto& point : result.primitive) std::cout << point.x << ' ' << point.y << '\n';
    }
}
