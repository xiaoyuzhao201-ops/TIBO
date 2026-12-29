// Stream archived G40 cell blocks, without relying on floating-point roundoff.
// Unsettled intervals are reported as '?' for a direct rational recomputation.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <vector>

using namespace std;
using U = uint64_t;
using Cell = array<U,5>;
constexpr U scale = U(1) << 28;
static_assert(sizeof(Cell) == 40);

void need(bool ok) {
    if (!ok) throw runtime_error("invalid G40 score stream");
}

struct Grade {
    U n = 0;
    array<U,3> mass{}, largest{}, errors{};

    void add(const Cell &cell, U denominator) {
        ++n;
        for (int j = 0; j < 3; ++j) {
            U numerator = cell[j+1] * scale;
            U value = numerator / denominator;
            mass[j] += value;
            largest[j] = max(largest[j], value);
            errors[j] += (numerator % denominator != 0);
        }
    }

    char classify() const {
        if (n < 2) return n ? 'S' : 'M';
        char grade = '-';
        for (int j = 0; j < 3; ++j) {
            // Each deletion leaves a sum at least as high as the minimum
            // floored sum. Remove one maximal floor to get an upper bound.
            U low = mass[j] - largest[j], threshold = (n - 1) * scale / 2;
            if (low > threshold) return "ABC"[j];
            if (low + errors[j] > threshold) grade = '?';
        }
        return grade;
    }

    void emit() const {
        putchar(int(n & 255));
        putchar(int(n >> 8));
        putchar(classify());
    }
};

int main() {
    const U little = 1;
    need(*reinterpret_cast<const unsigned char*>(&little) == 1);
    int count, loci, inside;
    while (scanf("%d", &count) == 1) {
        need(scanf("%d %d", &loci, &inside) == 2);
        need(count > 0 && count <= 1530 && loci > 0 && loci <= 1005);
        need((inside == 0 || inside == 1) && getchar() == '\n');
        vector<array<Grade,3>> grades(count);
        vector<Cell> data(count);
        for (int i = 0; i < loci; ++i) {
            need(fread(data.data(), sizeof(Cell), count, stdin) == size_t(count));
            for (int j = 0; j < count; ++j) {
                const auto &cell = data[j];
                U total = 1;
                for (int k = 0; k < 4; ++k) {
                    U size = (cell[0] >> (16*k)) & 65535;
                    if (k == 2 * inside) need(size <= 1);
                    total *= size;
                }
                need(total <= numeric_limits<U>::max() / scale);
                U sum = 0;
                for (int k = 1; k <= 4; ++k) {
                    need(cell[k] <= total);
                    sum += cell[k];
                }
                need(sum == total);
                if (total) {
                    grades[j][0].add(cell, total);
                    grades[j][1 + (i % 2)].add(cell, total);
                }
            }
        }
        for (const auto &unit : grades)
            for (const auto &grade : unit) grade.emit();
        need(fflush(stdout) == 0);
    }
    need(feof(stdin));
}
