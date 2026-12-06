#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

using Order = std::array<int, 10>;
using Counts = std::array<int, 60>;
std::array<Counts, 11> intersections;
std::array<int, 6> prefix_sizes;
std::array<long long, 2> checked{};
std::array<long long, 2> negative{};
std::array<long long, 2> nonpositive_pure{};
std::array<long long, 2> negative_stability{};
constexpr int stability = 1;

// Fifteen times the polarization of 10 * D4 * V, with
// D4 = (sum x)^4 - sum x^4 and V = sum x^2 - (sum x)^2 / 10.
long long stability_term(int product) {
    long long value = -15LL * product;
    for (int a = 0; a < 6; ++a) {
        for (int b = a + 1; b < 6; ++b) {
            int other = 0;
            while (other == a || other == b) ++other;
            const int x = prefix_sizes[a], y = prefix_sizes[b];
            const int z = prefix_sizes[other];
            value += 10LL * (product / y - x * z) + z * x * y;
        }
    }
    return value;
}

// Contract the polarization of the degree-six polynomial against indicator
// vectors of nested prefixes. Terms with at most two proper prefixes are
// handled by the value, gradient and Hessian at the uniform point.
void check_prefixes(int motif, int depth, int last, int product,
                    const Counts& partial) {
    if (depth == 6) {
        int assignments = 0;
        for (int count : partial) assignments += count;
        const auto coefficient =
            1440LL * (product - prefix_sizes[0]) - 33333LL * assignments;
        ++checked[motif];
        if (150LL * coefficient < 720LL * stability * stability_term(product))
            ++negative_stability[motif];
        if (prefix_sizes[0] >= 2 && prefix_sizes[0] == prefix_sizes[5]
                && coefficient <= 0) ++nonpositive_pure[motif];
        if (coefficient < 0 && ++negative[motif] <= 4) {
            std::cout << "negative " << motif << ' ' << coefficient;
            for (int size : prefix_sizes) std::cout << ' ' << size;
            std::cout << '\n';
        }
        return;
    }
    const int largest = depth < 3 ? 9 : 10;
    for (int size = last; size <= largest; ++size) {
        Counts next;
        for (int i = 0; i < 60; ++i)
            next[i] = partial[i] * std::max(0, intersections[size][i] - depth);
        prefix_sizes[depth] = size;
        check_prefixes(motif, depth + 1, size, product * size, next);
    }
}

int main() {
    std::array<int,10> labels{};
    int index = 0;
    for (int i=0; i<5; ++i)
        for (int j=i+1; j<5; ++j) labels[index++] = (1<<i) | (1<<j);
    std::array<std::vector<unsigned>,2> copies;
    for (unsigned set=0; set<1024; ++set) {
        if (__builtin_popcount(set)!=6) continue;
        int edges=0, leaves=0, degree_three=0, center=-1;
        Order degrees{};
        for (int i=0; i<10; ++i) if (set & (1u<<i)) {
            for (int j=0; j<10; ++j)
                if ((set & (1u<<j)) && !(labels[i] & labels[j])) ++degrees[i];
            edges += degrees[i];
            leaves += degrees[i]==1;
            if (degrees[i]==3) { ++degree_three; center=i; }
        }
        if (degree_three!=1) continue;
        int short_arms=0;
        for (int j=0; j<10; ++j)
            if (degrees[j]==1 && !(labels[center] & labels[j])) ++short_arms;
        // At girth five, a disconnected six-set with a cycle is at most
        // a pentagon plus an isolated vertex, which has no degree-three vertex.
        // The degree and short-arm tests then distinguish the two motifs.
        if (edges==10 && leaves==3 && short_arms==1) copies[0].push_back(set);
        if (edges==12 && leaves==1 && short_arms==1) copies[1].push_back(set);
    }
    if (copies[0].size()!=60 || copies[1].size()!=60) return 2;

    std::array<int,5> symbols{0,1,2,3,4};
    std::vector<Order> stabilizer;
    do {
        Order action{};
        for (int i=0; i<10; ++i) {
            int image=0;
            for (int a=0; a<5; ++a)
                if (labels[i] & (1<<a)) image |= 1<<symbols[a];
            action[i]=std::find(labels.begin(), labels.end(), image)-labels.begin();
        }
        if (action[0]==0) stabilizer.push_back(action);
    } while (std::next_permutation(symbols.begin(), symbols.end()));
    if (stabilizer.size()!=12) return 3;

    Order order{0,1,2,3,4,5,6,7,8,9};
    int chambers=0;
    do {
        bool canonical=true;
        for (const auto& action: stabilizer) {
            Order image{};
            for (int i=0; i<10; ++i) image[i]=action[order[i]];
            if (image<order) { canonical=false; break; }
        }
        if (!canonical) continue;
        ++chambers;
        for (int motif=0; motif<2; ++motif) {
            unsigned prefix=0;
            for (int k=1; k<=10; ++k) {
                prefix |= 1u<<order[k-1];
                for (int i=0; i<60; ++i)
                    intersections[k][i]=__builtin_popcount(prefix & copies[motif][i]);
            }
            Counts initial;
            initial.fill(1);
            check_prefixes(motif, 0, 1, 1, initial);
        }
    } while (std::next_permutation(order.begin()+1, order.end()));
    std::cout << "chambers " << chambers << '\n';
    for (int motif=0; motif<2; ++motif)
        std::cout << "motif " << motif << " checked " << checked[motif]
                  << " negative " << negative[motif]
                  << " negative stability " << negative_stability[motif] << '\n';
    return chambers!=30240 || checked[0]!=149688000 || checked[1]!=149688000
        || negative[0] || negative[1] || nonpositive_pure[0] || nonpositive_pure[1]
        || negative_stability[0] || negative_stability[1];
}
