#ifndef TANDEMTWISTER_DBSCAN_HPP
#define TANDEMTWISTER_DBSCAN_HPP

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <utility>
#include <vector>
#include <armadillo>

namespace tandemtwister {

/**
 * DBSCAN clustering of the rows of a matrix (euclidean distance, a point is its own neighbour).
 * Many reads of a tandem repeat have exactly the same features, so identical rows are clustered as one row with a weight.
 * The result is the same as with every row on its own, but the time depends on the number of different rows and not on
 * the number of reads. It replaces mlpack, which was only used for this function and has no conda package for Apple Silicon.
 * @param features: one row for each read
 * @param eps: the radius of the neighbourhood (inclusive)
 * @param min_points: the number of reads in the neighbourhood of a core point, also the smallest size of a cluster
 * @return: the row indices of each cluster (ordered by their first row) and of the noise
 */
inline std::pair<std::vector<std::vector<uint32_t>>, std::vector<uint32_t>> dbscan(const arma::mat& features, double eps, uint32_t min_points) {
    const uint32_t n_rows = static_cast<uint32_t>(features.n_rows);
    const uint32_t n_cols = static_cast<uint32_t>(features.n_cols);
    std::vector<std::vector<uint32_t>> clusters;
    std::vector<uint32_t> noise;
    if (n_rows == 0) {
        return {clusters, noise};
    }

    // group the identical rows
    std::vector<uint32_t> order(n_rows);
    std::iota(order.begin(), order.end(), 0);
    auto compare_rows = [&](uint32_t a, uint32_t b) {
        for (uint32_t col = 0; col < n_cols; ++col) {
            if (features(a, col) != features(b, col)) {
                return features(a, col) < features(b, col) ? -1 : 1;
            }
        }
        return 0;
    };
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
        const int result = compare_rows(a, b);
        return result != 0 ? result < 0 : a < b;
    });
    std::vector<std::vector<uint32_t>> groups;
    for (const uint32_t row : order) {
        if (groups.empty() || compare_rows(groups.back().front(), row) != 0) {
            groups.emplace_back();
        }
        groups.back().push_back(row);
    }
    // the groups in the order of their first read
    std::sort(groups.begin(), groups.end(), [](const auto& a, const auto& b) { return a.front() < b.front(); });

    const uint32_t n_groups = static_cast<uint32_t>(groups.size());
    std::vector<double> points(static_cast<size_t>(n_groups) * n_cols);
    for (uint32_t g = 0; g < n_groups; ++g) {
        for (uint32_t col = 0; col < n_cols; ++col) {
            points[static_cast<size_t>(g) * n_cols + col] = features(groups[g].front(), col);
        }
    }
    auto is_neighbour = [&](uint32_t a, uint32_t b) {
        double sum = 0.0;
        const double* point_a = &points[static_cast<size_t>(a) * n_cols];
        const double* point_b = &points[static_cast<size_t>(b) * n_cols];
        for (uint32_t col = 0; col < n_cols; ++col) {
            const double difference = point_a[col] - point_b[col];
            sum += difference * difference;
        }
        return std::sqrt(sum) <= eps;
    };

    // core points: enough reads in the neighbourhood
    std::vector<uint64_t> n_neighbours(n_groups, 0);
    for (uint32_t a = 0; a < n_groups; ++a) {
        n_neighbours[a] += groups[a].size();
        for (uint32_t b = a + 1; b < n_groups; ++b) {
            if (is_neighbour(a, b)) {
                n_neighbours[a] += groups[b].size();
                n_neighbours[b] += groups[a].size();
            }
        }
    }

    // connect the core points to clusters
    const int64_t unlabelled = -1;
    std::vector<int64_t> labels(n_groups, unlabelled);
    int64_t n_labels = 0;
    auto is_core = [&](uint32_t g) { return n_neighbours[g] >= min_points; };
    for (uint32_t g = 0; g < n_groups; ++g) {
        if (labels[g] != unlabelled || !is_core(g)) {
            continue;
        }
        labels[g] = n_labels;
        std::vector<uint32_t> to_visit = {g};
        while (!to_visit.empty()) {
            const uint32_t current = to_visit.back();
            to_visit.pop_back();
            for (uint32_t other = 0; other < n_groups; ++other) {
                if (labels[other] == unlabelled && is_core(other) && is_neighbour(current, other)) {
                    labels[other] = n_labels;
                    to_visit.push_back(other);
                }
            }
        }
        ++n_labels;
    }
    // a border point belongs to the cluster of the first core point (in the order of the reads) in its neighbourhood, like in mlpack
    for (uint32_t g = 0; g < n_groups; ++g) {
        if (is_core(g)) {
            continue;
        }
        for (uint32_t core = 0; core < n_groups; ++core) {
            if (is_core(core) && is_neighbour(g, core)) {
                labels[g] = labels[core];
                break;
            }
        }
    }

    std::vector<std::vector<uint32_t>> labelled(n_labels);
    for (uint32_t g = 0; g < n_groups; ++g) {
        auto& target = labels[g] == unlabelled ? noise : labelled[labels[g]];
        target.insert(target.end(), groups[g].begin(), groups[g].end());
    }
    // a cluster that lost its border points to another cluster can be too small, then its reads are noise
    for (auto& cluster : labelled) {
        if (cluster.size() < min_points) {
            noise.insert(noise.end(), cluster.begin(), cluster.end());
        }
        else {
            std::sort(cluster.begin(), cluster.end());
            clusters.push_back(std::move(cluster));
        }
    }
    std::sort(noise.begin(), noise.end());
    std::sort(clusters.begin(), clusters.end(), [](const auto& a, const auto& b) { return a.front() < b.front(); });
    return {clusters, noise};
}

} // namespace tandemtwister

#endif
