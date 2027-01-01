/*
 * Assortativity.cpp
 *
 *  Created on: Jun 13, 2015
 *      Author: Christian Staudt
 */

#include <cmath>

#include <networkit/auxiliary/Log.hpp>
#include <networkit/correlation/Assortativity.hpp>

namespace NetworKit {

Assortativity::Assortativity(const Graph &G, const std::vector<double> &attribute)
    : Algorithm(), G(&G), emptyVector(), emptyPartition(), attribute(&attribute),
      partition(&emptyPartition), nominal(false) {
    if (attribute.size() < G.upperNodeIdBound()) {
        throw std::runtime_error(
            "attribute list has incorrect length: there must be an entry for each node");
    }
}

Assortativity::Assortativity(const Graph &G, const Partition &partition)
    : Algorithm(), G(&G), emptyVector(), emptyPartition(), attribute(&emptyVector),
      partition(&partition), nominal(true) {
    if (partition.numberOfElements() < G.upperNodeIdBound()) {
        throw std::runtime_error(
            "partition has incorrect length: there must be an entry for each node");
    }
}

void Assortativity::run() {
    if (nominal) {
        // compact partition so matrix doesn't get unnecessarily large
        Partition P = *partition;
        P.compact();
        // create kxk mixing matrix with entries $e_{ij}$, the fraction of edge counts from nodes of
        // type i to nodes of type j. For undirected graphs, each edge {u, v} with u != v is counted
        // once in each direction and each self-loop is counted once; for directed graphs, each
        // edge is counted once. The matrix is normalized by the total of these counts (2m minus
        // the number of self-loops for undirected graphs, m for directed graphs).
        count k = P.upperBound();
        std::vector<std::vector<double>> E(k, std::vector<double>(k, 0.0));
        G->forEdges([&](node u, node v) {
            E[P[u]][P[v]] += 1;
            if (!G->isDirected() && u != v)
                E[P[v]][P[u]] += 1;
        });
        // row and column sums $a_i$ and $b_i$
        std::vector<double> a(k, 0.0);
        std::vector<double> b(k, 0.0);
        // normalize and calculate sums
        count m =
            G->isDirected() ? G->numberOfEdges() : 2 * G->numberOfEdges() - G->numberOfSelfLoops();
        for (index i = 0; i < k; ++i) {
            for (index j = 0; j < k; ++j) {
                E[i][j] = E[i][j] / m;
                a[i] += E[i][j];
                b[j] += E[i][j];
            }
        }
        // calculate coefficient $r = \frac{\sum_i e_{ii} - \sum_i a_i b_i}{1 - \sum_i a_i b_i}$
        double diagSum = 0.0;
        double abSum = 0.0;
        for (index i = 0; i < k; ++i) {
            diagSum += E[i][i];
            abSum += a[i] * b[i];
        }
        double r = (diagSum - abSum) / (double)(1 - abSum);
        INFO("diagSum: ", diagSum);
        INFO("abSum: ", abSum);
        INFO("r: ", r);
        coefficient = r;
    } else {
        // assortativity with respect to a continuous, ordinal-scaled node attribute is simply the
        // Pearson correlation coefficient of the lists x and y where (x_u, y_v) are the attributes
        // of connected pairs of nodes r_{xy} := \frac{\sum_{i=1}^n(x_i-\bar x)(y_i-\bar
        // y)}{\sqrt{\sum_{i=1}^n(x_i-\bar x)^2\cdot \sum_{i=1}^n(y_i-\bar y)^2}}
        // The pairs are counted as in the mixing matrix above: an undirected edge {u, v} with
        // u != v gives the pairs (x_u, x_v) and (x_v, x_u).

        const bool directed = G->isDirected();
        count m = directed ? G->numberOfEdges() : 2 * G->numberOfEdges() - G->numberOfSelfLoops();
        double xSum = 0.0;
        double ySum = 0.0;
        G->forEdges([&](node u, node v) {
            xSum += (*attribute)[u];
            ySum += (*attribute)[v];
            if (!directed && u != v) {
                xSum += (*attribute)[v];
                ySum += (*attribute)[u];
            }
        });
        double xMean = xSum / m;
        double yMean = ySum / m;

        double A = 0.0;
        double B = 0.0;
        double C = 0.0;
        G->forEdges([&](node u, node v) {
            double x = ((*attribute)[u] - xMean);
            double y = ((*attribute)[v] - yMean);
            A += x * y;
            B += x * x;
            C += y * y;
            if (!directed && u != v) {
                // xMean and yMean are equal, so the pair (x_v, x_u) swaps x and y
                A += x * y;
                B += y * y;
                C += x * x;
            }
        });

        double r = A / std::sqrt(B * C);
        coefficient = r;
    }
    hasRun = true;
}

double Assortativity::getCoefficient() const {
    return coefficient;
}

} // namespace NetworKit
