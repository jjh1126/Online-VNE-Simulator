#pragma once

#include "algorithms/vne_algorithm.hpp"

namespace vne {

int rootNode(const VirtualNetworkRequest& request,
             const std::vector<std::vector<int>>& incident);
std::optional<NodeId> refineRoot(
    const SubstrateGraph& graph, const VirtualNetworkRequest& request,
    const std::vector<std::vector<int>>& incident, int root, int maxD);
double candidateCost(const AlgorithmConfig& config, double cpuCost,
                     double pathCost, double before, double after);

}  // namespace vne
