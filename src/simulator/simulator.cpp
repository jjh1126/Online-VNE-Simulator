#include "simulator/simulator.hpp"

#include "algorithms/vineyard_algorithm.hpp"

#include <algorithm>
#include <chrono>
#include <optional>
#include <queue>

namespace vne {
std::optional<Embedding> embedBcp(
    SubstrateGraph& graph, const VirtualNetworkRequest& request,
    bool firstRequest, AlgorithmConfig config, RejectReason* reason);

std::optional<Embedding> embedMatchedGreedy(
    SubstrateGraph& graph, const VirtualNetworkRequest& request,
    GreedyObjective objective, const AlgorithmConfig& config,
    const RFDAlgorithm& rfd, RejectReason* reason);

namespace {

double cpuUtilization(const SubstrateGraph& graph) {
  double capacity = 0.0, residual = 0.0;
  for (int node = 0; node < graph.nodeCount; ++node) { capacity += graph.cpuCapacity[node]; residual += graph.cpuResidual[node]; }
  return capacity > 0.0 ? 1.0 - residual / capacity : 0.0;
}
double linkUtilization(const SubstrateGraph& graph) {
  double capacity = 0.0, residual = 0.0;
  for (const auto& edge : graph.edges) { capacity += edge.capacity; residual += edge.residual; }
  return capacity > 0.0 ? 1.0 - residual / capacity : 0.0;
}
void releaseEmbedding(SubstrateGraph& graph, const Embedding& embedding, const VirtualNetworkRequest& request) {
  for (int node = 0; node < static_cast<int>(embedding.virtualToSubstrate.size()); ++node) graph.releaseCpu(embedding.virtualToSubstrate[node], embedding.cpuAllocations[node]);
  if (!embedding.linkFlowPaths.empty()) {
    for (int edge = 0; edge < static_cast<int>(embedding.linkFlowPaths.size()); ++edge)
      for (const auto& flow : embedding.linkFlowPaths[edge]) graph.releaseBandwidth(flow.first, flow.second);
  } else {
    for (int edge = 0; edge < static_cast<int>(embedding.linkPaths.size()); ++edge) graph.releaseBandwidth(embedding.linkPaths[edge], request.edges[edge].bandwidth);
  }
}

}  // namespace

Simulator::Simulator(
    const SubstrateGraph& substrate,
    const std::vector<VirtualNetworkRequest>& requests,
    RFDVariant variant,
    SimulatorConfig config)
    : substrate_(substrate), requests_(requests), variant_(variant),
      config_(config) {}

SimulationResult Simulator::run() {
  const auto started = std::chrono::steady_clock::now();
  RFDAlgorithm algorithm(variant_, config_.algorithm);
  VineyardAlgorithm vineyard(
      config_.randomizedVineyard ? VineyardMode::Randomized : VineyardMode::Deterministic,
      config_.algorithm, config_.substrateSeed, config_.requestSeed);
  double initializationMs = 0.0;
  if (config_.greedyObjective == GreedyObjective::Rfd ||
      (!config_.greedyObjective && !config_.useBcp && !config_.useVineyard)) {
    const auto initializationStarted = std::chrono::steady_clock::now();
    algorithm.initialize(substrate_);
    initializationMs = std::chrono::duration<double, std::milli>(
        std::chrono::steady_clock::now() - initializationStarted).count();
  }
  int horizon = 1;
  for (const auto& request : requests_) horizon = std::max(horizon, request.departure + 1);
  if (config_.horizon > 0) horizon = config_.horizon;
  if (config_.warmup < 0 || config_.warmup >= horizon) throw std::runtime_error("warmup must be within the simulation horizon");
  std::vector<std::vector<int>> arrivals(horizon);
  for (int index = 0; index < static_cast<int>(requests_.size()); ++index) if (requests_[index].arrival < horizon) arrivals[requests_[index].arrival].push_back(index);

  struct Active { Embedding embedding; int request = -1; };
  std::vector<std::optional<Active>> active(requests_.size());
  std::priority_queue<std::pair<int, int>, std::vector<std::pair<int, int>>, std::greater<>> departures;
  SimulationResult result;
  result.summary.initializationMs = initializationMs;
  if (config_.greedyObjective) {
    result.summary.algorithm = *config_.greedyObjective == GreedyObjective::Rfd
        ? "VNE-RFD-G" : "VNE-BCP-G";
  } else if (config_.useBcp) {
    result.summary.algorithm = "VNE-BCP";
  } else if (config_.useVineyard) {
    result.summary.algorithm = config_.randomizedVineyard ? "R-ViNE-LB" : "D-ViNE-LB";
  } else {
    result.summary.algorithm = algorithmName(variant_);
  }
  result.summary.substrateSeed = config_.substrateSeed;
  result.summary.requestSeed = config_.requestSeed;
  result.summary.warmupTime = config_.warmup;
  result.summary.measurementEnd = horizon;
  bool firstRequest = true;
  double cpuSum = 0.0, linkSum = 0.0;

  for (int time = 0; time < horizon; ++time) {
    while (!departures.empty() && departures.top().first <= time) {
      const int requestIndex = departures.top().second; departures.pop();
      if (active[requestIndex]) { releaseEmbedding(substrate_, active[requestIndex]->embedding, requests_[requestIndex]); active[requestIndex].reset(); }
    }
    for (int requestIndex : arrivals[time]) {
      const auto& request = requests_[requestIndex];
      RejectReason reason = RejectReason::Route;
      const bool measured = request.arrival >= config_.warmup;
      const auto embeddingStarted = measured
          ? std::chrono::steady_clock::now()
          : std::chrono::steady_clock::time_point{};
      auto embedding = config_.greedyObjective
          ? embedMatchedGreedy(substrate_, request, *config_.greedyObjective,
                               config_.algorithm, algorithm, &reason)
          : config_.useBcp
          ? embedBcp(substrate_, request, firstRequest,
                     config_.algorithm, &reason)
          : config_.useVineyard
              ? vineyard.embed(substrate_, request, firstRequest, &reason)
              : algorithm.embed(substrate_, request, firstRequest, &reason);
      const double embeddingTimeMs = measured
          ? std::chrono::duration<double, std::milli>(
                std::chrono::steady_clock::now() - embeddingStarted).count()
          : 0.0;
      // Algorithm 3 applies to the first VNR attempt, not the first accepted VNR.
      firstRequest = false;
      RequestRecord record;
      record.embeddingTimeMs = embeddingTimeMs;
      record.algorithm = result.summary.algorithm;
      record.substrateSeed = config_.substrateSeed;
      record.requestSeed = config_.requestSeed;
      record.requestId = request.id;
      record.arrival = request.arrival;
      record.departure = request.departure;
      record.virtualNodes = static_cast<int>(request.nodes.size());
      record.virtualEdges = static_cast<int>(request.edges.size());
      record.accepted = embedding.has_value();
      record.reason = reason;
      record.revenue = embedding ? embedding->revenue : 0.0;
      record.cost = embedding ? embedding->cost : 0.0;
      record.cpuUtilization = cpuUtilization(substrate_);
      record.linkUtilization = linkUtilization(substrate_);
      if (embedding && embedding->boundaryLossComponentsValid) {
        record.boundaryLossComponentsValid = true;
        record.nodeBoundaryLossCost = embedding->nodeBoundaryLossCost;
        record.linkBoundaryLossCost = embedding->linkBoundaryLossCost;
        record.boundaryLossObjective = embedding->boundaryLossObjective;
      }
      if (config_.useVineyard) record.vineyard = vineyard.lastDiagnostic();
      if (measured) {
        result.records.push_back(record);
        ++result.summary.totalRequests;
        result.summary.totalEmbeddingTimeMs += embeddingTimeMs;
        if (embedding)
          result.summary.acceptedEmbeddingTimeMs += embeddingTimeMs;
        else
          result.summary.rejectedEmbeddingTimeMs += embeddingTimeMs;
      } else {
        ++result.summary.warmupRequests;
      }
      if (embedding) {
        if (measured) {
          ++result.summary.accepted;
          result.summary.revenue += embedding->revenue;
          result.summary.cost += embedding->cost;
        } else {
          ++result.summary.warmupAccepted;
        }
        active[requestIndex] = Active{std::move(*embedding), requestIndex};
        departures.push({request.departure, requestIndex});
      }
    }
    if (time >= config_.warmup) {
      cpuSum += cpuUtilization(substrate_);
      linkSum += linkUtilization(substrate_);
    }
  }
  const int measurementDuration = horizon - config_.warmup;
  result.summary.averageCpuUtilization = cpuSum / static_cast<double>(measurementDuration);
  result.summary.averageLinkUtilization = linkSum / static_cast<double>(measurementDuration);
  result.summary.runtimeMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
  return result;
}

}  // namespace vne
