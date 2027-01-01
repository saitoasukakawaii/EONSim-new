// One-cycle map for the fixed-step CPU, elastic, flow-driven WK3 network.
// Link against the same EONCardio1D library and build options as the 1D case.
#include "VesselPlan.h"
#include "eoncardio1d/JunctionHistory.hpp"
#include "eoncardio1d/JunctionDriver.hpp"
#include <array>
#include <iomanip>
#include <iostream>
#include <optional>
#include <set>
#include <sstream>

namespace {
void require(bool ok, const char* why) {
    if (!ok) throw std::runtime_error(why);
}

auto fields(Artery& v) {
    return std::array{v.Aold, v.Qold, v.U, v.c, v.P, v.WSS, v.deltaA, v.deltaQ,
                      v.cellAl_hat, v.cellAr_hat, v.cellQl_hat, v.cellQr_hat};
}

// The immutable warm plan owns its own buffers. Copy contents, never span handles.
void copyState(Artery& dst, Artery& src) {
    auto d = fields(dst), s = fields(src);
    for (size_t k = 0; k < s.size(); ++k) {
        require(s[k].size() == d[k].size(), "Mismatched 1D state");
        std::copy(s[k].begin(), s[k].end(), d[k].begin());
    }
    dst.A0Star = src.A0Star; dst.Q0Star = src.Q0Star;
    dst.AMStar = src.AMStar; dst.QMStar = src.QMStar;
    dst.maxCharacteristicSpeed = src.maxCharacteristicSpeed;
    dst.badCell = src.badCell;
    dst.Pc = src.Pc;
}

struct Network {
    VesselPlan plan;
    std::vector<NetNode> nodes;
    std::vector<Artery*> ports;
    std::optional<eon::cardio1d::jrs::Driver> junctions;

    Network(const YAML::Node& cfg, const TimeInfo& clock, const std::vector<std::string>& names)
        : plan(cfg) {
        require(!plan.accelerator(), "CPU backend required");
        auto net = cfg["network"];
        Options opt{};
        opt.fixDt = true;
        makeTopology(net, nodes);
        setInletOutletType(net, nodes, opt, true);
        setJunctionsType(cfg, nodes);
        require(!opt.parameterModel && !opt.useSST, "Unsupported network");
        initialOutlet(net, plan.data(), nodes, clock);
        junctions.emplace(cfg, plan.view(), nodes);
        std::set<std::string> wk;
        int inlets = 0;
        for (size_t i = 0; i < net.size(); ++i) {
            const auto node = net[i];
            auto& a = *plan.data()[i];
            require(!a.isCuff() && !a.isVein() && !a.visco && !a.womersley && !a.trackC0D,
                    "Requires elastic, memoryless arterial segments");
            if (node["inlet"]) {
                require(node["inlet"].as<std::string>() == "Q", "Expected prescribed Q");
                ++inlets;
            }
            if (node["outletType"]) {
                require(node["outletType"].as<std::string>() == "wk3", "WK3 only");
                wk.insert(a.name);
            }
        }
        require(inlets == 1 && wk.size() == names.size(), "Inlet or outlet count mismatch");
        for (const auto& label : names) {
            require(wk.erase(label) == 1, "Invalid outlet ordering");
            for (auto* a : plan.view()) if (a->name == label) ports.push_back(a);
        }
        require(ports.size() == names.size(), "Invalid outlet label");
    }

    void restore(Network& other) {
        for (size_t i = 0; i < plan.view().size(); ++i)
            copyState(*plan.data()[i], *other.plan.data()[i]);
        require(eon::cardio1d::JunctionHistory::capture(other.nodes).restore(nodes),
                "Invalid junction history");
    }

    // Cell order is the YAML network order, then increasing arclength.
    // Keep junction history at the warm state, recompute traces on the first step.
    void setCells(std::istream& in) {
        for (auto* a : plan.view()) {
            double speed = 0.;
            for (int j = 0; j < a->M; ++j) {
                double A, Q;
                require(bool(in >> A >> Q) && A > 0 && std::isfinite(A) && std::isfinite(Q),
                        "Invalid A/Q state");
                a->Aold[j] = A;
                a->Qold[j] = Q;
                a->U[j] = Q/A;
                a->P[j] = a->getPressure(A, a->A0[j], a->beta[j], a->Pext[j], a->Pdiastole);
                a->c[j] = a->getWaveSpeed(A, a->A0[j], a->beta[j], a->rho);
                speed = std::max(speed, std::abs(Q/A) + a->c[j]);
            }
            a->maxCharacteristicSpeed = speed;
        }
    }

    void writeCells(const std::vector<double>& previous = {}, double dt = 1.) {
        size_t k = 0;
        std::ostringstream out;
        out << std::setprecision(17) << "CELLS";
        for (auto* a : ports) out << ' ' << a->Pc;
        for (auto* a : plan.view()) {
            for (int j = 0; j < a->M; ++j, ++k) {
                double A = a->Aold[j];
                double p = a->getPressure(A, a->A0[j], a->beta[j], a->Pext[j], a->Pdiastole);
                out << ' ' << A << ' ' << a->Qold[j] << ' ' << p << ' '
                    << (previous.empty() ? 0. : (A-previous.at(k))/dt);
            }
        }
        std::cout << out.str() << std::endl;
    }

    // Q samples at the requested step ends, in command-line port order.
    void cycle(TimeInfo& clock, int stride, std::ostream* stream = nullptr,
               std::vector<double>* previous = nullptr, int phaseStride = 0) {
        eon::cardio1d::jrs::Diagnostics stats;
        const int start = clock.cycle;
        int elapsed = 0;
        while (clock.cycle == start) {
            if (previous && clock.step % clock.tmstps == clock.tmstps-stride)
                for (auto* a : plan.view())
                    previous->insert(previous->end(), a->Aold.begin(), a->Aold.end());
            // Emit the two endpoints of the last 3D interval of each phase.
            if (phaseStride && elapsed % phaseStride == phaseStride-stride) writeCells();
            plan.advanceClock(clock, true);
            if (junctions->enabled()) {
                plan.advanceOneStepChecked(clock.dt, [&] {
                    solveNodesInTeam(plan.data(), nodes, clock, {}, true);
                    junctions->advance(clock.dt, stats, clock.tstart - 0.5*clock.dt);
                });
                plan.validateState(clock);
            } else {
                plan.advanceOneStep(clock, nodes);
            }
            if (phaseStride && ++elapsed % phaseStride == 0) writeCells();
            if (stream && clock.step % stride == 0)
                for (auto* a : ports) *stream << ' ' << a->QMStar;
        }
    }
};
}

int main(int argc, char** argv) try {
    require(argc >= 4, "usage: cycle-map network.yaml samples outlet [outlet ...]");
    const auto cfg = YAML::LoadFile(argv[1]);
    const auto solver = cfg["solver"];
    require(!cfg["tuneWindKessel"] && !cfg["Pressurization"] && !solver["scheme"] &&
            !solver["dt"] && cfg["testCase"].as<std::string>("default") == "default",
            "Expected standard fixed-step network");
    TimeInfo clock{};
    clock.Period = solver["Period"].as<double>();
    clock.tmstps = solver["nsteps"].as<int>();
    clock.CFL = solver["Ccfl"].as<double>();
    clock.cycles = 101;
    clock.FinalTime = clock.Period * clock.cycles;
    const int samples = std::stoi(argv[2]);
    require(clock.Period > 0 && clock.tmstps > 0 && samples > 0 &&
            clock.tmstps % samples == 0 && clock.CFL > 0 && clock.CFL <= 1, "Invalid clock");
    clock.dt = clock.Period / clock.tmstps;
    clock.outputNstep = clock.tmstps / samples;
    const std::vector<std::string> names(argv + 3, argv + argc);
    Network warm(cfg, clock, names), trial(cfg, clock, names);
    std::cout << std::setprecision(17);
    double dp = 0, da = 0, dq = 0;
    for (;;) {
        trial.restore(warm);
        warm.cycle(clock, 1);
        dp = da = dq = 0;
        for (size_t i = 0; i < names.size(); ++i)
            dp = std::max(dp, std::abs(warm.ports[i]->Pc - trial.ports[i]->Pc));
        for (size_t i = 0; i < warm.plan.view().size(); ++i) {
            auto& a = *warm.plan.data()[i];
            auto& b = *trial.plan.data()[i];
            for (size_t k = 0; k < a.Aold.size(); ++k) {
                da = std::max(da, std::abs(a.Aold[k]-b.Aold[k])/a.Aold[k]);
                dq = std::max(dq, std::abs(a.Qold[k]-b.Qold[k]));
            }
        }
        if (clock.cycle >= 32 && dp < .133322 && da < 1e-5 && dq < 1e-9) break;
        require(clock.cycle < 100, "1D warm-up did not close");
    }
    std::cout << "WARM " << clock.cycle << ' ' << dp << ' ' << da << ' ' << dq;
    for (auto* a : warm.ports) std::cout << ' ' << a->Pc;
    std::cout << std::endl;
    std::string request;
    while (std::getline(std::cin, request)) {
        std::istringstream in(request);
        int trace;
        require(bool(in >> trace) && trace >= 0 && trace <= 4, "Missing trace flag");
        int phases = 0;
        if (trace == 4)
            require(bool(in >> phases) && phases > 0 && samples % phases == 0,
                    "Phases must divide the sample count");
        if (trace == 2) {
            warm.writeCells();
            continue;
        }
        trial.restore(warm);
        for (auto* a : trial.ports)
            require(bool(in >> a->Pc) && std::isfinite(a->Pc), "Invalid Pc (Pa)");
        if (trace >= 3) trial.setCells(in);
        require((in >> std::ws).eof(), "Extra input");
        auto t = clock;
        if (trace == 4) {
            trial.cycle(t, clock.outputNstep, nullptr, nullptr, clock.tmstps/phases);
            continue;
        }
        if (trace == 3) {
            std::vector<double> previous;
            trial.cycle(t, clock.outputNstep, nullptr, &previous);
            trial.writeCells(previous, clock.outputNstep*clock.dt);
            continue;
        }
        std::ostringstream wave;
        wave << std::setprecision(17);
        trial.cycle(t, clock.outputNstep, trace ? &wave : nullptr);
        std::cout << "MAP";
        for (auto* a : trial.ports) std::cout << ' ' << a->Pc;
        std::cout << wave.str() << std::endl;
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr << "cycle-map: " << e.what() << '\n';
    return 1;
}
