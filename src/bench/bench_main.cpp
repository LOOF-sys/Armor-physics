// Headless runner: builds a preset scene, runs it, and prints penetration /
// temperature / timing so physics changes can be validated without the GUI.
//
//   ArmorBench --list
//   ArmorBench --scene 0 --budget 100000 --time-us 400
//   ArmorBench --scene 1 --level 25 --steps 2000 --threads 8
//   ArmorBench --scene 17 --level 23 --time-us 200            (reactive armour: charge report, base penetration)
//   ArmorBench --scene 17 --level 23 --no-projectile --initiate --time-us 30   (Gurney plate velocities)
#include "Analysis.h"
#include "Simulation.h"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <unordered_map>

using namespace ap;

int main(int argc, char** argv) {
    int sceneIdx = 0, level = -100, threads = 0;
    double budget = 100000, timeUs = -1, every = -1;
    long long maxSteps = -1;
    bool structure = false, projectile = false, noTarget = false, optimize = false, dumpProjectile = false, air = false;
    int advanced = -1; // --advanced / --legacy; -1 = scene default (advanced since 2026-11-05)
    double speed = -1, kcMul = -1, courant = -1, contactCourant = -1, damp[3] = {-1, -1, -1};
    int projPreset = -1, blockSizeOpt = -1;
    double unlockStrain = -1;
    Vec3 blockSize{0, 0, 0};
    bool noProjectile = false, initiateAll = false, dropBase = false;
    bool tileShot = false;
    int tileKind = -1; // --tile K: replace the scene by one reactive-armour assembly (ReactiveArmourKind), no projectile
    std::string baseName = "Base armour";
    std::string swapFrom, swapTo;
    struct MatSet { std::string name, key; double value; };
    std::vector<MatSet> matSets; // --mat NAME KEY VALUE (SI units, keys of materialFields(), e.g. initE 4e6)
    for (int i = 1; i < argc; ++i) {
        auto next = [&](double def) { return i + 1 < argc ? std::atof(argv[++i]) : def; };
        if (!std::strcmp(argv[i], "--list")) {
            const auto names = scenePresetNames();
            for (size_t k = 0; k < names.size(); ++k) std::printf("%2zu  %s\n", k, names[k].c_str());
            return 0;
        }
        if (!std::strcmp(argv[i], "--scene")) sceneIdx = (int)next(0);
        else if (!std::strcmp(argv[i], "--level")) level = (int)next(24);
        else if (!std::strcmp(argv[i], "--budget")) budget = next(1e5);
        else if (!std::strcmp(argv[i], "--time-us")) timeUs = next(100);
        else if (!std::strcmp(argv[i], "--steps")) maxSteps = (long long)next(1000);
        else if (!std::strcmp(argv[i], "--threads")) threads = (int)next(0);
        else if (!std::strcmp(argv[i], "--every-us")) every = next(10);
        else if (!std::strcmp(argv[i], "--structure")) structure = true;
        else if (!std::strcmp(argv[i], "--projectile")) projectile = true;
        else if (!std::strcmp(argv[i], "--no-target")) noTarget = true;
        else if (!std::strcmp(argv[i], "--speed")) speed = next(1000);
        else if (!std::strcmp(argv[i], "--proj")) projPreset = (int)next(0);
        else if (!std::strcmp(argv[i], "--block") && i + 3 < argc) {
            blockSize = {(float)std::atof(argv[i + 1]), (float)std::atof(argv[i + 2]), (float)std::atof(argv[i + 3])};
            i += 3;
        }
        else if (!std::strcmp(argv[i], "--optimize")) optimize = true;
        else if (!std::strcmp(argv[i], "--advanced")) advanced = 1;
        else if (!std::strcmp(argv[i], "--legacy")) advanced = 0;
        else if (!std::strcmp(argv[i], "--air")) air = true;
        else if (!std::strcmp(argv[i], "--block-size")) blockSizeOpt = (int)next(4);
        else if (!std::strcmp(argv[i], "--unlock-strain")) unlockStrain = next(2e-4);
        else if (!std::strcmp(argv[i], "--dump-projectile")) dumpProjectile = true;
        else if (!std::strcmp(argv[i], "--no-projectile")) noProjectile = true;
        else if (!std::strcmp(argv[i], "--tile")) tileKind = (int)next(0);
        else if (!std::strcmp(argv[i], "--tile-shot")) tileShot = true; // keep the projectile: shoot the lone tile face-on
        else if (!std::strcmp(argv[i], "--initiate")) initiateAll = true;
        else if (!std::strcmp(argv[i], "--drop-base")) dropBase = true;     // remove the base-armour parts (ERA alone)
        else if (!std::strcmp(argv[i], "--base") && i + 1 < argc) baseName = argv[++i]; // base-armour part name filter
        else if (!std::strcmp(argv[i], "--mat") && i + 3 < argc) { matSets.push_back({argv[i + 1], argv[i + 2], std::atof(argv[i + 3])}); i += 3; }
        else if (!std::strcmp(argv[i], "--swap-material") && i + 2 < argc) { swapFrom = argv[i + 1]; swapTo = argv[i + 2]; i += 2; }
        else if (!std::strcmp(argv[i], "--kc")) kcMul = next(1);
        else if (!std::strcmp(argv[i], "--contact-courant")) contactCourant = next(0.5);
        else if (!std::strcmp(argv[i], "--courant")) courant = next(0.2);
        else if (!std::strcmp(argv[i], "--damp") && i + 3 < argc) {
            damp[0] = std::atof(argv[i + 1]); damp[1] = std::atof(argv[i + 2]); damp[2] = std::atof(argv[i + 3]);
            i += 3;
        }
    }

    MaterialDB db;
    for (const MatSet& ms : matSets)
        for (int k = 0; k < db.size(); ++k)
            if (db[k].name.find(ms.name) != std::string::npos)
                for (const MaterialField& f : materialFields())
                    if (ms.key == f.key) {
                        db.at(k).*(f.ptr) = (float)ms.value;
                        std::printf("Material '%s': %s = %g\n", db[k].name.c_str(), f.key, ms.value);
                    }
    Scene scene = makeScenePreset(sceneIdx);
    if (projPreset >= 0) scene.projectile = makeProjectilePreset(projPreset);
    if (speed > 0) scene.projectile.velocity = (float)speed;
    if (tileKind >= 0) {
        scene.parts.clear(); scene.groups.clear();
        placeReactiveArmour(scene, reactiveArmourParts((ReactiveArmourKind)tileKind), {0, 0.2f, 0}, {0, 0, 0}, true, "tile");
        if (!tileShot) noProjectile = true;
    }
    if (noProjectile) scene.hasProjectile = false;
    if (dropBase)
        scene.parts.erase(std::remove_if(scene.parts.begin(), scene.parts.end(),
                                         [&](const Part& p) { return p.name.find(baseName) != std::string::npos; }),
                          scene.parts.end());
    if (!swapFrom.empty()) // e.g. inert ERA: --swap-material "ERA explosive" "Rubber (NERA interlayer)"
        for (Part& p : scene.parts)
            if (p.material.find(swapFrom) != std::string::npos) p.material = swapTo;
    if (noTarget) {
        // keep a tiny far-away anchor so the shot line has a reference point
        scene.parts.clear();
        Part p; p.name = "Marker"; p.material = "RHA Steel"; p.size = {0.02f, 0.02f, 0.02f}; p.position = {0.5f, 0, 0};
        p.anchor = AnchorKind::Rigid;
        scene.parts.push_back(p);
        scene.projectile.aimOffset = {2.0f, 0, 0}; // miss the marker
        scene.autoGround = false;
        scene.groundY = -100.f;
    }
    if (blockSize.x > 0 && !scene.parts.empty()) {
        scene.parts[0].size = blockSize;
        scene.parts[0].position.y = blockSize.y * 0.5f;
    }
    SimSettings set = scene.settings;
    if (kcMul > 0) set.contactStiffness = (float)kcMul;
    if (optimize) set.autoOptimize = true;
    if (advanced >= 0) set.advancedMaterials = advanced != 0;
    if (air) scene.air.enabled = true;
    std::printf("Material models: %s\n", set.advancedMaterials ? "advanced (JC damage / JH-2 / RHT / Mie-Grueneisen)" : "legacy");
    if (blockSizeOpt > 0) set.optimizeBlock = blockSizeOpt;
    if (unlockStrain > 0) set.optimizeStrain = (float)unlockStrain;
    if (courant > 0) set.courant = (float)courant;
    if (contactCourant > 0) set.contactCourant = (float)contactCourant;
    if (damp[0] >= 0) { set.bondDamping = (float)damp[0]; set.contactDamping = (float)damp[1]; set.shockViscosity = (float)damp[2]; }
    if (structure) set.mode = TestMode::Structure;
    if (projectile) set.mode = TestMode::Projectile;
    set.threads = threads;
    set.particleBudget = budget;
    set.level = level > -100 ? level : (scene.settings.level <= 0 ? scene.settings.level : Simulation::autoLevel(scene, db, budget));

    std::printf("Scene   : %s\n", scenePresetNames()[sceneIdx].c_str());
    std::printf("Level   : %s\n", Simulation::levelName(set.level).c_str());
    const LevelEstimate est = Simulation::estimate(scene, db, set.level);
    std::printf("Estimate: %.0f particles, %.0f MB\n", est.particles, est.memoryMB);

    Simulation sim;
    std::string err;
    if (!sim.build(scene, db, set, err)) { std::printf("BUILD FAILED: %s\n", err.c_str()); return 1; }
    std::printf("Built   : %s\n", sim.report().summary.c_str());
    if (set.autoOptimize)
        std::printf("Optimizer: %zu rigid blocks, %zu particles inside them\n", sim.rigidBlockCount(),
                    sim.rigidParticleCount());
    const ShotInfo& shot = sim.shot();
    if (shot.valid) {
        std::printf("Shot    : %s, %.1f kg at %.0f m/s, LOS %.1f mm, hit=%d\n", scene.projectile.name.c_str(),
                    shot.projectileMass, shot.velocity, shot.losThickness * 1e3, shot.hit);
        if (shot.hit && shot.firstMaterial >= 0) {
            const int pm = db.find(scene.projectile.kind == ProjectileKind::CoredShot ? scene.projectile.material
                                                                                         : scene.projectile.material);
            const PenetrationEstimate pe =
                estimatePenetration(db[pm], sim.materials()[shot.firstMaterial], shot.velocity,
                                    scene.projectile.kind == ProjectileKind::CoredShot ? scene.projectile.coreLength
                                                                                       : scene.projectile.length);
            std::printf("Tate    : %.1f mm (hydrodynamic %.1f mm, Rt %.2f GPa, Yp %.2f GPa%s)\n", pe.depth * 1e3,
                        pe.hydrodynamic * 1e3, pe.targetResistance * 1e-9, pe.penetratorStrength * 1e-9,
                        pe.rigid ? ", rigid" : "");
        }
    }
    // ---- reactive armour / base armour bookkeeping ----
    const auto& charges0 = sim.reactiveCharges();
    if (!charges0.empty()) {
        std::printf("Reactive charges: %zu\n", charges0.size());
        for (size_t c = 0; c < charges0.size(); ++c)
            std::printf("  #%zu %-44s %6zu particles %.3f kg\n", c, sim.partName(charges0[c].part).c_str(),
                        charges0[c].members.size(), charges0[c].mass);
    }
    if (initiateAll)
        for (int c = 0; c < (int)charges0.size(); ++c) sim.initiateCharge(c);
    // Residual penetration into the base armour: columns along the shot line over the parts whose name
    // contains baseName; depth of the deepest projectile particle beyond the base face in its own column.
    std::unordered_map<int64_t, std::pair<float, float>> baseCols;
    Vec3 bu(1, 0, 0), bv(0, 1, 0), bdir(0, 0, 1), baim(0, 0, 0);
    const float bcell = 2.f * sim.spacing();
    auto bkey = [&](const Vec3& r) {
        const int64_t a = (int64_t)std::floor(dot(r, bu) / bcell), b = (int64_t)std::floor(dot(r, bv) / bcell);
        return (a << 32) ^ (b & 0xffffffffLL);
    };
    if (shot.valid) {
        const Mat3 F = frameFromForward(shot.dir);
        bu = F.column(0); bv = F.column(1); bdir = shot.dir; baim = shot.aim;
        const ParticleStore& ps = sim.store();
        for (size_t i = 0; i < ps.size(); ++i) {
            if (ps.flags[i] & PF_PROJECTILE) continue;
            if (ps.part[i] >= sim.partCount() || sim.partName(ps.part[i]).find(baseName) == std::string::npos) continue;
            const Vec3 r = ps.pos[i] - baim;
            const float sA = dot(r, bdir), rad = ps.radius[i];
            auto [it, fresh] = baseCols.try_emplace(bkey(r), sA - rad, sA + rad);
            if (!fresh) { it->second.first = std::min(it->second.first, sA - rad); it->second.second = std::max(it->second.second, sA + rad); }
        }
        if (!baseCols.empty()) std::printf("Base armour: parts matching \"%s\" (%zu columns)\n", baseName.c_str(), baseCols.size());
    }
    // Only interior columns count (all 8 neighbouring columns are base armour too): a fragment flying past
    // the side of the block inside an edge column is not penetration.
    std::unordered_map<int64_t, std::pair<float, float>> baseInner;
    for (const auto& [key, fb] : baseCols) {
        const int64_t a = key >> 32, b = int64_t(int32_t(uint32_t(key & 0xffffffffLL)));
        bool inner = true;
        for (int64_t da = -1; da <= 1 && inner; ++da)
            for (int64_t db = -1; db <= 1 && inner; ++db)
                if (!baseCols.count(((a + da) << 32) ^ ((b + db) & 0xffffffffLL))) inner = false;
        if (inner) baseInner.emplace(key, fb);
    }
    bool basePerforated = false;
    auto basePenetration = [&]() {
        float depth = 0.f;
        const ParticleStore& ps = sim.store();
        for (size_t i = 0; i < ps.size(); ++i) {
            if (!(ps.flags[i] & PF_PROJECTILE) || (ps.flags[i] & PF_DEAD)) continue;
            const Vec3 r = ps.pos[i] - baim;
            const auto it = baseInner.find(bkey(r));
            if (it == baseInner.end()) continue;
            const float sA = dot(r, bdir);
            depth = std::max(depth, sA - it->second.first);
            if (sA > it->second.second + 2.f * sim.spacing()) basePerforated = true;
        }
        return depth;
    };
    const std::vector<Vec3> startPos = sim.store().pos; // for structural sag
    auto maxSag = [&]() {
        const ParticleStore& ps = sim.store();
        float sag = 0.f;
        for (size_t i = 0; i < ps.size() && i < startPos.size(); ++i)
            if (!(ps.flags[i] & (PF_DEAD | PF_PROJECTILE))) sag = std::max(sag, startPos[i].y - ps.pos[i].y);
        return sag;
    };
    const double tEnd = timeUs > 0 ? timeUs * 1e-6 : (sim.autoStopTime() > 0 ? sim.autoStopTime() : 1e-3);
    const double printEvery = every > 0 ? every * 1e-6 : tEnd / 20.0;
    double nextPrint = 0;
    const auto t0 = std::chrono::steady_clock::now();
    std::printf("%10s %8s %10s %9s %9s %7s %8s %9s %8s %7s %9s %9s\n", "t(us)", "steps", "dt(ns)", "depth(mm)",
                "v(m/s)", "mass%", "maxT(K)", "awake", "broken", "ms/st", "KE(kJ)", "heat(kJ)");
    while (sim.time() < tEnd && (maxSteps < 0 || (long long)sim.stats().steps < maxSteps)) {
        sim.step();
        if (sim.time() >= nextPrint || sim.time() >= tEnd) {
            sim.computeStats();
            const SimStats& s = sim.stats();
            std::string extra;
            if (!baseCols.empty()) { char b[64]; std::snprintf(b, sizeof b, " base=%.1fmm", basePenetration() * 1e3); extra += b; }
            if (s.reactiveCharges) {
                float pk = 0, fl = 0;
                for (const ReactiveCharge& ch : sim.reactiveCharges())
                    if (!ch.initiated) { pk = std::max(pk, ch.peakPressure); fl = std::max(fl, ch.peakFluence); }
                char b[96];
                std::snprintf(b, sizeof b, " ERA=%zu/%zu", s.chargesInitiated, s.reactiveCharges);
                extra += b;
                if (s.chargesInitiated < s.reactiveCharges) {
                    float vmax = 0.f;
                    const ParticleStore& ps = sim.store();
                    for (const ReactiveCharge& ch : sim.reactiveCharges())
                        if (!ch.initiated)
                            for (uint32_t i : ch.members)
                                if (!(ps.flags[i] & PF_DEAD)) vmax = std::max(vmax, length(ps.vel[i]));
                    std::snprintf(b, sizeof b, " (unfired: Pmax %.2f GPa, Emax %.2f MJ/m2, vmax %.0f m/s)", pk * 1e-9,
                                  fl * 1e-6, vmax);
                    extra += b;
                }
            }
            std::printf("%10.2f %8llu %10.3f %9.1f %9.1f %7.1f %8.0f %9zu %8zu %7.2f %9.1f %9.1f%s%s%s\n", s.time * 1e6,
                        (unsigned long long)s.steps, s.dt * 1e9, s.penetration * 1e3, s.projectileVelocity,
                        s.projectileMassFraction * 100.0, s.maxTemp, s.awake, s.brokenBonds, s.stepMs,
                        s.kineticEnergy * 1e-3, s.heatEnergy * 1e-3, s.perforated ? " PERFORATED" : "",
                        s.dead ? (" dead=" + std::to_string(s.dead)).c_str() : "", extra.c_str());
            if (!scene.hasProjectile)
                std::printf("           sag %.4f mm, rigid blocks %zu (%zu particles)\n", maxSag() * 1e3,
                            sim.rigidBlockCount(), sim.rigidParticleCount());
            std::fflush(stdout);
            nextPrint += printEvery;
        }
    }
    sim.computeStats();
    if (dumpProjectile && sim.shot().valid) {
        // Temperature profile along the projectile axis (10 bins from nose to tail).
        const ParticleStore& ps = sim.store();
        const Vec3 dir = sim.shot().dir, entry = sim.shot().entry;
        float smin = 1e30f, smax = -1e30f;
        for (size_t i = 0; i < ps.size(); ++i)
            if ((ps.flags[i] & PF_PROJECTILE) && !(ps.flags[i] & PF_DEAD)) {
                const float sAlong = dot(ps.pos[i] - entry, dir);
                smin = std::min(smin, sAlong);
                smax = std::max(smax, sAlong);
            }
        std::printf("\nProjectile profile (s from entry, mm): bin  count  meanT  maxT  centreMaxT  meanDamage\n");
        const int bins = 10;
        for (int b = 0; b < bins; ++b) {
            const float lo = smin + (smax - smin) * b / bins, hi = smin + (smax - smin) * (b + 1) / bins;
            int c = 0; double sumT = 0; float maxT = 0, centreT = 0; double dmg = 0;
            for (size_t i = 0; i < ps.size(); ++i) {
                if (!(ps.flags[i] & PF_PROJECTILE) || (ps.flags[i] & PF_DEAD)) continue;
                const Vec3 r = ps.pos[i] - entry;
                const float sAlong = dot(r, dir);
                if (sAlong < lo || sAlong >= hi + 1e-6f) continue;
                ++c; sumT += ps.temp[i]; maxT = std::max(maxT, ps.temp[i]);
                if (length(r - dir * sAlong) < 0.6f * sim.spacing()) centreT = std::max(centreT, ps.temp[i]);
                dmg += ps.bCount[i] ? 1.0 - double(ps.intact[i]) / ps.bCount[i] : 0.0;
            }
            std::printf("  [%7.1f,%7.1f) %5d %7.0f %7.0f %7.0f %6.2f\n", lo * 1e3, hi * 1e3, c, c ? sumT / c : 0.0, maxT, centreT, c ? dmg / c : 0.0);
        }
    }
    const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    const SimStats& s = sim.stats();
    {
        const ParticleStore& ps = sim.store();
        size_t cold = 0;
        float minT = 1e30f;
        for (size_t i = 0; i < ps.size(); ++i) {
            if (ps.flags[i] & PF_DEAD) continue;
            minT = std::min(minT, ps.temp[i]);
            if (ps.temp[i] < 250.f) ++cold;
        }
        std::printf("\nColdest particle %.1f K, %zu particles below 250 K\n", minT, cold);
    }
    std::printf("Phase ms/step: lists %.2f  A %.2f  B %.2f  C %.2f  D %.2f  blocks %.2f  grid %.2f  misc %.2f\n",
                s.phaseMs[0] / s.steps, s.phaseMs[1] / s.steps, s.phaseMs[2] / s.steps, s.phaseMs[3] / s.steps,
                s.phaseMs[4] / s.steps, s.phaseMs[5] / s.steps, s.phaseMs[6] / s.steps, s.phaseMs[7] / s.steps);
    const double booked = s.kineticEnergy + s.elasticEnergy + s.heatEnergy + s.escapedEnergy + s.coldWork +
                          s.gasEnergyChange + s.gasOutflow;
    const double input = s.initialEnergy + s.chemicalReleased;
    std::printf("\nEnergy (kJ): initial KE %.1f + chemical %.1f | now KE %.1f + elastic %.1f + heat %.1f + cold work %.1f + escaped %.1f"
                " + gas %.1f + gas out %.1f = %.1f (%+.1f%%; heat debt %.1f)\n",
                s.initialEnergy * 1e-3, s.chemicalReleased * 1e-3, s.kineticEnergy * 1e-3, s.elasticEnergy * 1e-3,
                s.heatEnergy * 1e-3, s.coldWork * 1e-3, s.escapedEnergy * 1e-3, s.gasEnergyChange * 1e-3,
                s.gasOutflow * 1e-3, booked * 1e-3, input > 0 ? 100.0 * (booked / input - 1.0) : 0.0, s.heatDebt * 1e-3);
    std::printf("  heat sources: plastic %.1f, bond viscosity %.1f, contact damping %.1f, friction %.1f, "
                "conduction net %.3f, thermal-expansion work %.1f, radiated %.1f, bond-failure release %.1f\n",
                s.plasticHeat * 1e-3, s.viscousHeat * 1e-3, s.contactHeat * 1e-3, s.frictionHeat * 1e-3,
                s.conductionNet * 1e-3, s.thermalWork * 1e-3, s.radiated * 1e-3, s.bondRelease * 1e-3);
    if (!sim.reactiveCharges().empty()) {
        std::printf("\nReactive charges (Walker-Wasley initiation, Gurney sandwich; VM/VN = front/rear plate m/s):\n");
        std::printf("  %-3s %-34s %8s %9s %9s %8s %8s %8s %8s %8s %8s %6s %8s %8s %8s\n", "#", "part", "init(us)",
                    "peakP GPa", "E MJ/m2", "C kg", "M kg", "N kg", "VM pred", "VN pred", "sweep us", "scale",
                    "VM now", "VN now", "E kJ");
        const auto& ch = sim.reactiveCharges();
        for (size_t c = 0; c < ch.size(); ++c) {
            float vf = 0, vr = 0;
            sim.chargePlateVelocity((int)c, vf, vr);
            char init[32] = "-";
            if (ch[c].initiated) std::snprintf(init, sizeof init, "%.2f", ch[c].tInit * 1e6);
            std::printf("  %-3zu %-34.34s %8s %9.2f %9.2f %8.3f %8.3f %8.3f %8.0f %8.0f %8.1f %6.3f %8.0f %8.0f %8.1f\n", c,
                        sim.partName(ch[c].part).c_str(), init, ch[c].peakPressure * 1e-9, ch[c].peakFluence * 1e-6,
                        ch[c].massC, ch[c].massM, ch[c].massN, ch[c].vM, ch[c].vN, ch[c].sweepTime * 1e6, ch[c].scale, vf,
                        vr, ch[c].released * 1e-3);
        }
    }
    if (!baseCols.empty())
        std::printf("\nBase armour residual penetration: %.1f mm%s\n", basePenetration() * 1e3,
                    basePerforated ? " (PERFORATED)" : "");
    if (std::getenv("ARMOR_PART_ENERGY")) { // diagnostics: kinetic + heat energy and top speed per part
        const ParticleStore& ps = sim.store();
        std::vector<double> ke(sim.partCount(), 0.0), mass(sim.partCount(), 0.0);
        std::vector<float> vmax(sim.partCount(), 0.f);
        for (size_t i = 0; i < ps.size(); ++i) {
            if ((ps.flags[i] & PF_DEAD) || ps.part[i] >= sim.partCount()) continue;
            const float v2 = length2(ps.vel[i]);
            ke[ps.part[i]] += 0.5 * ps.mass[i] * v2;
            mass[ps.part[i]] += ps.mass[i];
            vmax[ps.part[i]] = std::max(vmax[ps.part[i]], std::sqrt(v2));
        }
        std::printf("\nPer part: KE (kJ), mass (kg), max speed (m/s)\n");
        for (size_t p = 0; p < sim.partCount(); ++p)
            if (mass[p] > 0) std::printf("  %-50.50s %9.2f %8.3f %8.0f\n", sim.partName(p).c_str(), ke[p] * 1e-3, mass[p], vmax[p]);
    }
    std::printf("\nFinal: t=%.1f us, depth=%.1f mm, residual v=%.0f m/s, projectile mass %.0f%%, maxT %.0f K, "
                "molten %zu, perforated=%d, BAD=%zu, wall %.1f s (%.2f ms/step)\n",
                s.time * 1e6, s.penetration * 1e3, s.projectileVelocity, s.projectileMassFraction * 100.0, s.maxTemp,
                s.molten, s.perforated, s.behindArmorDebris, wall, wall * 1e3 / std::max<uint64_t>(1, s.steps));
    return 0;
}
