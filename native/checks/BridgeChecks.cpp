// The native bridge between a deck of the model library and the solver (native/ModelFromDeck.cpp, built with
// OOS_WITH_MODEL): modelFromDeck (a static, and a static aeroelastic analysis with its divergence), automaticUnitsOf,
// DeckOptions::formulationGeometry and prepareOptimization, with
// what a C++ program gives them of the condensed path (a cache in a folder, the table of the units, the condensation
// of a design), each on a small deck made in memory; and the forces of constraint of a model with dependent degrees
// of freedom, whose stiffness is reduced in place. The other checks need no reader; these need the model library,
// so they are a program of their own (oos_bridge_checks). The expected values are closed forms (a rod) or the full
// path of the same model.

#include "CheckRunner.hpp"
#include "oor/api/CardEdits.hpp"
#include "oor/api/ControlEdits.hpp"
#include "oos/api/Analyses.hpp"
#include "oos/api/ModelFromDeck.hpp"
#include "oos/api/RunEstimate.hpp"
#include "oos/base/errors/SolverError.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <exception>
#include <filesystem>
#include <functional>
#include <map>
#include <memory>
#include <numbers>
#include <numeric>
#include <set>
#include <span>
#include <string>
#include <system_error>
#include <vector>

namespace
{

using oos::checks::CheckRunner;
using Deck = std::shared_ptr<oor::api::Deck>;
using Field = oor::model::FieldValue;
using Cards = std::vector<oor::api::CardInput>;

Field integer(std::int64_t value)
{
    return {Field::Kind::Integer, value, 0.0, {}};
}

Field real(double value)
{
    return {Field::Kind::Real, 0, value, {}};
}

Field text(std::string value)
{
    return {Field::Kind::Text, 0, 0.0, std::move(value)};
}

// The rod of the guides (docs/getting-started.md): length 3, area 2, Young's modulus 1000, a force of 10 at its free
// end. Its axial displacement is FL/(EA) = 0.015, and its derivative with the area is -FL/(EA^2) = -0.0075.
constexpr double ROD_DISPLACEMENT = 0.015;
constexpr double ROD_DISPLACEMENT_RATE = -0.0075;
constexpr std::int32_t ROD_FREE_NODE = 2;
constexpr std::int32_t ROD_RESPONSE = 10;
// An aggregate of the tip displacement read twice (a second response of the same definition): the smooth maximum
// of two equal values u is u + s ln(2) / rho, and its derivative that of u.
constexpr std::int32_t ROD_SECOND_RESPONSE = 11;
constexpr std::int32_t ROD_AGGREGATE = 20;
constexpr double AGGREGATE_PARAMETER = 5.0;
constexpr double AGGREGATE_SCALE = 0.03;

// The bound of an automatic unit of the plate: small enough to cut 12 x 12 shells into several units.
constexpr std::uint64_t PLATE_UNIT_BYTES = 300'000;
constexpr int PLATE_DIVISIONS = 12;
// The condensed path gives the full path to round-off: a relative difference of the displacements.
constexpr double CONDENSED_TOLERANCE = 1.0e-9;

// Three plates of 3 x 3 shells side by side, their facing edges joined by springs: three components. The thickness of
// the middle one is the design variable, and the deflection of a corner of the last one the response.
constexpr int PLATE_COUNT = 3;
constexpr int PLATE_CELLS = 3;
constexpr std::int64_t DESIGNED_PLATE = 2; // the ID of its component, and of its property
constexpr std::int32_t DEFLECTION_RESPONSE = 10;
constexpr double SPRING_STIFFNESS = 1000.0;
// The design point of the comparison, as a factor of the initial thickness: away from the point the deck is read at.
constexpr double DESIGN_FACTOR = 1.3;
// The condensed path of a design against its full path: a relative difference of the response and of its gradient.
constexpr double DESIGN_TOLERANCE = 1.0e-8;
// The bound of an automatic unit of the three plates: small enough to cut their 27 shells into several units.
constexpr std::uint64_t JOINED_PLATES_UNIT_BYTES = 40'000;

// The doubly sinusoidal patch: a surface the reading of the mesh does not have exactly, so that the normals of two
// shells disagree along its edges unless the normals of the surface are given.
constexpr int WAVE_CELLS = 4;
constexpr double WAVE_HEIGHT = 0.3;
// The least relative change of the displacements that says the normals given reached the shells.
constexpr double NORMALS_LEAST_CHANGE = 1.0e-3;

// The plate held by a rigid star: 8 x 8 shells, the star on the 3 x 3 grid points of its middle, its reference point
// above them. Statics gives the reaction at the reference point to round-off of the largest force of constraint.
constexpr int STAR_PLATE_DIVISIONS = 8;
constexpr std::int32_t STAR_REFERENCE_NODE = 9001;
constexpr double STAR_REFERENCE_HEIGHT = 0.05;
constexpr double STAR_REACTION_TOLERANCE = 1.0e-9;

// The rigid wing on a pitch spring of the divergence cases (wasm/test/cases/divergence.mjs): chord 1, span 2, its
// pivot at mid-chord on a spring of 1000, 4 x 4 boxes. Its divergence dynamic pressure is the spring over the pitching
// moment of the angle of attack about the pivot a unit dynamic pressure, S·(c·CMY + x_pivot·CZ).
constexpr double WING_CHORD = 1.0;
constexpr double WING_SPAN = 2.0;
constexpr double WING_PIVOT = 0.5;
constexpr double WING_SPRING = 1000.0;
constexpr double WING_TRIM_MACH = 0.3;
constexpr double DIVERGENCE_TOLERANCE = 1.0e-9;

// The design of a deck without a subcase: the tip displacement of the rod is the objective and may not pass this
// bound, both selected in the Case Control, whose global section is then the one subcase (solved as subcase 1).
constexpr std::int32_t ROD_CONSTRAINT_SET = 30;
constexpr double ROD_DISPLACEMENT_BOUND = 0.02;

// Two rods side by side, each with a unit mass at its free end and nothing else that weighs: two modes, one per rod,
// of eigenvalue E A / L. The area of the first rod is designed from 2 (its mode under the mode of the second rod, of
// area 4) to 6 (above it): the mode of the first rod is the first mode at the initial design and the second at the
// other, where its eigenvalue is 1000 x 6 / 3.
constexpr std::int32_t FIRST_MODE_RESPONSE = 40;
constexpr double TRACKED_AREA = 6.0;
constexpr double TRACKED_EIGENVALUE = 2000.0;
constexpr double OTHER_ROD_EIGENVALUE = 1000.0 * 4.0 / 3.0;

// A square plate of 100 by 100 and of thickness 2 cut along a diagonal into two ShellTria3Drilling, held along x on
// its left side and pulled by 100 along x on its right one: a uniform stress of 100 / (100 · 2) along x, which the
// centre and every corner of both triangles give.
constexpr double TRIANGLE_PULL_STRESS = 0.5;
constexpr double TRIANGLE_STRESS_TOLERANCE = 1.0e-9;

// A card without a comment, in the form its fields select.
oor::api::CardInput card(std::string type, std::vector<Field> fields)
{
    return {std::move(type), std::move(fields), {}, {}};
}

// A deck of linear statics with one subcase: the constraints of set 1, the loads of set 2, every displacement.
Deck staticsDeck(const Cards& cards)
{
    Deck deck = oor::api::Deck::createModel();
    oor::api::setSolution(*deck, "LinearStatics");
    const std::vector<oor::api::ControlRecord> controls = {{"SinglePointConstrSelection", {"1"}, {}},
                                                           {"DisplacementOutput", {"All"}, {}},
                                                           {"SubcaseStart", {"1"}, {}},
                                                           {"StaticLoadSelection", {"2"}, {}}};
    oor::api::setCaseControl(*deck, controls);
    oor::api::insertCards(*deck, cards);
    deck->applyDefaults();
    return deck;
}

// The deck of the wing: a trim at Mach 0.3 and a divergence analysis at three Mach numbers, in one subcase.
Deck pivotedWingDeck()
{
    Deck deck = oor::api::Deck::createModel();
    oor::api::setSolution(*deck, "144");
    const std::vector<oor::api::ControlRecord> controls = {{"SinglePointConstrSelection", {"1"}, {}},
                                                           {"SubcaseStart", {"1"}, {}},
                                                           {"TrimSelection", {"5"}, {}},
                                                           {"DivergenceSelection", {"7"}, {}}};
    oor::api::setCaseControl(*deck, controls);
    const auto corner = [](int id, double x, double y)
    { return oor::api::CardInput{"Node", {integer(id), {}, real(x), real(y), real(0)}, {}, {}}; };
    const Cards cards = {
        corner(1, 0, 0),
        corner(2, WING_CHORD, 0),
        corner(3, WING_CHORD, WING_SPAN),
        corner(4, 0, WING_SPAN),
        corner(10, WING_PIVOT, 0.5 * WING_SPAN),
        {"RigidBodyStar",
         {integer(90), integer(10), integer(123456), integer(1), integer(2), integer(3), integer(4)},
         {},
         {}},
        {"SinglePointConstrList", {integer(1), integer(12346), integer(10)}, {}, {}},
        {"SpringDofInline", {integer(20), real(WING_SPRING), integer(10), integer(5)}, {}, {}},
        {"AeroStaticParams", {{}, {}, real(WING_CHORD), real(WING_SPAN), real(WING_CHORD * WING_SPAN)}, {}, {}},
        {"AeroLiftingPanelProp", {integer(10)}, {}, {}},
        {"AeroLiftingPanel",
         {integer(100),
          integer(10),
          {},
          integer(4),
          integer(4),
          {},
          {},
          integer(1),
          real(0),
          real(0),
          real(0),
          real(WING_CHORD),
          real(0),
          real(WING_SPAN),
          real(0),
          real(WING_CHORD)},
         {},
         {}},
        {"IdList", {integer(50), integer(1), integer(2), integer(3), integer(4)}, {}, {}},
        {"AeroSurfaceSpline", {integer(60), integer(100), integer(100), integer(115), integer(50)}, {}, {}},
        {"AeroRigidTrimVariable", {integer(70), text("AngleOfAttack")}, {}, {}},
        {"AeroTrim", {integer(5), real(WING_TRIM_MACH), real(100), text("AngleOfAttack"), real(0.05)}, {}, {}},
        {"AeroDivergence", {integer(7), integer(2), real(0), real(WING_TRIM_MACH), real(0.6)}, {}, {}}};
    oor::api::insertCards(*deck, cards);
    deck->applyDefaults();
    return deck;
}

Cards rodCards()
{
    return {{"Node", {integer(1), {}, real(0), real(0), real(0)}, {}, {}},
            {"Node", {integer(2), {}, real(3), real(0), real(0)}, {}, {}},
            {"Rod2", {integer(1), integer(1), integer(1), integer(2)}, {}, {}},
            {"RodProp", {integer(1), integer(1), real(2)}, {}, {}},
            {"IsoMat", {integer(1), real(1000), {}, real(0.3), real(1)}, {}, {}},
            {"SinglePointConstrList", {integer(1), integer(123456), integer(1)}, {}, {}},
            {"SinglePointConstrList", {integer(1), integer(23456), integer(2)}, {}, {}},
            {"PointForceLoad", {integer(2), integer(2), integer(0), real(10), real(1), real(0), real(0)}, {}, {}}};
}

// The area of the rod as a design variable, and its tip displacement as a response.
Cards rodDesignCards()
{
    return {{"DesignVar", {integer(1), text("AREA"), real(2), real(0.5), real(5)}, {}, {}},
            {"DesignPropRelationLinear",
             {integer(1), text("RodProp"), integer(1), text("area"), {}, {}, {}, integer(1), real(1)},
             {},
             {}},
            {"DesignRespStructural",
             {integer(ROD_RESPONSE), text("TIP"), text("Displacement"), {}, {}, integer(1), {}, integer(ROD_FREE_NODE)},
             {},
             {}}};
}

// The two rods of the mode tracking check, with the area of the first as the design variable and the eigenvalue of
// the first mode as the response.
Cards twoRodsCards()
{
    return {{"Node", {integer(1), {}, real(0), real(0), real(0)}, {}, {}},
            {"Node", {integer(2), {}, real(3), real(0), real(0)}, {}, {}},
            {"Node", {integer(3), {}, real(0), real(1), real(0)}, {}, {}},
            {"Node", {integer(4), {}, real(3), real(1), real(0)}, {}, {}},
            {"Rod2", {integer(1), integer(1), integer(1), integer(2)}, {}, {}},
            {"Rod2", {integer(2), integer(2), integer(3), integer(4)}, {}, {}},
            {"RodProp", {integer(1), integer(1), real(2)}, {}, {}},
            {"RodProp", {integer(2), integer(1), real(4)}, {}, {}},
            {"IsoMat", {integer(1), real(1000), {}, real(0.3), real(0)}, {}, {}},
            {"PointMassInertia", {integer(11), integer(2), {}, real(1)}, {}, {}},
            {"PointMassInertia", {integer(12), integer(4), {}, real(1)}, {}, {}},
            {"SinglePointConstrList", {integer(1), integer(123456), integer(1), integer(3)}, {}, {}},
            {"SinglePointConstrList", {integer(1), integer(23456), integer(2), integer(4)}, {}, {}},
            {"LanczosEigenMethod", {integer(10), {}, {}, integer(2)}, {}, {}},
            {"DesignVar", {integer(1), text("AREA"), real(2), real(0.5), real(10)}, {}, {}},
            {"DesignPropRelationLinear",
             {integer(1), text("RodProp"), integer(1), text("area"), {}, {}, {}, integer(1), real(1)},
             {},
             {}},
            {"DesignRespStructural",
             {integer(FIRST_MODE_RESPONSE), text("L1"), text("Eigenvalue"), {}, {}, integer(1)},
             {},
             {}}};
}

// A deck of normal modes with one subcase: the constraints of set 1, the eigenvalue method 10.
Deck modesDeck(const Cards& cards)
{
    Deck deck = oor::api::Deck::createModel();
    oor::api::setSolution(*deck, "NormalModes");
    const std::vector<oor::api::ControlRecord> controls = {
        {"SinglePointConstrSelection", {"1"}, {}}, {"EigenMethodSelection", {"10"}, {}}, {"SubcaseStart", {"1"}, {}}};
    oor::api::setCaseControl(*deck, controls);
    oor::api::insertCards(*deck, cards);
    deck->applyDefaults();
    return deck;
}

// The value of the response of the first mode of the two rods at the area `area`, with the shapes the responses of
// `before` followed as references, and the mode the response took (0 when it follows none).
struct FollowedValue
{
    double value = 0.0;
    std::int32_t mode = 0;
};

FollowedValue firstModeResponseAt(oos::api::OptimizationProblem& problem, double area,
                                  const oos::design::DesignEvaluation* before)
{
    oos::design::ModeReferences references;
    if (before != nullptr)
        for (const oos::design::TrackedMode& tracked : before->trackedModes)
            references[{tracked.responseId, tracked.subcase}] = tracked.shape;
    const auto point = problem.evaluate({area}, references);
    FollowedValue found;
    found.value = point->evaluation().responses.at(0).values.at(0);
    if (!point->evaluation().trackedModes.empty())
        found.mode = point->evaluation().trackedModes.front().mode;
    return found;
}

// A square plate of divisions x divisions ShellQuad4 in one component, clamped along one side and loaded along the
// opposite one in its plane and across it.
Cards plateCards(int divisions)
{
    const auto node = [&](int i, int j) { return integer(i * (divisions + 1) + j + 1); };
    Cards cards = {{"ShellProp", {integer(1), integer(1), real(0.01), integer(1), {}, integer(1)}, {}, {}},
                   {"IsoMat", {integer(1), real(7.0e10), {}, real(0.3), real(2700)}, {}, {}}};
    for (int i = 0; i <= divisions; ++i)
        for (int j = 0; j <= divisions; ++j)
            cards.push_back({"Node",
                             {node(i, j), {}, real(double(i) / divisions), real(double(j) / divisions), real(0)},
                             {},
                             {}});
    for (int i = 0; i < divisions; ++i)
        for (int j = 0; j < divisions; ++j)
            cards.push_back({"ShellQuad4",
                             {integer(i * divisions + j + 1), integer(1), node(i, j), node(i + 1, j),
                              node(i + 1, j + 1), node(i, j + 1)},
                             {},
                             {}});
    for (int j = 0; j <= divisions; ++j)
    {
        cards.push_back({"SinglePointConstrList", {integer(1), integer(123456), node(0, j)}, {}, {}});
        cards.push_back({"PointForceLoad",
                         {integer(2), node(divisions, j), {}, real(1), real(0), real(0.3), real(1)},
                         {},
                         {}});
    }
    return cards;
}

// A force and its moment about a point.
struct Wrench
{
    std::array<double, 3> force{};
    std::array<double, 3> moment{};

    // Adds the force `f` applied at `r` from the point, and the moment `m` given with it.
    void add(const std::array<double, 3>& r, const std::array<double, 3>& f, const std::array<double, 3>& m = {})
    {
        for (std::size_t c = 0; c < 3; ++c)
            force[c] += f[c];
        moment[0] += m[0] + r[1] * f[2] - r[2] * f[1];
        moment[1] += m[1] + r[2] * f[0] - r[0] * f[2];
        moment[2] += m[2] + r[0] * f[1] - r[1] * f[0];
    }
};

// A free square plate of divisions x divisions ShellQuad4 on the unit square, held by a rigid star alone: its
// reference point above the middle of the plate is clamped, and the nine grid points around the middle follow it.
// A different force at each corner, so that the reaction has its six components. `applied`: the wrench of the
// forces about the reference point.
Cards starPlateCards(int divisions, Wrench& applied)
{
    const auto id = [&](int i, int j) { return i * (divisions + 1) + j + 1; };
    Cards cards = {card("ShellProp", {integer(1), integer(1), real(0.01), integer(1), {}, integer(1)}),
                   card("IsoMat", {integer(1), real(7.0e10), {}, real(0.3), real(2700)})};
    for (int i = 0; i <= divisions; ++i)
        for (int j = 0; j <= divisions; ++j)
            cards.push_back(card(
                "Node", {integer(id(i, j)), {}, real(double(i) / divisions), real(double(j) / divisions), real(0)}));
    for (int i = 0; i < divisions; ++i)
        for (int j = 0; j < divisions; ++j)
            cards.push_back(card("ShellQuad4", {integer(i * divisions + j + 1), integer(1), integer(id(i, j)),
                                                integer(id(i + 1, j)), integer(id(i + 1, j + 1)),
                                                integer(id(i, j + 1))}));
    const int middle = divisions / 2;
    const std::array<double, 3> reference{double(middle) / divisions, double(middle) / divisions,
                                          STAR_REFERENCE_HEIGHT};
    cards.push_back(card("Node", {integer(STAR_REFERENCE_NODE), {}, real(reference[0]), real(reference[1]),
                                  real(reference[2])}));
    std::vector<Field> star = {integer(divisions * divisions + 1), integer(STAR_REFERENCE_NODE), integer(123456)};
    for (int i = middle - 1; i <= middle + 1; ++i)
        for (int j = middle - 1; j <= middle + 1; ++j)
            star.push_back(integer(id(i, j)));
    cards.push_back(card("RigidBodyStar", std::move(star)));
    cards.push_back(card("SinglePointConstrList", {integer(1), integer(123456), integer(STAR_REFERENCE_NODE)}));
    const std::array<std::array<int, 2>, 4> corners{{{0, 0}, {divisions, 0}, {divisions, divisions}, {0, divisions}}};
    const std::array<std::array<double, 3>, 4> forces{{{1, 0.5, 2}, {-0.3, 1, -1}, {0.7, -0.2, 3}, {0.1, 0.4, -0.5}}};
    for (std::size_t corner = 0; corner < corners.size(); ++corner)
    {
        const std::array<double, 3>& force = forces[corner];
        cards.push_back(card("PointForceLoad", {integer(2), integer(id(corners[corner][0], corners[corner][1])), {},
                                                real(1), real(force[0]), real(force[1]), real(force[2])}));
        applied.add({double(corners[corner][0]) / divisions - reference[0],
                     double(corners[corner][1]) / divisions - reference[1], -reference[2]},
                    force);
    }
    return cards;
}

// The grid point (i, j) of plate `plate` (from 0) of the three plates.
std::int32_t plateNode(int plate, int i, int j)
{
    return plate * 1000 + i * (PLATE_CELLS + 1) + j + 1;
}

// The three plates: plate p has the property p + 1 and its elements make the component p + 1; the first is clamped
// along its free side, the last loaded across its plane along its free side. The springs join the five components
// 1 to 5 of each pair of facing grid points (the drilling rotation of a flat plate carries nothing).
Cards joinedPlatesCards()
{
    Cards cards = {card("IsoMat", {integer(1), real(1000), {}, real(0.3), real(1)}),
                   card("Parameter", {text("AutoSingularityConstr"), text("Yes")})};
    std::int64_t spring = 5000;
    for (int plate = 0; plate < PLATE_COUNT; ++plate)
    {
        cards.push_back(card("ShellProp", {integer(plate + 1), integer(1), real(0.1), integer(1), {}, integer(1)}));
        for (int i = 0; i <= PLATE_CELLS; ++i)
            for (int j = 0; j <= PLATE_CELLS; ++j)
                cards.push_back(card("Node", {integer(plateNode(plate, i, j)), {},
                                              real(plate + double(i) / PLATE_CELLS), real(double(j) / PLATE_CELLS),
                                              real(0)}));
        for (int i = 0; i < PLATE_CELLS; ++i)
            for (int j = 0; j < PLATE_CELLS; ++j)
                cards.push_back(card("ShellQuad4",
                                     {integer(plate * PLATE_CELLS * PLATE_CELLS + i * PLATE_CELLS + j + 1),
                                      integer(plate + 1), integer(plateNode(plate, i, j)),
                                      integer(plateNode(plate, i + 1, j)), integer(plateNode(plate, i + 1, j + 1)),
                                      integer(plateNode(plate, i, j + 1))}));
        if (plate + 1 < PLATE_COUNT)
            for (int j = 0; j <= PLATE_CELLS; ++j)
                for (int component = 1; component <= 5; ++component)
                    cards.push_back(card("SpringDofInline",
                                         {integer(spring++), real(SPRING_STIFFNESS),
                                          integer(plateNode(plate, PLATE_CELLS, j)), integer(component),
                                          integer(plateNode(plate + 1, 0, j)), integer(component)}));
    }
    for (int j = 0; j <= PLATE_CELLS; ++j)
    {
        cards.push_back(card("SinglePointConstrList", {integer(1), integer(123456), integer(plateNode(0, 0, j))}));
        cards.push_back(card("PointForceLoad", {integer(2), integer(plateNode(PLATE_COUNT - 1, PLATE_CELLS, j)), {},
                                                real(1), real(0), real(0), real(1)}));
    }
    return cards;
}

// The thickness of the middle plate as a design variable, and the deflection of a corner of the last plate.
Cards joinedPlatesDesignCards()
{
    return {card("DesignVar", {integer(1), text("THICK"), real(0.1), real(0.02), real(1)}),
            card("DesignPropRelationLinear", {integer(1),
                                              text("ShellProp"),
                                              integer(DESIGNED_PLATE),
                                              text("thickness"),
                                              {},
                                              {},
                                              {},
                                              integer(1),
                                              real(1)}),
            card("DesignRespStructural", {integer(DEFLECTION_RESPONSE),
                                          text("TIP"),
                                          text("Displacement"),
                                          {},
                                          {},
                                          integer(3),
                                          {},
                                          integer(plateNode(PLATE_COUNT - 1, PLATE_CELLS, 0))})};
}

// The patch z = h sin(x) sin(y) over a quarter period each way, clamped on its outline under a pressure, with the
// normal of the surface at each grid point: the gradient of z - h sin(x) sin(y), as (grid point, element 0) pairs and
// three components per normal (ModelInput::FormulationGeometryLists).
struct WavePatch
{
    Cards cards;
    std::vector<std::int32_t> normalGrids;
    std::vector<double> normalDirections;
};

WavePatch wavePatch(int cells, double height)
{
    const auto id = [&](int i, int j) { return 1 + j * (cells + 1) + i; };
    WavePatch patch;
    patch.cards = {{"ShellProp", {integer(1), integer(1), real(0.01), integer(1), {}, integer(1)}, {}, {}},
                   {"IsoMat", {integer(1), real(7.0e10), {}, real(0.3), real(2700)}, {}, {}}};
    for (int j = 0; j <= cells; ++j)
        for (int i = 0; i <= cells; ++i)
        {
            const double x = 0.5 * std::numbers::pi * i / cells;
            const double y = 0.5 * std::numbers::pi * j / cells;
            patch.cards.push_back(
                {"Node", {integer(id(i, j)), {}, real(x), real(y), real(height * std::sin(x) * std::sin(y))}, {}, {}});
            patch.normalGrids.insert(patch.normalGrids.end(), {id(i, j), 0});
            patch.normalDirections.insert(patch.normalDirections.end(),
                                          {-height * std::cos(x) * std::sin(y), -height * std::sin(x) * std::cos(y),
                                           1.0});
            if (i == 0 || i == cells || j == 0 || j == cells)
                patch.cards.push_back(
                    {"SinglePointConstrList", {integer(1), integer(123456), integer(id(i, j))}, {}, {}});
        }
    for (int j = 0; j < cells; ++j)
        for (int i = 0; i < cells; ++i)
            patch.cards.push_back({"ShellQuad4",
                                   {integer(1 + j * cells + i), integer(1), integer(id(i, j)), integer(id(i + 1, j)),
                                    integer(id(i + 1, j + 1)), integer(id(i, j + 1))},
                                   {},
                                   {}});
    patch.cards.push_back(
        {"ShellPressureLoad", {integer(2), real(1.0e5), integer(1), text("Through"), integer(cells * cells)}, {}, {}});
    return patch;
}

// The rows of the nodal tables of `kind` of a run by grid point: their six components.
std::map<std::int32_t, std::vector<double>> nodalRowsOf(const oos::api::AnalysisOutput& run, const std::string& kind)
{
    std::map<std::int32_t, std::vector<double>> rows;
    for (const auto& table : run.tables.nodalTables)
        if (table.kind == kind)
            for (std::size_t row = 0; row < table.rowCount(); ++row)
                rows[table.ids[row]].assign(table.values.data() + 6 * row, table.values.data() + 6 * row + 6);
    return rows;
}

// The displacements of a run by grid point: its six components.
std::map<std::int32_t, std::vector<double>> displacementsOf(const oos::api::AnalysisOutput& run)
{
    return nodalRowsOf(run, "displacements");
}

// The largest difference between two sets of displacements over the largest displacement of the first; infinite when
// they are not on the same grid points.
double relativeDifference(const std::map<std::int32_t, std::vector<double>>& reference,
                          const std::map<std::int32_t, std::vector<double>>& other)
{
    if (reference.empty() || reference.size() != other.size())
        return INFINITY;
    double largest = 0.0;
    double difference = 0.0;
    for (const auto& [grid, values] : reference)
    {
        const auto found = other.find(grid);
        if (found == other.end())
            return INFINITY;
        for (std::size_t c = 0; c < values.size(); ++c)
        {
            largest = std::max(largest, std::fabs(values[c]));
            difference = std::max(difference, std::fabs(values[c] - found->second[c]));
        }
    }
    return largest > 0.0 ? difference / largest : INFINITY;
}

// How many diagnostics of a run have a code that begins with `prefix`.
std::size_t countOf(const oos::api::AnalysisOutput& run, const std::string& prefix)
{
    return static_cast<std::size_t>(
        std::count_if(run.diagnostics.begin(), run.diagnostics.end(),
                      [&](const oos::base::Diagnostic& diagnostic) { return diagnostic.code.starts_with(prefix); }));
}

// The plate cut into automatic units: its deck, its snapshot read with the component tables, and the units.
struct CutPlate
{
    Deck deck;
    std::shared_ptr<const oos::input::ModelSnapshot> model;
    std::shared_ptr<const oos::api::ModelUnits> units;
};

CutPlate cutPlate()
{
    CutPlate plate;
    plate.deck = staticsDeck(plateCards(PLATE_DIVISIONS));
    oos::api::DeckOptions options;
    options.condensation = true;
    plate.model = oos::api::modelFromDeck(plate.deck, options);
    oos::api::AutomaticUnitSettings bound;
    bound.maxUnitBytes = PLATE_UNIT_BYTES;
    plate.units = oos::api::automaticUnitsOf(plate.deck, *plate.model, bound);
    return plate;
}

// A folder of the temporary one that no other run of the checks uses, removed when the object goes.
class ScratchFolder
{
public:
    explicit ScratchFolder(const std::string& name)
        : m_path(std::filesystem::temp_directory_path() /
                 (name + "-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count())))
    {
        std::filesystem::remove_all(m_path);
    }
    ScratchFolder(const ScratchFolder&) = delete;
    ScratchFolder& operator=(const ScratchFolder&) = delete;
    ~ScratchFolder()
    {
        std::error_code ignored; // a folder that cannot be removed does not fail the checks
        std::filesystem::remove_all(m_path, ignored);
    }
    [[nodiscard]] const std::filesystem::path& path() const noexcept { return m_path; }

private:
    std::filesystem::path m_path;
};

// The value of the deflection response at a design point, and its derivative with the thickness.
struct DesignValues
{
    double response = 0.0;
    double gradient = 0.0;
};

DesignValues designValuesOf(oos::api::OptimizationProblem& problem)
{
    std::vector<double> x = problem.problem().initialValues();
    for (double& value : x)
        value *= DESIGN_FACTOR;
    const auto point = problem.evaluate(x);
    oos::design::GradientOptions wanted;
    wanted.responseIds = {DEFLECTION_RESPONSE};
    return {point->evaluation().responses.at(0).values.at(0), point->gradients(wanted).responses.at(0).values.at(0)};
}

// Records a failure when the values of a design on the condensed path are not those of its full path.
void expectDesignValues(CheckRunner& runner, const DesignValues& found, const DesignValues& expected,
                        const std::string& what)
{
    runner.expect(std::fabs(found.response - expected.response) <= DESIGN_TOLERANCE * std::fabs(expected.response),
                  what + ", the response: " + std::to_string(found.response) + " against " +
                      std::to_string(expected.response));
    runner.expect(std::fabs(found.gradient - expected.gradient) <= DESIGN_TOLERANCE * std::fabs(expected.gradient),
                  what + ", its gradient: " + std::to_string(found.gradient) + " against " +
                      std::to_string(expected.gradient));
}

// Runs a check and reports what it throws as a failure, so that the checks after it still run.
void reporting(CheckRunner& runner, const std::function<void()>& check)
{
    try
    {
        check();
    }
    catch (const std::exception& error)
    {
        runner.expect(false, std::string("threw: ") + error.what());
    }
}

} // namespace

CHECK_CASE("bridge: modelFromDeck gives the statics of a rod made in memory")
{
    reporting(runner,
              [&]
              {
                  const Deck deck = staticsDeck(rodCards());
                  runner.expect(deck->checkReferences().empty(), "the references of the rod's deck");
                  const auto model = oos::api::modelFromDeck(deck);
                  const auto run = oos::api::runAnalysis(*model, oos::api::Analysis::Statics, {});
                  const auto moved = displacementsOf(run);
                  runner.expect(moved.size() == 2, "the displacements of both grid points");
                  runner.expect(!run.condensation.has_value(), "no condensation summary on the full path");
                  if (moved.contains(ROD_FREE_NODE))
                      runner.expectNear(moved.at(ROD_FREE_NODE)[0], ROD_DISPLACEMENT, 1.0e-12, "FL/(EA)");
              });
}

CHECK_CASE("bridge: modelFromDeck reads the parameters of the ModelParams cards")
{
    reporting(runner,
              [&]
              {
                  const auto word = [](const char* text) { return Field{Field::Kind::Text, 0, 0., text}; };
                  Cards cards = rodCards();
                  const auto definitionOf = [&]
                  { return oos::api::modelFromDeck(staticsDeck(cards))->offsetDefinition(); };
                  runner.expect(definitionOf() == oos::input::OffsetDefinition::ElementOffsets, "the default");
                  // Two parameters on one card, then a card that gives the second one again: the last counts.
                  cards.push_back(card("ModelParams", {word("ShearPanelFormulation"), word("HarderShearPanel"),
                                                       word("OffsetDefinition"), word("LoadRecoveryOffsets")}));
                  runner.expect(definitionOf() == oos::input::OffsetDefinition::LargeRotationOffsets,
                                "the second parameter of a card");
                  cards.push_back(card("ModelParams", {word("OffsetDefinition"), word("ElemOffsetZ")}));
                  runner.expect(definitionOf() == oos::input::OffsetDefinition::ElementZ, "the last card");
                  runner.expect(oos::api::modelFromDeck(staticsDeck(cards))->modelParameterNames().size() == 3,
                                "the names of the three parameters");
              });
}

CHECK_CASE("bridge: a divergence analysis read from a deck gives the divergence pressure of a wing on a spring")
{
    reporting(runner,
              [&]
              {
                  const Deck deck = pivotedWingDeck();
                  const auto model = oos::api::modelFromDeck(deck);
                  const auto run = oos::api::runAnalysis(*model, oos::api::Analysis::Aeroelastic, {});
                  runner.expect(run.aeroelastic != nullptr && run.aeroelastic->divergence.size() == 1 &&
                                    run.aeroelastic->subcases.size() == 1,
                                "one trim and one divergence analysis");
                  if (!run.aeroelastic || run.aeroelastic->divergence.empty() || run.aeroelastic->subcases.empty())
                      return;
                  const auto& machs = run.aeroelastic->divergence.front().machs;
                  runner.expect(machs.size() == 3, "one result at each Mach number of the card");
                  for (const auto& atMach : machs)
                      runner.expect(atMach.isComplete && atMach.dynamicPressures.size() == 1,
                                    "one divergence root of the one degree of freedom");
                  if (machs.size() != 3 || machs[1].dynamicPressures.size() != 1)
                      return;
                  // The closed form at the Mach number of the trim, from its rigid derivatives of the angle of attack.
                  const auto& derivatives = run.aeroelastic->subcases.front().derivatives;
                  const auto alpha = std::find_if(derivatives.begin(), derivatives.end(),
                                                  [](const auto& row) { return row.label == "AngleOfAttack"; });
                  runner.expect(alpha != derivatives.end(), "the derivatives of the angle of attack");
                  if (alpha == derivatives.end())
                      return;
                  const double momentArm = WING_CHORD * alpha->rigidSplined[4] + WING_PIVOT * alpha->rigidSplined[2];
                  const double momentSlope = WING_CHORD * WING_SPAN * momentArm;
                  const double expected = WING_SPRING / momentSlope;
                  runner.expectNear(machs[1].dynamicPressures[0] / expected, 1.0, DIVERGENCE_TOLERANCE,
                                    "q_D = k / (S (c CMY + x CZ))");
                  // The lift slope rises with the Mach number: the wing diverges sooner.
                  runner.expect(machs[0].dynamicPressures[0] > machs[1].dynamicPressures[0] &&
                                    machs[1].dynamicPressures[0] > machs[2].dynamicPressures[0],
                                "the divergence pressure falls as the Mach number rises");
              });
}

// The stiffness of a model with dependent degrees of freedom is reduced in place (assembly::MsetElimination), and
// the forces of constraint read the stiffness of before through the blocks saved (linalg::OriginalMatrix). The
// reference point of the star has no element: its rows of the assembled stiffness are zero and those of the reduced
// one hold the whole plate, so a force of constraint read in the reduced matrix would not be the reaction.
CHECK_CASE("bridge: the reaction of a plate held by a rigid star balances its loads")
{
    reporting(runner,
              [&]
              {
                  Wrench applied;
                  Deck deck = oor::api::Deck::createModel();
                  oor::api::setSolution(*deck, "LinearStatics");
                  const std::vector<oor::api::ControlRecord> controls = {
                      {"SinglePointConstrSelection", {"1"}, {}},   {"DisplacementOutput", {"All"}, {}},
                      {"SinglePointConstrForceOutput", {"All"}, {}}, {"MultiPointConstrForceOutput", {"All"}, {}},
                      {"SubcaseStart", {"1"}, {}},                 {"StaticLoadSelection", {"2"}, {}}};
                  oor::api::setCaseControl(*deck, controls);
                  oor::api::insertCards(*deck, starPlateCards(STAR_PLATE_DIVISIONS, applied));
                  deck->applyDefaults();
                  runner.expect(deck->checkReferences().empty(), "the references of the deck of the plate");
                  const auto model = oos::api::modelFromDeck(deck);
                  const auto run = oos::api::runAnalysis(*model, oos::api::Analysis::Statics, {});

                  const auto reactions = nodalRowsOf(run, "singlePointConstrForces");
                  runner.expect(reactions.contains(STAR_REFERENCE_NODE),
                                "the force of constraint of the reference point of the star");
                  double largest = 0.0;
                  for (const double value : applied.force)
                      largest = std::max(largest, std::fabs(value));
                  for (const double value : applied.moment)
                      largest = std::max(largest, std::fabs(value));
                  if (reactions.contains(STAR_REFERENCE_NODE))
                  {
                      const std::vector<double>& reaction = reactions.at(STAR_REFERENCE_NODE);
                      for (std::size_t c = 0; c < 3; ++c)
                      {
                          runner.expectNear(reaction[c], -applied.force[c], STAR_REACTION_TOLERANCE * largest,
                                            "the reaction force " + std::to_string(c + 1));
                          runner.expectNear(reaction[3 + c], -applied.moment[c], STAR_REACTION_TOLERANCE * largest,
                                            "the reaction moment " + std::to_string(c + 1));
                      }
                  }

                  // The forces of the star: on its nine grid points they carry the loads to the reference point, on
                  // which they are the opposite of the reaction; together they are no force and no moment.
                  const auto starForces = nodalRowsOf(run, "multiPointConstrForces");
                  const int middle = STAR_PLATE_DIVISIONS / 2;
                  if (starForces.contains(STAR_REFERENCE_NODE) && reactions.contains(STAR_REFERENCE_NODE))
                      for (std::size_t c = 0; c < 6; ++c)
                          runner.expectNear(starForces.at(STAR_REFERENCE_NODE)[c],
                                            -reactions.at(STAR_REFERENCE_NODE)[c], STAR_REACTION_TOLERANCE * largest,
                                            "the force of the star on its reference point, component " +
                                                std::to_string(c + 1));
                  Wrench sum;
                  for (const auto& [grid, row] : starForces)
                  {
                      std::array<double, 3> arm{0.0, 0.0, 0.0};
                      if (grid != STAR_REFERENCE_NODE)
                      {
                          const int i = (grid - 1) / (STAR_PLATE_DIVISIONS + 1);
                          const int j = (grid - 1) % (STAR_PLATE_DIVISIONS + 1);
                          arm = {double(i - middle) / STAR_PLATE_DIVISIONS, double(j - middle) / STAR_PLATE_DIVISIONS,
                                 -STAR_REFERENCE_HEIGHT};
                      }
                      sum.add(arm, {row[0], row[1], row[2]}, {row[3], row[4], row[5]});
                  }
                  for (std::size_t c = 0; c < 3; ++c)
                  {
                      runner.expectNear(sum.force[c], 0.0, STAR_REACTION_TOLERANCE * largest,
                                        "the forces of the star sum to none, component " + std::to_string(c + 1));
                      runner.expectNear(sum.moment[c], 0.0, STAR_REACTION_TOLERANCE * largest,
                                        "the moments of the star sum to none, component " + std::to_string(c + 1));
                  }
              });
}

CHECK_CASE("bridge: automaticUnitsOf cuts a plate into units that give the full path")
{
    reporting(runner,
              [&]
              {
                  const Deck deck = staticsDeck(plateCards(PLATE_DIVISIONS));
                  const auto reference =
                      displacementsOf(oos::api::runAnalysis(*oos::api::modelFromDeck(deck),
                                                            oos::api::Analysis::Statics, {}));

                  oos::api::DeckOptions options;
                  options.condensation = true;
                  const auto model = oos::api::modelFromDeck(deck, options);
                  oos::api::AutomaticUnitSettings bound;
                  bound.maxUnitBytes = PLATE_UNIT_BYTES;
                  const auto units = oos::api::automaticUnitsOf(deck, *model, bound);
                  const oos::api::AutomaticUnitSummary& found = units->summary();
                  runner.expect(found.unitCount > 1, "several units, found " + std::to_string(found.unitCount));
                  runner.expect(found.maxUnitBytes == PLATE_UNIT_BYTES && found.largestUnitBytes <= PLATE_UNIT_BYTES,
                                "every unit within the bound");
                  runner.expect(found.interfaceDofs > 0 && found.interfaceDofs < found.dofCount,
                                "an interface smaller than the model");

                  // Every unit condensed: the displacements of the full path, and a unit per group in the summary.
                  oos::api::AnalysisSettings settings;
                  settings.condensation.unitSet = units;
                  settings.condensation.units = oos::api::CondensedUnits::All;
                  const auto condensed = oos::api::runAnalysis(*model, oos::api::Analysis::Statics, settings);
                  runner.expect(condensed.condensation.has_value() &&
                                    std::int64_t(condensed.condensation->condensedUnits.size()) == found.unitCount,
                                "every automatic unit condensed");
                  const double difference = relativeDifference(reference, displacementsOf(condensed));
                  runner.expect(difference <= CONDENSED_TOLERANCE,
                                "condensed against full: " + std::to_string(difference));

                  // The path left to the solver: it says which it took and why, with the same displacements.
                  settings.condensation.units = oos::api::CondensedUnits::Automatic;
                  const auto chosen = oos::api::runAnalysis(*model, oos::api::Analysis::Statics, settings);
                  runner.expect(chosen.condensation.has_value() && chosen.condensation->isPathChosen &&
                                    !chosen.condensation->pathChoice.empty(),
                                "the path chosen by the solver, with its reason");
                  runner.expect(relativeDifference(reference, displacementsOf(chosen)) <= CONDENSED_TOLERANCE,
                                "the chosen path against full");

                  // Without automatic units the units are the components of the deck: one here, so the full path.
                  oos::api::AnalysisSettings components;
                  components.condensation.units = oos::api::CondensedUnits::Recommended;
                  const auto whole = oos::api::runAnalysis(*model, oos::api::Analysis::Statics, components);
                  runner.expect(whole.condensation.has_value() &&
                                    whole.condensation->note.find("one unit") != std::string::npos,
                                "the plate as one component takes the full path");
              });
}

CHECK_CASE("bridge: estimateRun gives the memory the runs of a plate pass in, on both paths")
{
    reporting(runner,
              [&]
              {
                  const Deck deck = staticsDeck(plateCards(PLATE_DIVISIONS));
                  oos::api::DeckOptions options;
                  options.condensation = true;
                  const auto model = oos::api::modelFromDeck(deck, options);
                  oos::api::AutomaticUnitSettings bound;
                  bound.maxUnitBytes = PLATE_UNIT_BYTES;
                  const auto units = oos::api::automaticUnitsOf(deck, *model, bound);

                  // The full path: an estimate whose terms sum to it, and a run that passes in it.
                  const oos::api::RunEstimate full =
                      oos::api::estimateRun(*model, oos::api::Analysis::Statics, {});
                  runner.expect(!full.isCondensedPath && full.fits.value_or(false) && full.full.fits,
                                "the full path fits the memory of the machine: " + full.advice);
                  std::uint64_t sum = 0;
                  for (const oos::api::MemoryTerm& term : full.full.terms)
                      sum += term.bytes;
                  runner.expect(full.full.isEstimated && sum == full.full.memoryBytes,
                                "the terms of the full path sum to its estimate");
                  oos::api::AnalysisSettings within;
                  within.memoryBytes = full.full.memoryBytes;
                  const auto run = oos::api::runAnalysis(*model, oos::api::Analysis::Statics, within);
                  runner.expect(run.report.peakBudgetBytes <= full.full.memoryBytes,
                                "a run given the estimate of the full path passes in it");
                  runner.expect(run.report.dofs == full.dofs && run.report.solvedDofs == full.solvedDofs,
                                "the estimate counts the equations the run factorises");

                  // The condensed path on the automatic units: the plan a condensed run enforces, to the byte.
                  oos::api::AnalysisSettings settings;
                  settings.condensation.unitSet = units;
                  settings.condensation.units = oos::api::CondensedUnits::All;
                  const oos::api::RunEstimate condensed =
                      oos::api::estimateRun(*model, oos::api::Analysis::Statics, settings);
                  runner.expect(condensed.isCondensedPath && condensed.condensed.isEstimated &&
                                    condensed.fits.value_or(false),
                                "the condensed path estimated on the automatic units: " + condensed.advice);
                  settings.memoryBytes = condensed.condensed.memoryBytes;
                  runner.expect(
                      oos::api::runAnalysis(*model, oos::api::Analysis::Statics, settings).condensation.has_value(),
                      "a condensed run given its estimate passes");
                  settings.memoryBytes = condensed.condensed.memoryBytes - 1;
                  bool isRefused = false;
                  try
                  {
                      (void)oos::api::runAnalysis(*model, oos::api::Analysis::Statics, settings);
                  }
                  catch (const oos::base::SolverError&)
                  {
                      isRefused = true;
                  }
                  runner.expect(isRefused, "a condensed run one byte below its estimate is refused");
                  const oos::api::RunEstimate below =
                      oos::api::estimateRun(*model, oos::api::Analysis::Statics, settings);
                  runner.expect(below.fits.has_value() && !*below.fits, "and its estimate says so: " + below.advice);
              });
}

CHECK_CASE("bridge: the automatic units of a released snapshot serve another snapshot of the deck")
{
    reporting(runner,
              [&]
              {
                  const Deck deck = staticsDeck(plateCards(PLATE_DIVISIONS));
                  oos::api::DeckOptions options;
                  options.condensation = true;
                  oos::api::AutomaticUnitSettings bound;
                  bound.maxUnitBytes = PLATE_UNIT_BYTES;
                  // The snapshot the units are made from is released with this statement: the units name their
                  // elements, and the planner kept with them, which read that snapshot, is not used for another one.
                  oos::api::AnalysisSettings settings;
                  settings.condensation.unitSet =
                      oos::api::automaticUnitsOf(deck, *oos::api::modelFromDeck(deck, options), bound);
                  settings.condensation.units = oos::api::CondensedUnits::All;
                  const std::int64_t unitCount = settings.condensation.unitSet->summary().unitCount;

                  const auto model = oos::api::modelFromDeck(deck, options);
                  const auto reference =
                      displacementsOf(oos::api::runAnalysis(*model, oos::api::Analysis::Statics, {}));
                  const auto condensed = oos::api::runAnalysis(*model, oos::api::Analysis::Statics, settings);
                  runner.expect(condensed.condensation.has_value() &&
                                    std::int64_t(condensed.condensation->condensedUnits.size()) == unitCount,
                                "every automatic unit condensed");
                  const double difference = relativeDifference(reference, displacementsOf(condensed));
                  runner.expect(difference <= CONDENSED_TOLERANCE,
                                "condensed against full: " + std::to_string(difference));
              });
}

CHECK_CASE("bridge: DeckOptions gives the normals of the surface to the mixed hybrid shells")
{
    reporting(runner,
              [&]
              {
                  const WavePatch patch = wavePatch(WAVE_CELLS, WAVE_HEIGHT);
                  const Deck deck = staticsDeck(patch.cards);
                  const auto runWith = [&](const oos::api::ModelInput::FormulationGeometryLists& geometry)
                  {
                      oos::api::DeckOptions options;
                      options.elementFormulation = "MixedHybridFormulation";
                      options.formulationGeometry = geometry;
                      return oos::api::runAnalysis(*oos::api::modelFromDeck(deck, options),
                                                   oos::api::Analysis::Statics, {});
                  };
                  // Empty lists say that the model was prepared: the normals are read from the mesh, and the run
                  // says that those of the shells disagree along edges of this surface: by more than a tenth of a
                  // degree on this coarse mesh, which is the warning in the place of the information.
                  const auto read = runWith({});
                  runner.expect(countOf(read, "mesh-coarse-for-curvature") == 1 &&
                                    countOf(read, "normals-read-from-mesh") == 0,
                                "the note on the normals read");

                  oos::api::ModelInput::FormulationGeometryLists declared;
                  declared.normalGrids = patch.normalGrids;
                  declared.normalDirections = patch.normalDirections;
                  const auto given = runWith(declared);
                  runner.expect(countOf(given, "normals-read-from-mesh") == 0 &&
                                    countOf(given, "mesh-coarse-for-curvature") == 0,
                                "no note once the normals are given");
                  runner.expect(countOf(given, "geometry-declaration") == 0 && countOf(given, "geometry-normal") == 0,
                                "the normals of the surface accepted as they are");
                  // The normals change the geometry the shells compute on, hence the displacements: by 0.44 of the
                  // largest one on this coarse mesh, the figure the Python interface gives for the same patch.
                  const double change = relativeDifference(displacementsOf(read), displacementsOf(given));
                  runner.expect(std::isfinite(change) && change > NORMALS_LEAST_CHANGE,
                                "the displacements moved by " + std::to_string(change));
              });
}

CHECK_CASE("bridge: prepareOptimization gives the tip displacement of the rod and its derivative")
{
    reporting(runner,
              [&]
              {
                  Cards cards = rodCards();
                  const Cards design = rodDesignCards();
                  cards.insert(cards.end(), design.begin(), design.end());
                  const Deck deck = staticsDeck(cards);
                  const auto problem = oos::api::prepareOptimization(deck);
                  const std::vector<double> start = problem->problem().initialValues();
                  runner.expect(start.size() == 1, "one design variable");
                  const auto point = problem->evaluate(start);
                  runner.expectNear(point->evaluation().responses.at(0).values.at(0), ROD_DISPLACEMENT, 1.0e-12,
                                    "the tip displacement");
                  oos::design::GradientOptions wanted;
                  wanted.responseIds = {ROD_RESPONSE};
                  const auto gradient = point->gradients(wanted);
                  runner.expectNear(gradient.responses.at(0).values.at(0), ROD_DISPLACEMENT_RATE, 1.0e-12,
                                    "its derivative with the area");
              });
}

CHECK_CASE("bridge: a DesignRespCombined card with a function gives an aggregate of its responses and its derivative")
{
    reporting(runner,
              [&]
              {
                  Cards cards = rodCards();
                  const Cards design = rodDesignCards();
                  cards.insert(cards.end(), design.begin(), design.end());
                  cards.push_back(card("DesignRespStructural", {integer(ROD_SECOND_RESPONSE),
                                                                text("TIP2"),
                                                                text("Displacement"),
                                                                {},
                                                                {},
                                                                integer(1),
                                                                {},
                                                                integer(ROD_FREE_NODE)}));
                  cards.push_back(card("DesignRespCombined", {integer(ROD_AGGREGATE),
                                                              text("KSTIP"),
                                                              {},
                                                              text("KreisselmeierSteinhauser"),
                                                              {},
                                                              {},
                                                              real(AGGREGATE_PARAMETER),
                                                              real(AGGREGATE_SCALE),
                                                              {},
                                                              text("DesignRespStructural"),
                                                              integer(2),
                                                              integer(ROD_RESPONSE),
                                                              integer(ROD_SECOND_RESPONSE)}));
                  const auto problem = oos::api::prepareOptimization(staticsDeck(cards));
                  const auto point = problem->evaluate(problem->problem().initialValues());
                  oos::design::GradientOptions wanted;
                  wanted.responseIds = {ROD_AGGREGATE};
                  const auto gradient = point->gradients(wanted);
                  double value = 0.0;
                  for (const auto& response : point->evaluation().responses)
                      if (response.id == ROD_AGGREGATE)
                          value = response.values.at(0);
                  runner.expectNear(value,
                                    ROD_DISPLACEMENT + AGGREGATE_SCALE * std::log(2.0) / AGGREGATE_PARAMETER, 1.0e-12,
                                    "the smooth maximum of the two tip displacements");
                  runner.expectNear(gradient.responses.at(0).values.at(0), ROD_DISPLACEMENT_RATE, 1.0e-12,
                                    "its derivative with the area");
                  runner.expect(gradient.report.solves == 1, "one solve for the aggregate");
              });
}

CHECK_CASE("bridge: a condensation cache in a folder gives its units to a later cache")
{
    reporting(runner,
              [&]
              {
                  const CutPlate plate = cutPlate();
                  const std::int64_t unitCount = plate.units->summary().unitCount;
                  const ScratchFolder folder("oos-bridge-cache");
                  // Each run has a cache of its own on the folder, as two runs of a program have.
                  const auto runWithNewCache = [&](oos::reduction::CacheStatistics& statistics)
                  {
                      oos::api::CondensationCacheSettings cacheSettings;
                      cacheSettings.folder = folder.path();
                      oos::api::AnalysisSettings settings;
                      settings.condensation.unitSet = plate.units;
                      settings.condensation.units = oos::api::CondensedUnits::All;
                      settings.condensation.cache = oos::api::makeCondensationCache(cacheSettings);
                      const auto run = oos::api::runAnalysis(*plate.model, oos::api::Analysis::Statics, settings);
                      statistics = settings.condensation.cache->statistics();
                      return displacementsOf(run);
                  };
                  oos::reduction::CacheStatistics first;
                  oos::reduction::CacheStatistics second;
                  const auto stored = runWithNewCache(first);
                  const auto read = runWithNewCache(second);
                  runner.expect(first.stores == unitCount && first.diskHits == 0 && first.misses == unitCount,
                                "the first run condenses and stores every unit: " + std::to_string(first.stores) +
                                    " stores, " + std::to_string(first.misses) + " misses");
                  runner.expect(second.diskHits == unitCount && second.misses == 0 && second.stores == 0,
                                "the second run reads every unit from the folder: " +
                                    std::to_string(second.diskHits) + " disk hits, " +
                                    std::to_string(second.misses) + " misses");
                  runner.expect(relativeDifference(stored, read) == 0.0, "the same displacements from the files");
              });
}

CHECK_CASE("bridge: condensationUnitTable lists the elements and the boundary of every unit")
{
    reporting(runner,
              [&]
              {
                  const CutPlate plate = cutPlate();
                  const std::int64_t elementCount = PLATE_DIVISIONS * PLATE_DIVISIONS;
                  const auto total = [](const std::vector<std::int64_t>& counts)
                  { return std::accumulate(counts.begin(), counts.end(), std::int64_t{0}); };

                  const oos::api::CondensationUnitTable cut =
                      oos::api::condensationUnitTable(*plate.model, plate.units.get());
                  const std::size_t unitCount = static_cast<std::size_t>(plate.units->summary().unitCount);
                  runner.expect(cut.unitIds.size() == unitCount && cut.elementCounts.size() == unitCount &&
                                    cut.boundaryCounts.size() == unitCount,
                                "one row per automatic unit");
                  runner.expect(std::set<std::int64_t>(cut.unitIds.begin(), cut.unitIds.end()).size() == unitCount,
                                "each unit once");
                  runner.expect(total(cut.elementCounts) == elementCount &&
                                    std::int64_t(cut.elementIds.size()) == elementCount &&
                                    cut.elementUnits.size() == cut.elementIds.size(),
                                "the element rows add up to the counts of the units");
                  runner.expect(std::set<std::int32_t>(cut.elementIds.begin(), cut.elementIds.end()).size() ==
                                    cut.elementIds.size(),
                                "no element in two units");
                  // The rows of a unit are as many as its count says.
                  bool countsAgree = true;
                  for (std::size_t u = 0; u < cut.unitIds.size() && u < cut.elementCounts.size(); ++u)
                      countsAgree = countsAgree && std::count(cut.elementUnits.begin(), cut.elementUnits.end(),
                                                              cut.unitIds[u]) == cut.elementCounts[u];
                  runner.expect(countsAgree, "the element rows of each unit");
                  runner.expect(total(cut.boundaryCounts) == std::int64_t(cut.boundaryNodeIds.size()) &&
                                    cut.boundaryUnits.size() == cut.boundaryNodeIds.size() &&
                                    !cut.boundaryNodeIds.empty(),
                                "the boundary rows add up to the counts of the units");

                  // Without units given, the components of the deck: the plate in one piece.
                  const oos::api::CondensationUnitTable whole = oos::api::condensationUnitTable(*plate.model);
                  runner.expect(whole.unitIds.size() == 1 && whole.elementCounts.size() == 1 &&
                                    whole.elementCounts[0] == elementCount,
                                "the plate as one component");

                  // A snapshot read without its component tables has no unit to list.
                  bool isRefused = false;
                  try
                  {
                      (void)oos::api::condensationUnitTable(*oos::api::modelFromDeck(plate.deck));
                  }
                  catch (const oos::base::SolverError&)
                  {
                      isRefused = true;
                  }
                  runner.expect(isRefused, "a snapshot without component tables is refused");
              });
}

CHECK_CASE("bridge: prepareOptimization condenses the components a design does not drive")
{
    reporting(runner,
              [&]
              {
                  Cards cards = joinedPlatesCards();
                  const Cards design = joinedPlatesDesignCards();
                  cards.insert(cards.end(), design.begin(), design.end());
                  const Deck deck = staticsDeck(cards);
                  runner.expect(deck->checkReferences().empty(), "the references of the plates' deck");

                  const auto reference = oos::api::prepareOptimization(deck);
                  runner.expect(!reference->condensation().has_value(), "no condensation unless asked");
                  const DesignValues expected = designValuesOf(*reference);

                  oos::api::DeckOptions withComponents;
                  withComponents.condensation = true;
                  oos::api::OptimizationSettings settings;
                  settings.condensation.units = oos::api::CondensedUnits::Recommended;
                  const auto problem = oos::api::prepareOptimization(deck, settings, withComponents);
                  const auto& summary = problem->condensation();
                  runner.expect(summary.has_value(), "what the plan decided");
                  if (summary.has_value())
                  {
                      runner.expect(summary->fullUnits == std::vector<std::int64_t>{DESIGNED_PLATE},
                                    "the designed plate kept full");
                      runner.expect(summary->condensedUnits == std::vector<std::int64_t>({1, 3}),
                                    "the two other plates condensed");
                  }
                  runner.expect(expected.response != 0.0 && expected.gradient != 0.0, "a response that moves");
                  expectDesignValues(runner, designValuesOf(*problem), expected, "on the components");

                  // The same design on the units the solver cuts: those that hold an element of the designed plate
                  // stay full, the others are condensed.
                  oos::api::AutomaticUnitSettings bound;
                  bound.maxUnitBytes = JOINED_PLATES_UNIT_BYTES;
                  settings.condensation.unitSet =
                      oos::api::automaticUnitsOf(deck, *oos::api::modelFromDeck(deck, withComponents), bound);
                  const auto cut = oos::api::prepareOptimization(deck, settings, withComponents);
                  runner.expect(cut->condensation().has_value() && !cut->condensation()->condensedUnits.empty() &&
                                    !cut->condensation()->fullUnits.empty(),
                                "automatic units condensed and kept full");
                  expectDesignValues(runner, designValuesOf(*cut), expected, "on the automatic units");
              });
}

CHECK_CASE("bridge: a deck without a subcase applies the constraints and the objective its Case Control selects")
{
    reporting(runner,
              [&]
              {
                  Cards cards = rodCards();
                  const Cards design = rodDesignCards();
                  cards.insert(cards.end(), design.begin(), design.end());
                  // The fields of the card: its set, its response, the lower bound as a value and as a table (none),
                  // then the upper bound.
                  cards.push_back(
                      card("DesignConstr",
                           {integer(ROD_CONSTRAINT_SET), integer(ROD_RESPONSE), {}, {}, real(ROD_DISPLACEMENT_BOUND)}));
                  // No SubcaseStart: the selections are those of the global section, the one subcase of the deck.
                  Deck deck = oor::api::Deck::createModel();
                  oor::api::setSolution(*deck, "LinearStatics");
                  const std::vector<oor::api::ControlRecord> controls = {
                      {"SinglePointConstrSelection", {"1"}, {}},
                      {"StaticLoadSelection", {"2"}, {}},
                      {"SubcaseDesignConstrSelection", {std::to_string(ROD_CONSTRAINT_SET)}, {}},
                      {"DesignObjectiveSelection", {std::to_string(ROD_RESPONSE)}, {}}};
                  oor::api::setCaseControl(*deck, controls);
                  oor::api::insertCards(*deck, cards);
                  deck->applyDefaults();

                  const auto problem = oos::api::prepareOptimization(deck);
                  const auto point = problem->evaluate(problem->problem().initialValues());
                  const oos::design::DesignEvaluation& evaluation = point->evaluation();
                  runner.expect(evaluation.subcases == std::vector<std::int32_t>{1}, "the deck is solved as subcase 1");
                  runner.expect(evaluation.constraints.size() == 1, "the constraint the global section selects");
                  if (evaluation.constraints.size() == 1)
                  {
                      const oos::design::ConstraintValue& constraint = evaluation.constraints.front();
                      runner.expect(constraint.label.subcase == 1, "the constraint acts in subcase 1");
                      runner.expectNear(constraint.value, ROD_DISPLACEMENT, 1.0e-12, "the constrained displacement");
                      runner.expectNear(constraint.bound, ROD_DISPLACEMENT_BOUND, 1.0e-12, "its bound");
                  }
                  runner.expect(evaluation.objective.has_value(), "the objective the global section selects");
                  if (evaluation.objective)
                      runner.expectNear(*evaluation.objective, ROD_DISPLACEMENT, 1.0e-12,
                                        "the objective, a response of the one subcase");
              });
}

CHECK_CASE("bridge: the mode tracking asked for a subcase follows a mode of a deck across a change of its rank")
{
    reporting(runner,
              [&]
              {
                  const Deck deck = modesDeck(twoRodsCards());
                  oos::api::OptimizationSettings settings;
                  settings.analyses.statics.reset();
                  settings.analyses.modes = std::vector<std::int32_t>{};

                  // Without a request the response reads the first mode of each design: the other rod at the end.
                  const auto plain = oos::api::prepareOptimization(deck, settings);
                  const FollowedValue unfollowed = firstModeResponseAt(*plain, TRACKED_AREA, nullptr);
                  runner.expect(unfollowed.mode == 0, "no mode followed unless asked");
                  runner.expectNear(unfollowed.value, OTHER_ROD_EIGENVALUE, 1.0e-9, "the first mode of the design");

                  // With the request of the subcase, the response keeps the mode of the designed rod.
                  oos::api::OptimizationInput declarations;
                  declarations.responses.modeTracking.push_back({1, 0, 0, 0.9});
                  const auto followed = oos::api::prepareOptimization(deck, settings, {}, declarations);
                  const auto start = followed->evaluate(followed->problem().initialValues());
                  runner.expect(start->evaluation().trackedModes.size() == 1 &&
                                    start->evaluation().trackedModes.front().mode == 1,
                                "the mode of the response at the initial design");
                  const FollowedValue moved = firstModeResponseAt(*followed, TRACKED_AREA, &start->evaluation());
                  runner.expect(moved.mode == 2, "the mode followed is the second at the other design");
                  runner.expectNear(moved.value, TRACKED_EIGENVALUE, 1.0e-9, "the eigenvalue of the designed rod");

                  // A range that leaves the followed mode out: the best of what it holds is taken, and reported.
                  declarations.responses.modeTracking.front().highMode = 1;
                  const auto bounded = oos::api::prepareOptimization(deck, settings, {}, declarations);
                  const auto boundedStart = bounded->evaluate(bounded->problem().initialValues());
                  const auto boundedEnd = bounded->evaluate(
                      {TRACKED_AREA},
                      [&]
                      {
                          oos::design::ModeReferences references;
                          for (const oos::design::TrackedMode& tracked : boundedStart->evaluation().trackedModes)
                              references[{tracked.responseId, tracked.subcase}] = tracked.shape;
                          return references;
                      }());
                  runner.expect(boundedEnd->evaluation().trackedModes.front().mode == 1,
                                "the mode is looked for among the modes of the request only");
                  runner.expect(boundedEnd->evaluation().trackedModes.front().isUncertain &&
                                    !boundedEnd->evaluation().trackingWarnings.empty(),
                                "a shape that is not recognised is reported");

                  // A request that cannot be used is refused when the problem is prepared.
                  declarations.responses.modeTracking.front().minimumMac = 0.0;
                  bool isRefused = false;
                  try
                  {
                      static_cast<void>(oos::api::prepareOptimization(deck, settings, {}, declarations));
                  }
                  catch (const oos::base::SolverError&)
                  {
                      isRefused = true;
                  }
                  runner.expect(isRefused, "a criterion of 0 is refused");
              });
}

CHECK_CASE("bridge: a ShellTria3Drilling gives its corners when they are asked, equal to its centre in a uniform state")
{
    reporting(
        runner,
        [&]
        {
            const Cards cards = {
                {"ShellProp", {integer(1), integer(1), real(2), integer(1), {}, integer(1)}, {}, {}},
                {"IsoMat", {integer(1), real(70000), {}, real(0.3)}, {}, {}},
                {"Node", {integer(1), {}, real(0), real(0), real(0)}, {}, {}},
                {"Node", {integer(2), {}, real(100), real(0), real(0)}, {}, {}},
                {"Node", {integer(3), {}, real(100), real(100), real(0)}, {}, {}},
                {"Node", {integer(4), {}, real(0), real(100), real(0)}, {}, {}},
                {"ShellTria3Drilling", {integer(1), integer(1), integer(1), integer(2), integer(3)}, {}, {}},
                {"ShellTria3Drilling", {integer(2), integer(1), integer(1), integer(3), integer(4)}, {}, {}},
                {"SinglePointConstrList", {integer(1), integer(123456), integer(1)}, {}, {}},
                {"SinglePointConstrList", {integer(1), integer(13456), integer(4)}, {}, {}},
                {"SinglePointConstrList", {integer(1), integer(3456), integer(2), integer(3)}, {}, {}},
                card("PointForceLoad", {integer(2), integer(2), integer(0), real(50), real(1), real(0), real(0)}),
                card("PointForceLoad", {integer(2), integer(3), integer(0), real(50), real(1), real(0), real(0)})};
            Deck deck = oor::api::Deck::createModel();
            oor::api::setSolution(*deck, "LinearStatics");
            const std::vector<oor::api::ControlRecord> controls = {{"SinglePointConstrSelection", {"1"}, {}},
                                                                   {"StressOutput", {"All"}, {}},
                                                                   {"SubcaseStart", {"1"}, {}},
                                                                   {"StaticLoadSelection", {"2"}, {}}};
            oor::api::setCaseControl(*deck, controls);
            oor::api::insertCards(*deck, cards);
            deck->applyDefaults();
            const auto model = oos::api::modelFromDeck(deck);
            for (const bool corners : {true, false})
            {
                oos::api::AnalysisSettings settings;
                settings.cornerResults = corners;
                const auto run = oos::api::runAnalysis(*model, oos::api::Analysis::Statics, settings);
                const oos::output::ElementResultTable* stress = nullptr;
                for (const auto& table : run.tables.elementTables)
                    if (table.kind == "stress" && table.elementType == "ShellTria3Drilling")
                        stress = &table;
                runner.expect(stress != nullptr, "the stresses of the triangles");
                if (stress == nullptr)
                    return;
                // two fibres at each place: the centre, then the three corners when they are asked
                runner.expect(stress->rowCount() == (corners ? 2U * 2U * 4U : 2U * 2U),
                              "the rows of the places: " + std::to_string(stress->rowCount()));
                // Each triangle gives its stresses in its own frame (the second is turned by 45 degrees): the
                // largest principal stress is the pull, and every place of a triangle has the values of its
                // centre at the same fibre.
                const std::size_t count = stress->componentCount();
                const auto major =
                    static_cast<std::size_t>(std::find(stress->components.begin(), stress->components.end(), "omax") -
                                             stress->components.begin());
                const std::span<const double> values = stress->values.span();
                const std::size_t rowsPerElement = stress->rowCount() / 2;
                for (std::size_t row = 0; row < stress->rowCount(); ++row)
                {
                    const std::string place = "element " + std::to_string(stress->ids.span()[row]) + " at node " +
                                              std::to_string(stress->nodeIds.span()[row]);
                    runner.expectNear(values[row * count + major], TRIANGLE_PULL_STRESS, TRIANGLE_STRESS_TOLERANCE,
                                      "the largest principal stress of " + place);
                    const std::size_t centre = row - row % rowsPerElement + row % 2; // the same fibre
                    for (std::size_t c = 0; c < count; ++c)
                        runner.expectNear(values[row * count + c], values[centre * count + c],
                                          TRIANGLE_STRESS_TOLERANCE,
                                          stress->components[c] + " of " + place + " against its centre");
                }
                if (corners)
                    runner.expect(stress->nodeIds.span()[2] == 1 && stress->nodeIds.span()[4] == 2 &&
                                      stress->nodeIds.span()[6] == 3,
                                  "the corners named by their grid points");
            }
        });
}
