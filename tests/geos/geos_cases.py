#!/usr/bin/env python3
"""Problems for the comparison with GEOS (STX-TN-20 section 9), an open-source simulator that is an external test tool only.
  write <folder>    the input files of GEOS
  read <folder>     its results as small tables (needs the packages vtk and numpy), which the tests of Stratonix compare with
  properties <deck>  the properties of a deck of tests/tools/flow_crosscheck.py as tables of GEOS, in tests/geos (they are kept there)
Problems: pvt_co2, pvt_mix (properties and dissolution), rock (movement and stress around a pressurised reservoir), patch (a fault patch
that slides), flow (CO2 put into brine for two years, and eight years of rest), hm (the same with the rock that moves, solved together)."""
import csv, glob, math, pathlib, re, shutil, sys

# ---- properties: 50 degC, 1 mol of NaCl per kg of water
PRESSURES = (2, 40, 38)  # MPa: from, to, steps
MIX = {"CH4": 0.045, "H2": 0.045, "CO2": 0.01, "H2O": 0.90}  # mole fractions of all there is

# ---- rock: a block of 16 x 16 x 3 km, a reservoir of 2 x 2 km x 100 m at 1000 m depth, 5 MPa more in it
ROCK_X = [0, 250, 500, 700, 850, 950, 1000, 1050, 1150, 1300, 1500, 1800, 2300, 3200, 5000, 8000]
ROCK_X = [-v for v in ROCK_X[:0:-1]] + ROCK_X
ROCK_Z = [-3000, -2300, -1800, -1500, -1300, -1200, -1150, -1100, -1075, -1050, -1025, -1000, -950, -900, -800, -600, -400, -200, 0]
YOUNG, POISSON, BIOT, RISE = 10e9, 0.25, 0.9, 5e6

# ---- patch: 100 m of a horizontal fault that slides, plane strain; the mesh of test T4.2
def graded(length, n, first):
    ratio = math.log(1 + length / first)
    return [(math.exp(ratio * k / (n - 1)) - 1) * first for k in range(n)]
PATCH_X = [2.0 * k for k in range(31)] + [60 + v for v in graded(1440, 28, 6.0)[1:]]
PATCH_X = [-v for v in PATCH_X[:0:-1]] + PATCH_X
PATCH_Z = graded(1500, 34, 2.0)
PATCH_Z = [-v for v in PATCH_Z[:0:-1]] + PATCH_Z
NORMAL, SHEAR, FRICTION = 7e6, 5e6, 0.6  # effective normal stress and shear stress on it, before it slides

# ---- flow: as in tests/tools/flow_crosscheck.py
HALF = [0, 20, 45, 75, 110, 150, 200, 260, 330, 420, 540, 700, 950, 1350, 2000, 3200, 5500, 10000]
YEAR = 365.25 * 86400
TIMES = [0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 5.0, 7.5, 10.0]
RATE = 0.2e9 / YEAR  # kg/s
# The brine of GEOS (Phillips) gives way by 5.61e-10 1/Pa here, that of Stratonix by 3.92e-10 (water without salt: 4.3e-10). So that the solvers
# can be compared, the pores of GEOS give way by as much less than the 4.0e-10 1/Pa of the case.
PORES = 4.0e-10 - (5.61e-10 - 3.92e-10)

# ---- hm: the case of flow with the rock from the surface to 3000 m, and the properties of the deck (OPM Flow and ECLIPSE have the same)
# The rock gives way as much as the pores of the deck: without movement to the sides 0.9^2 / 11.7 GPa + (0.9 - 0.2) / 65 GPa = 0.2 x 4.0e-10 1/Pa
HM_YOUNG, HM_POISSON, HM_BIOT, HM_DENSITY = 9.75e9, 0.25, 0.9, 2700
HM_BELOW = [-3000, -2300, -1800, -1450, -1250, -1150, -1100, -1075]
HM_ABOVE = [-975, -950, -900, -800, -650, -450, -200, 0]
HERE = pathlib.Path(__file__).resolve().parent

lst = lambda v: "{ " + ", ".join("%.10g" % x for x in v) + " }"
ones = lambda n: "{ " + ", ".join(["1"] * n) + " }"


def write(folder):
    folder.mkdir(parents=True, exist_ok=True)
    put = lambda name, text: (folder / f"{name}.xml").write_text('<?xml version="1.0" ?>\n<Problem>\n' + text + "</Problem>\n")

    def driver(name, fluid, feed):
        a, b, n = PRESSURES
        put(name, f"""  <Tasks>
    <PVTDriver name="driver" fluid="fluid" output="{name}.txt" feedComposition="{lst(feed)}" pressureControl="pressure" temperatureControl="temperature"
      steps="{n}" outputMassDensity="1" outputPhaseComposition="1" precision="8" logLevel="1"/>
  </Tasks>
  <Constitutive>
{fluid}  </Constitutive>
  <Functions>
    <TableFunction name="pressure" inputVarNames="{{ time }}" coordinates="{{ 0.0, 1.0 }}" values="{{ {a}e6, {b}e6 }}"/>
    <TableFunction name="temperature" inputVarNames="{{ time }}" coordinates="{{ 0.0, 1.0 }}" values="{{ 323.15, 323.15 }}"/>
  </Functions>
  <Mesh>
    <InternalMesh name="mesh" elementTypes="{{ C3D8 }}" xCoords="{{ 0, 1 }}" yCoords="{{ 0, 1 }}" zCoords="{{ 0, 1 }}" nx="{{ 1 }}" ny="{{ 1 }}" nz="{{ 1 }}" cellBlockNames="{{ block }}"/>
  </Mesh>
  <ElementRegions>
    <CellElementRegion name="dummy" cellBlocks="{{ * }}" materialList="{{ dummy }}"/>
  </ElementRegions>
  <Events maxTime="1">
    <SoloEvent name="run" target="/Tasks/driver"/>
  </Events>
""")

    driver("pvt_co2", """    <CO2BrinePhillipsFluid name="fluid" phaseNames="{ gas, water }" componentNames="{ co2, water }" componentMolarWeight="{ 44.0095e-3, 18.01528e-3 }"
      pressureCoordinates="{ 1e5, 5e7 }" pressureInterval="1e5" temperatureCoordinates="{ 313.15, 333.15 }" temperatureInterval="5" salinity="1.0"/>
""", [0.1, 0.9])
    driver("pvt_mix", """    <CompositionalTwoPhaseFluidPhillipsBrine name="fluid" phaseNames="{ oil, gas }" equationsOfState="{ SoreideWhitson, PengRobinson }"
      componentNames="{ CH4, H2, CO2, H2O }" componentMolarWeight="{ 1.604246e-2, 2.01588e-3, 4.40095e-2, 1.801528e-2 }"
      componentCriticalPressure="{ 4.5992e6, 1.2964e6, 7.3773e6, 2.2064e7 }" componentCriticalTemperature="{ 190.564, 33.145, 304.128, 647.096 }"
      componentCriticalVolume="{ 9.86278e-5, 6.4483e-5, 9.41185e-5, 5.5948e-5 }" componentAcentricFactor="{ 0.01142, -0.219, 0.22394, 0.3443 }"
      componentBinaryCoeff="{ { 0, 0, 0, 0.485 }, { 0, 0, 0, 0.468 }, { 0, 0, 0, 0.1896 }, { 0.485, 0.468, 0.1896, 0 } }"
      salinity="1.0" pressureCoordinates="{ 1e5, 1e6, 5e6, 1e7, 2e7, 3e7, 5e7 }" temperatureCoordinates="{ 313.15, 323.15, 333.15 }"/>
""", list(MIX.values()))

    solid = f"""    <ElasticIsotropic name="solid" defaultDensity="2700" defaultBulkModulus="{YOUNG / 3 / (1 - 2 * POISSON):.12g}" defaultShearModulus="{YOUNG / 2 / (1 + POISSON):.12g}"/>
"""
    held = lambda name, component, sets: f"""    <FieldSpecification name="{name}" objectPath="nodeManager" fieldName="totalDisplacement" component="{component}" scale="0.0" setNames="{{ {sets} }}"/>
"""
    start = lambda name, field, component, value, sets="all", path="ElementRegions": f"""    <FieldSpecification name="{name}" initialCondition="1" setNames="{{ {sets} }}" objectPath="{path}" fieldName="{field}"{f' component="{component}"' if component is not None else ''} scale="{value:.10g}"/>
"""
    space = """  <NumericalMethods>
    <FiniteElements>
      <FiniteElementSpace name="FE1" order="1"/>
    </FiniteElements>
    <FiniteVolume>
      <TwoPointFluxApproximation name="TPFA"/>
    </FiniteVolume>
  </NumericalMethods>
"""
    box = lambda x, y, z: f"""  <Mesh>
    <InternalMesh name="mesh" elementTypes="{{ C3D8 }}" xCoords="{lst(x)}" yCoords="{lst(y)}" zCoords="{lst(z)}"
      nx="{ones(len(x) - 1)}" ny="{ones(len(y) - 1)}" nz="{ones(len(z) - 1)}" cellBlockNames="{{ block }}"/>
  </Mesh>
"""
    # the pressure of every cell is given and stays
    put("rock", f"""  <Solvers gravityVector="{{ 0.0, 0.0, 0.0 }}">
    <SinglePhasePoromechanics name="both" solidSolverName="mechanics" flowSolverName="flow" logLevel="1" targetRegions="{{ region }}">
      <NonlinearSolverParameters newtonTol="1.0e-8" newtonMaxIter="20"/>
      <LinearSolverParameters solverType="fgmres" preconditionerType="mgr" krylovTol="1.0e-10"/>
    </SinglePhasePoromechanics>
    <SolidMechanicsLagrangianFEM name="mechanics" timeIntegrationOption="QuasiStatic" discretization="FE1" targetRegions="{{ region }}"/>
    <SinglePhaseFVM name="flow" discretization="TPFA" targetRegions="{{ region }}"/>
  </Solvers>
{box(ROCK_X, ROCK_X, ROCK_Z)}  <Geometry>
    <Box name="reservoir" xMin="{{ -1000.1, -1000.1, -1100.1 }}" xMax="{{ 1000.1, 1000.1, -999.9 }}"/>
  </Geometry>
{space}  <ElementRegions>
    <CellElementRegion name="region" cellBlocks="{{ * }}" materialList="{{ rock, water }}"/>
  </ElementRegions>
  <Constitutive>
    <PorousElasticIsotropic name="rock" solidModelName="solid" porosityModelName="porosity" permeabilityModelName="permeability"/>
{solid}    <BiotPorosity name="porosity" defaultGrainBulkModulus="{YOUNG / 3 / (1 - 2 * POISSON) / (1 - BIOT):.12g}" defaultReferencePorosity="0.2"/>
    <ConstantPermeability name="permeability" permeabilityComponents="{{ 1.0e-30, 1.0e-30, 1.0e-30 }}"/>
    <CompressibleSinglePhaseFluid name="water" defaultDensity="1000" defaultViscosity="0.001" referencePressure="0.0" referenceDensity="1000" compressibility="1.0e-9" referenceViscosity="0.001" viscosibility="0.0"/>
  </Constitutive>
  <FieldSpecifications>
{start("none", "pressure", None, 0.0)}{start("rise", "pressure", None, RISE, "reservoir")}    <FieldSpecification name="keep" setNames="{{ all }}" objectPath="ElementRegions" fieldName="pressure" functionName="held" scale="1.0"/>
{held("x", 0, "xneg, xpos")}{held("y", 1, "yneg, ypos")}{held("z", 2, "zneg")}  </FieldSpecifications>
  <Functions>
    <SymbolicFunction name="held" inputVarNames="{{ elementCenter }}" variableNames="{{ x, y, z }}" expression="{RISE:g}*(abs(x)&lt;1000)*(abs(y)&lt;1000)*(abs(z+1050)&lt;50)"/>
  </Functions>
  <Events maxTime="2.0">
    <SoloEvent name="output" targetTime="1.0" targetExactTimestep="1" target="/Outputs/vtk"/>
    <PeriodicEvent name="solve" forceDt="1.0" target="/Solvers/both"/>
  </Events>
  <Outputs>
    <VTK name="vtk" plotFileRoot="rock_out" plotLevel="2"/>
  </Outputs>
""")
    put("patch", f"""  <Solvers gravityVector="{{ 0.0, 0.0, 0.0 }}">
    <SurfaceGenerator name="cut" fractureRegion="Fracture" targetRegions="{{ Region }}" initialRockToughness="1.0e6" mpiCommOrder="1"/>
    <SolidMechanicsLagrangeContact name="contact" stabilizationName="TPFA" discretization="FE1" stabilizationScalingCoefficient="1.0" targetRegions="{{ Region, Fracture }}" logLevel="1">
      <NonlinearSolverParameters newtonTol="1.0e-7" newtonMaxIter="20" maxNumConfigurationAttempts="40" lineSearchAction="Require" lineSearchMaxCuts="2" maxTimeStepCuts="2"/>
      <LinearSolverParameters solverType="direct" directParallel="0"/>
    </SolidMechanicsLagrangeContact>
  </Solvers>
{box(PATCH_X, [0, 2], PATCH_Z)}  <Geometry>
    <Rectangle name="fracture" normal="{{ 0.0, 0.0, 1.0 }}" origin="{{ 0.0, 0.0, 0.0 }}" lengthVector="{{ 1.0, 0.0, 0.0 }}" widthVector="{{ 0.0, 1.0, 0.0 }}" dimensions="{{ 100.02, 10 }}"/>
  </Geometry>
{space}  <ElementRegions>
    <CellElementRegion name="Region" cellBlocks="{{ * }}" materialList="{{ solid }}"/>
    <SurfaceElementRegion name="Fracture" faceBlock="faceElementSubRegion" defaultAperture="1.0e-6" materialList="{{ friction }}"/>
  </ElementRegions>
  <Constitutive>
{solid}    <Coulomb name="friction" defaultCohesion="0.0" defaultFrictionCoefficient="{FRICTION}"/>
  </Constitutive>
  <FieldSpecifications>
    <FieldSpecification name="frac" initialCondition="1" setNames="{{ fracture }}" objectPath="faceManager" fieldName="ruptureState" scale="1"/>
    <FieldSpecification name="separable" initialCondition="1" setNames="{{ fracture }}" objectPath="faceManager" fieldName="isFaceSeparable" scale="1"/>
{held("x", 0, "xneg, xpos, zneg, zpos")}{held("y", 1, "yneg, ypos")}{held("z", 2, "xneg, xpos, zneg, zpos")}{start("sxx", "solid_stress", 0, -NORMAL, path="ElementRegions/Region")}{start("syy", "solid_stress", 1, -NORMAL, path="ElementRegions/Region")}{start("szz", "solid_stress", 2, -NORMAL, path="ElementRegions/Region")}{start("sxz", "solid_stress", 4, SHEAR, path="ElementRegions/Region")}  </FieldSpecifications>
  <Events maxTime="2.0">
    <SoloEvent name="first" target="/Solvers/cut"/>
    <SoloEvent name="output" targetTime="1.0" targetExactTimestep="1" target="/Outputs/vtk"/>
    <PeriodicEvent name="solve" forceDt="1.0" target="/Solvers/contact"/>
  </Events>
  <Outputs>
    <VTK name="vtk" plotFileRoot="patch_out" plotLevel="2"/>
  </Outputs>
""")
    # flow: a cell around every node of the mesh of Stratonix
    nodes = [-v for v in HALF[:0:-1]] + HALF
    faces = [nodes[0]] + [(a + b) / 2 for a, b in zip(nodes, nodes[1:])] + [nodes[-1]]
    layers = [-1050.0] + [-1047.5 + 5 * k for k in range(10)] + [-1000.0]
    c = nodes.index(0)
    boxes, sources = "", ""
    for k in range(len(layers) - 1):
        boxes += f"""    <Box name="well{k}" xMin="{{ {faces[c] - 0.1:g}, {faces[c] - 0.1:g}, {layers[k] - 0.1:g} }}" xMax="{{ {faces[c + 1] + 0.1:g}, {faces[c + 1] + 0.1:g}, {layers[k + 1] + 0.1:g} }}"/>
"""
        sources += f"""    <SourceFlux name="source{k}" objectPath="ElementRegions" component="0" scale="{-RATE * (layers[k + 1] - layers[k]) / 50:.10g}" setNames="{{ well{k} }}" endTime="{2 * YEAR + 1:.12g}"/>
"""
    events = "".join(f"""    <SoloEvent name="stats{q}" targetTime="{t * YEAR:.10g}" targetExactTimestep="1" target="/Tasks/stats"/>
    <SoloEvent name="out{q}" targetTime="{t * YEAR:.10g}" targetExactTimestep="1" target="/Outputs/vtk"/>
""" for q, t in enumerate(TIMES))
    put("flow", f"""  <Solvers>
    <CompositionalMultiphaseFVM name="flow" targetRegions="{{ region }}" discretization="TPFA" temperature="323.15" useMass="1" logLevel="1" initialDt="3600" targetPhaseVolFractionChangeInTimeStep="0.05" maxCompFractionChange="0.2">
      <NonlinearSolverParameters newtonTol="1.0e-5" newtonMaxIter="25" maxTimeStepCuts="15" lineSearchAction="None"/>
      <LinearSolverParameters solverType="fgmres" preconditionerType="mgr" krylovTol="1.0e-8"/>
    </CompositionalMultiphaseFVM>
  </Solvers>
{box(faces, faces, layers)}  <Geometry>
{boxes}  </Geometry>
  <NumericalMethods>
    <FiniteVolume>
      <TwoPointFluxApproximation name="TPFA"/>
    </FiniteVolume>
  </NumericalMethods>
  <ElementRegions>
    <CellElementRegion name="region" cellBlocks="{{ * }}" materialList="{{ fluid, rock, relperm, cappres }}"/>
  </ElementRegions>
  <Constitutive>
    <CO2BrinePhillipsFluid name="fluid" phaseNames="{{ gas, water }}" componentNames="{{ co2, water }}" componentMolarWeight="{{ 44.0095e-3, 18.01528e-3 }}"
      pressureCoordinates="{{ 1e5, 5e7 }}" pressureInterval="1e5" temperatureCoordinates="{{ 313.15, 333.15 }}" temperatureInterval="5" salinity="1.0"/>
    <CompressibleSolidConstantPermeability name="rock" solidModelName="nothing" porosityModelName="porosity" permeabilityModelName="permeability"/>
    <NullModel name="nothing"/>
    <PressurePorosity name="porosity" defaultReferencePorosity="0.2" referencePressure="1.025e7" compressibility="{PORES:.4g}"/>
    <ConstantPermeability name="permeability" permeabilityComponents="{{ 1.9738466e-13, 1.9738466e-13, 1.9738466e-14 }}"/>
    <BrooksCoreyRelativePermeability name="relperm" phaseNames="{{ gas, water }}" phaseMinVolumeFraction="{{ 0.0, 0.2 }}" phaseRelPermExponent="{{ 2.0, 4.0 }}" phaseRelPermMaxValue="{{ 0.5, 1.0 }}"/>
    <BrooksCoreyCapillaryPressure name="cappres" phaseNames="{{ gas, water }}" phaseMinVolumeFraction="{{ 0.0, 0.2 }}" phaseCapPressureExponentInv="{{ 2.0, 2.0 }}" phaseEntryPressure="{{ 5.0e3, 0.0 }}" capPressureEpsilon="0.0004"/>
  </Constitutive>
  <FieldSpecifications>
    <HydrostaticEquilibrium name="rest" objectPath="ElementRegions" datumElevation="-1000" datumPressure="1.0e7" initialPhaseName="water" componentNames="{{ co2, water }}"
      componentFractionVsElevationTableNames="{{ noCO2, allWater }}" temperatureVsElevationTableName="warmth"/>
{sources}  </FieldSpecifications>
  <Functions>
    <TableFunction name="noCO2" coordinates="{{ -2000, 0 }}" values="{{ 0.0, 0.0 }}"/>
    <TableFunction name="allWater" coordinates="{{ -2000, 0 }}" values="{{ 1.0, 1.0 }}"/>
    <TableFunction name="warmth" coordinates="{{ -2000, 0 }}" values="{{ 323.15, 323.15 }}"/>
  </Functions>
  <Tasks>
    <CompositionalMultiphaseStatistics name="stats" flowSolverName="flow" logLevel="1" writeCSV="1"/>
  </Tasks>
  <Events maxTime="{TIMES[-1] * YEAR + 86400:.10g}">
    <SoloEvent name="begin" targetTime="0" target="/Outputs/vtk"/>
{events}    <PeriodicEvent name="solve" maxEventDt="{0.05 * YEAR:.10g}" target="/Solvers/flow"/>
  </Events>
  <Outputs>
    <VTK name="vtk" plotFileRoot="flow_out" plotLevel="2"/>
  </Outputs>
""")
    # hm: the cells of flow, with rock above and below; flow and rock are solved together
    levels = HM_BELOW + layers + HM_ABOVE
    blocks = ["b"] * len(HM_BELOW) + ["m"] * (len(layers) - 1) + ["a"] * len(HM_ABOVE)  # below, middle, above; one name for every cell
    n = len(faces) - 1
    for name in ("hm_oil.txt", "hm_gas.txt", "hm_water.txt"):
        shutil.copy(HERE / name, folder / name)
    density = {k: float(v) for k, v in re.findall(r"(\w+) density ([\d.e+-]+) kg/m3", (HERE / "hm_oil.txt").read_text())}
    bulk, shear = HM_YOUNG / 3 / (1 - 2 * HM_POISSON), HM_YOUNG / 2 / (1 + HM_POISSON)
    put("hm", f"""  <Solvers gravityVector="{{ 0.0, 0.0, -9.80665 }}">
    <MultiphasePoromechanics name="both" solidSolverName="mechanics" flowSolverName="flow" logLevel="1" targetRegions="{{ reservoir }}" initialDt="3600">
      <NonlinearSolverParameters newtonTol="1.0e-6" newtonMaxIter="25" maxTimeStepCuts="15" lineSearchAction="None"/>
      <LinearSolverParameters solverType="fgmres" preconditionerType="mgr" krylovTol="1.0e-8" krylovMaxIter="300"/>
    </MultiphasePoromechanics>
    <SolidMechanicsLagrangianFEM name="mechanics" timeIntegrationOption="QuasiStatic" discretization="FE1" targetRegions="{{ reservoir, burden }}">
      <NonlinearSolverParameters newtonTol="1.0e-8" newtonMaxIter="10"/>
      <LinearSolverParameters solverType="fgmres" preconditionerType="mgr" krylovTol="1.0e-10" krylovMaxIter="500"/>
    </SolidMechanicsLagrangianFEM>
    <CompositionalMultiphaseFVM name="flow" targetRegions="{{ reservoir }}" discretization="TPFA" temperature="323.15" useMass="1" logLevel="1" initialDt="3600" targetPhaseVolFractionChangeInTimeStep="0.05" maxCompFractionChange="0.2"/>
  </Solvers>
  <Mesh>
    <InternalMesh name="mesh" elementTypes="{{ C3D8 }}" xCoords="{lst(faces)}" yCoords="{lst(faces)}" zCoords="{lst(levels)}"
      nx="{ones(n)}" ny="{ones(n)}" nz="{ones(len(levels) - 1)}" cellBlockNames="{{ {",".join(b for b in blocks for q in range(n * n))} }}"/>
  </Mesh>
  <Geometry>
{boxes}  </Geometry>
{space}  <ElementRegions>
    <CellElementRegion name="reservoir" cellBlocks="{{ m }}" materialList="{{ fluid, rock, relperm, cappres }}"/>
    <CellElementRegion name="burden" cellBlocks="{{ a, b }}" materialList="{{ around }}"/>
  </ElementRegions>
  <Constitutive>
    <BlackOilFluid name="fluid" phaseNames="{{ oil, gas, water }}" componentNames="{{ oil, gas, water }}" surfaceDensities="{{ {density['brine']:.9g}, {density['gas']:.9g}, 1200 }}"
      componentMolarWeight="{{ 18.01528e-3, 44.0095e-3, 18.01528e-3 }}" tableFiles="{{ hm_oil.txt, hm_gas.txt, hm_water.txt }}"/>
    <PorousElasticIsotropic name="rock" solidModelName="skeleton" porosityModelName="porosity" permeabilityModelName="permeability"/>
    <ElasticIsotropic name="skeleton" defaultDensity="{HM_DENSITY}" defaultBulkModulus="{bulk:.12g}" defaultShearModulus="{shear:.12g}"/>
    <ElasticIsotropic name="around" defaultDensity="{HM_DENSITY}" defaultBulkModulus="{bulk:.12g}" defaultShearModulus="{shear:.12g}"/>
    <BiotPorosity name="porosity" defaultGrainBulkModulus="{bulk / (1 - HM_BIOT):.12g}" defaultReferencePorosity="0.2"/>
    <ConstantPermeability name="permeability" permeabilityComponents="{{ 1.9738466e-13, 1.9738466e-13, 1.9738466e-14 }}"/>
    <BrooksCoreyRelativePermeability name="relperm" phaseNames="{{ oil, gas, water }}" phaseMinVolumeFraction="{{ 0.2, 0.0, 0.0 }}" phaseRelPermExponent="{{ 4.0, 2.0, 1.0 }}" phaseRelPermMaxValue="{{ 1.0, 0.5, 1.0 }}"/>
    <BrooksCoreyCapillaryPressure name="cappres" phaseNames="{{ oil, gas, water }}" phaseMinVolumeFraction="{{ 0.2, 0.0, 0.0 }}" phaseCapPressureExponentInv="{{ 2.0, 2.0, 2.0 }}" phaseEntryPressure="{{ 0.0, 5.0e3, 0.0 }}" capPressureEpsilon="0.0004"/>
  </Constitutive>
  <FieldSpecifications>
    <HydrostaticEquilibrium name="rest" objectPath="ElementRegions/reservoir" datumElevation="-1000" datumPressure="1.0e7" initialPhaseName="oil" componentNames="{{ oil, gas, water }}"
      componentFractionVsElevationTableNames="{{ allOil, noGas, noWater }}" temperatureVsElevationTableName="warmth"/>
{sources.replace('component="0"', 'component="1"')}{held("x", 0, "xneg, xpos")}{held("y", 1, "yneg, ypos")}{held("z", 2, "zneg")}  </FieldSpecifications>
  <Functions>
    <TableFunction name="allOil" coordinates="{{ -3000, 0 }}" values="{{ 1.0, 1.0 }}"/>
    <TableFunction name="noGas" coordinates="{{ -3000, 0 }}" values="{{ 0.0, 0.0 }}"/>
    <TableFunction name="noWater" coordinates="{{ -3000, 0 }}" values="{{ 0.0, 0.0 }}"/>
    <TableFunction name="warmth" coordinates="{{ -3000, 0 }}" values="{{ 323.15, 323.15 }}"/>
  </Functions>
  <Tasks>
    <CompositionalMultiphaseStatistics name="stats_hm" flowSolverName="flow" logLevel="1" writeCSV="1"/>
    <MultiphasePoromechanicsInitialization name="weight" poromechanicsSolverName="both" logLevel="1"/>
  </Tasks>
  <Events minTime="-1e10" maxTime="{TIMES[-1] * YEAR + 86400:.10g}">
    <SoloEvent name="weigh" targetTime="-1e10" beginTime="-1e10" target="/Tasks/weight"/>
    <SoloEvent name="begin" targetTime="0" target="/Outputs/vtk"/>
{events.replace("/Tasks/stats", "/Tasks/stats_hm")}    <PeriodicEvent name="solve" beginTime="0" maxEventDt="{0.05 * YEAR:.10g}" target="/Solvers/both"/>
  </Events>
  <Outputs>
    <VTK name="vtk" plotFileRoot="hm_out" plotLevel="2"/>
  </Outputs>
""")


def properties(deck):
    """The properties of a deck in the units of GEOS. GEOS wants the thickness of brine to fall as gas dissolves, and that here hangs on the
    pressure alone, by 0.05 % per MPa: it is taken at the pressure of the reservoir."""
    text = deck.read_text()
    block = lambda key: [[float(x) for x in l.replace("/", " ").split()] for l in re.search(rf"^{key}\n(.*?)\n(?=[A-Z]+\n)", text, re.S | re.M).group(1).split("\n") if l.replace("/", " ").split()]
    brine, other, gas = block("DENSITY")[0]
    oil, thick = [], None
    for r in block("PVTO"):
        if len(r) == 4:
            oil.append((r[0], [r[1:]]))
        else:
            oil[-1][1].append(r)
    pairs = sorted((p, mu) for rs, branch in oil[:1] for p, b, mu in branch)
    thick = next(a[1] + (102.5 - a[0]) / (b[0] - a[0]) * (b[1] - a[1]) for a, b in zip(pairs, pairs[1:]) if a[0] <= 102.5 <= b[0]) * 1e-3
    rows = [f"# brine density {brine:.9g} kg/m3 and gas density {gas:.9g} kg/m3 at 15.56 degC and 1 atm; from the deck of tests/tools/flow_crosscheck.py", "# Rs[sm3/sm3] Pbub[Pa] Bo[m3/sm3] Visc[Pa.s], and below it Bo at higher pressures"]
    last = 0
    for k, (rs, branch) in enumerate(oil):
        if branch[0][1] <= last or branch[0][0] > 201:
            continue
        last = branch[0][1]
        for q, (p, b, mu) in enumerate(branch):
            rows.append((f"{rs:.9g} " if q == 0 else "  ") + f"{p * 1e5:.9g} {b:.9g} {thick * (1 - 1e-7 * k):.12g}")
    (HERE / "hm_oil.txt").write_text("\n".join(rows) + "\n")
    (HERE / "hm_gas.txt").write_text("\n".join(["# Pg[Pa] Bg[m3/sm3] Visc[Pa.s]"] + [f"{p * 1e5:.9g} {b:.9g} {mu * 1e-3:.9g}" for p, b, mu in block("PVDG")]) + "\n")
    (HERE / "hm_water.txt").write_text("# Pref[Pa] Bw[m3/sm3] Cp[1/Pa] Visc[Pa.s]: not used, there is no third fluid\n1e7 1 4e-10 0.0005\n")


def read(folder):
    import numpy as np
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy

    def pieces(root, what):
        """The unstructured grids of an output, by time in seconds."""
        r = {}
        times = {int(re.search(r"(\d+)\.vtm", d).group(1)): float(re.search(r'timestep="([^"]+)"', d).group(1)) for d in re.findall(r"<DataSet[^>]*>", (folder / f"{root}.pvd").read_text())}
        for p in sorted(glob.glob(str(folder / root / "**" / "*.vtu"), recursive=True)):
            step = next(int(q) for q in pathlib.Path(p).relative_to(folder / root).parts if q.isdigit())
            if what not in p:
                continue
            reader = vtk.vtkXMLUnstructuredGridReader()
            reader.SetFileName(p)
            reader.Update()
            r.setdefault(times[step], []).append(reader.GetOutput())
        return r

    def names(g):
        return [g.GetPointData().GetArrayName(k) for k in range(g.GetPointData().GetNumberOfArrays())], [g.GetCellData().GetArrayName(k) for k in range(g.GetCellData().GetNumberOfArrays())]

    def centres(g):
        f = vtk.vtkCellCenters()
        f.SetInputData(g)
        f.Update()
        return vtk_to_numpy(f.GetOutput().GetPoints().GetData())

    out = folder / "tables"
    out.mkdir(exist_ok=True)

    def table(name, head, rows):
        with open(out / name, "w", newline="") as f:
            w = csv.writer(f, delimiter=";", lineterminator="\n")  # the names of GEOS hold commas
            w.writerow(head)
            w.writerows([["%.8g" % x if isinstance(x, (float, np.floating)) else x for x in r] for r in rows])
        print(name, len(rows))

    for case in ("pvt_co2", "pvt_mix"):
        if (folder / f"{case}.txt").exists():
            head, rows = [], []
            for l in open(folder / f"{case}.txt"):
                if l.startswith("#"):
                    head.append(l.split("=", 1)[1].strip())
                elif l.strip():
                    rows.append([float(x) for x in l.split()])
            table(f"{case}.csv", head, rows)
    try:
        last = pieces("rock_out", "region")
        g = last[1.0][0]
        print("rock:", names(g))
        x, u = vtk_to_numpy(g.GetPoints().GetData()), vtk_to_numpy(g.GetPointData().GetArray("totalDisplacement"))
        table("rock_movement.csv", ["x_m", "y_m", "z_m", "ux_m", "uy_m", "uz_m"], [list(map(float, [*p, *v])) for p, v in zip(x, u) if abs(p[1]) < 1 and p[0] > -1])
        c, v = centres(g), vtk_to_numpy(g.GetCellData().GetArray("averageStress"))
        table("rock_stress.csv", ["x_m", "y_m", "z_m", "sxx_pa", "syy_pa", "szz_pa", "syz_pa", "sxz_pa", "sxy_pa"], [list(map(float, [*p, *q])) for p, q in zip(c, v) if 0 < p[1] < 250 and p[0] > 0])
    except Exception as e:
        print("rock failed:", repr(e))
    try:
        last = pieces("patch_out", "racture")
        g = last[1.0][0]
        print("patch:", names(g))
        c = centres(g)
        jump, pull = (vtk_to_numpy(g.GetCellData().GetArray(n)) for n in ("displacementJump", "traction"))
        table("patch.csv", ["x_m", "opening_m", "slip1_m", "slip2_m", "normal_pa", "shear1_pa", "shear2_pa"], sorted(list(map(float, [p[0], *a, *b])) for p, a, b in zip(c, jump, pull)))
    except Exception as e:
        print("patch failed:", repr(e))
    try:
        steps = pieces("flow_out", "region")
        first = None
        rows = []
        for step in sorted(steps):
            if step > (TIMES[-1] + 0.001) * YEAR:
                continue  # GEOS writes the end of the run too
            g = steps[step][0]
            if first is None:
                print("flow:", names(g))
            c, p, s = centres(g), vtk_to_numpy(g.GetCellData().GetArray("pressure")), vtk_to_numpy(g.GetCellData().GetArray("phaseVolumeFraction"))
            if first is None:
                first = p
                continue
            on = np.abs(c[:, 1]) < 1
            for q in np.where(on & (c[:, 0] > -1))[0]:
                rows.append([round(step / YEAR, 4), float(c[q, 0]), float(c[q, 2]), float(p[q] - first[q]), float(s[q, 0])])
        table("flow_section.csv", ["time_yr", "x_m", "z_m", "rise_pa", "gas_saturation"], rows)
        with open(glob.glob(str(folder / "stats" / "*.csv"))[0]) as f:
            lines = [{k.strip(): v for k, v in l.items()} for l in csv.DictReader(f)]
        held = lambda l, phase: float(l[f"Component mass (component 0 / phase {phase}) [kg]"])
        # GEOS writes the end of the step that follows as the time; the state is that of the time asked for
        table("flow_masses.csv", ["time_yr", "free_kg", "dissolved_kg"], [[t, held(l, 0), held(l, 1)] for t, l in zip(TIMES, [l for l in lines if l["Set"].strip() == "Selected sets"], strict=True)])
    except Exception as e:
        print("flow failed:", repr(e))
    try:
        steps, burden = pieces("hm_out", "reservoir"), pieces("hm_out", "burden")
        first, section, movement, change = None, [], [], []
        for step in sorted(steps):
            if step < 0 or step > (TIMES[-1] + 0.001) * YEAR:
                continue
            g, h = steps[step], burden[step]  # as many pieces as processes
            if first is None:
                print("hm:", names(g[0]), names(h[0]), len(g))
            cells = lambda grids, name: np.concatenate([vtk_to_numpy(q.GetCellData().GetArray(name)) for q in grids])
            c, p, s, d = np.concatenate([centres(q) for q in g]), cells(g, "pressure"), cells(g, "phaseVolumeFraction"), np.concatenate([centres(q) for q in h])
            pull, around = cells(g, "averageStress"), cells(h, "averageStress")
            if first is None:
                first = p, pull, around
                continue
            t = round(step / YEAR, 4)
            for q in np.where((np.abs(c[:, 1]) < 1) & (c[:, 0] > -1))[0]:
                section.append([t, float(c[q, 0]), float(c[q, 2]), float(p[q] - first[0][q]), float(s[q, 1])])
            seen = set()
            for grid in (*g, *h):
                x, u = vtk_to_numpy(grid.GetPoints().GetData()), vtk_to_numpy(grid.GetPointData().GetArray("totalDisplacement"))
                for a, v in zip(x, u):
                    key = (round(float(a[0]), 2), round(float(a[2]), 2))
                    if a[0] > 0 and 0 < a[1] < 12 and key[1] in (0, -1000, -1050) and key not in seen:
                        seen.add(key)
                        movement.append([t, *key, float(v[0]), float(v[2])])
            if t in (2.0, 10.0):
                for m, now, before in ((c, pull, first[1]), (d, around, first[2])):
                    for q in np.where((np.abs(m[:, 1]) < 1) & (m[:, 0] > -1))[0]:
                        change.append([t, float(m[q, 0]), float(m[q, 2]), *map(float, (now[q] - before[q])[:3])])
        table("hm_section.csv", ["time_yr", "x_m", "z_m", "rise_pa", "gas_saturation"], section)
        table("hm_movement.csv", ["time_yr", "x_m", "z_m", "ux_m", "uz_m"], sorted(movement))
        table("hm_stress.csv", ["time_yr", "x_m", "z_m", "effective_sxx_pa", "effective_syy_pa", "effective_szz_pa"], sorted(change))
        with open(glob.glob(str(folder / "stats_hm" / "*.csv"))[0]) as f:
            lines = [{k.strip(): v for k, v in l.items()} for l in csv.DictReader(f)]
        held = lambda l, phase: float(l[f"Component mass (component 1 / phase {phase}) [kg]"])
        table("hm_masses.csv", ["time_yr", "free_kg", "dissolved_kg"], [[t, held(l, 1), held(l, 0)] for t, l in zip(TIMES, [l for l in lines if l["Set"].strip() == "Selected sets"], strict=True)])
    except Exception as e:
        print("hm failed:", repr(e))


if __name__ == "__main__":
    {"write": write, "read": read, "properties": properties}[sys.argv[1]](pathlib.Path(sys.argv[2]))
