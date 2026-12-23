using Test, Hifi6DOF, EzXML

module DmlModels
    using Hifi6DOF
    const DIR = joinpath(@__DIR__, "..", "data", "nasa", "models")
    const F16DIR = joinpath(DIR, "F16", "F16_package", "F16_S119_source")
    @daveml aero joinpath(F16DIR, "F16_aero.dml")
    @daveml prop joinpath(F16DIR, "F16_prop.dml")
    @daveml inertia joinpath(F16DIR, "F16_inertia.dml")
    @daveml control joinpath(F16DIR, "F16_control.dml")
    @daveml gnc joinpath(F16DIR, "F16_gnc.dml")
    @daveml brick_aero joinpath(DIR, "brick_aero.dml")
    @daveml brick_inertia joinpath(DIR, "brick_inertia.dml")
    @daveml ball_aero joinpath(DIR, "cannonball_aero.dml")
    @daveml ball_inertia joinpath(DIR, "cannonball_inertia.dml")
end

# NASA's static shots: (name, inputs, [(output, value, tolerance)])
function static_shots(path)
    kids(n, tag) = [c for c in eachelement(n) if nodename(c) == tag]
    kid(n, tag) = only(kids(n, tag))
    text(n, tag) = strip(nodecontent(kid(n, tag)))
    check = kid(root(readxml(path)), "checkData")
    map(kids(check, "staticShot")) do shot
        ins = kids(kid(shot, "checkInputs"), "signal")
        inputs = NamedTuple(Symbol(text(s, "signalName")) => parse(Float64, text(s, "signalValue")) for s in ins)
        outs = [(Symbol(text(s, "signalName")), parse(Float64, text(s, "signalValue")),
                 parse(Float64, text(s, "tol"))) for s in kids(kid(shot, "checkOutputs"), "signal")]
        (shot["name"], inputs, outs)
    end
end

allocs(f::F, x) where {F} = (f(x); @allocated f(x))

@testset "NASA check data: $file" for (file, model, count) in
        (("F16_aero.dml", DmlModels.aero, 16), ("F16_prop.dml", DmlModels.prop, 9))
    shots = static_shots(joinpath(DmlModels.F16DIR, file))
    @test length(shots) == count
    for (name, inputs, outs) in shots
        @testset "$name" begin
            y = model(inputs)
            @test length(outs) == length(y)
            for (key, value, tol) in outs
                @test abs(y[key] - value) <= tol
            end
        end
    end
    @test allocs(model, shots[end][2]) == 0
    @test @inferred(model(shots[1][2])) isa NamedTuple
end

@testset "point lists of different length are refused" begin
    mktempdir() do dir
        file = joinpath(dir, "bad.dml")
        write(file, """<DAVEfunc xmlns="http://daveml.org/2010/DAVEML">
          <variableDef name="x" varID="x" units="nd"><isInput/></variableDef>
          <variableDef name="y" varID="y" units="nd"><isOutput/></variableDef>
          <function name="f"><independentVarPts varID="x">0, 1, 3</independentVarPts>
          <dependentVarPts varID="y">5, 6</dependentVarPts></function></DAVEfunc>""")
        @test_throws "differ in length" daveml_expr(:bad, file)
        write(file, replace(read(file, String), "5, 6" => "5, 6, 8"))
        @test daveml_expr(:good, file) isa Expr
    end
end

@testset "inertia and simple models" begin
    m = DmlModels.inertia((vrsPositionOfCM = 25.0,))
    @test m.bodyPositionOfCmWrtMrc_X ≈ 0.01 * 11.32 * 10
    @test m.bodyProductOfInertia_ZX == 982.0
    @test m.totalMass == 637.1595
    @test DmlModels.inertia().bodyPositionOfCmWrtMrc_X == 0.0          # initialValue 35
    @test DmlModels.ball_aero().totalCoefficientOfDrag == 0.1
    @test DmlModels.ball_inertia().totalMass > 0
    b = DmlModels.brick_aero((trueAirspeed = 100.0, bodyAngularRate_Roll = 1.0,
                              bodyAngularRate_Pitch = 0.0, bodyAngularRate_Yaw = 0.0))
    @test b.aeroBodyMomentCoefficient_Roll ≈ -1.0 * 0.33333 / 200.0
    @test_throws ArgumentError DmlModels.brick_aero()                  # inputs with no initialValue
    @test_throws ArgumentError DmlModels.inertia((vrsPositionOfCm = 25.0,))
end

# trim sensors from the control file's own design point
const SENS = (altitudeMsl = 10013.0, equivalentAirspeed = 287.8088596053291,
              angleOfAttack = 2.653813535191715, angleOfSideslip = 0.0, eulerAngle_Roll = 0.0,
              eulerAngle_Pitch = 2.653813535191715, eulerAngle_Yaw = 45.0, bodyAngularRate_Roll = 0.0,
              bodyAngularRate_Pitch = 0.0, bodyAngularRate_Yaw = 0.0, pilotControl_throttle = 0.0,
              pilotControl_long = 0.0, pilotControl_lat = 0.0, pilotControl_yaw = 0.0,
              stabilityAugmentationOn_disc = 0.0)
const AP = merge(SENS, (autopilotOn_disc = 1.0, equivalentAirspeedCommand = 287.8088596053291,
                        altitudeMslCommand = 10013.0, lateralDeviationError = 0.0,
                        trueBaseCourseCommand = 45.0))

@testset "control law by hand" begin
    y = DmlModels.control(AP)
    @test y.elevatorDeflection ≈ -25 * 0.1296382327486013
    @test y.aileronDeflection ≈ 0 atol = 1e-12
    @test y.rudderDeflection ≈ 0 atol = 1e-12
    @test y.powerLeverAngle ≈ 13.90191130965607

    # 40 ft low: pitch command +2 deg, so the pitch error is -2 deg
    y = DmlModels.control(merge(AP, (altitudeMslCommand = 10053.0,)))
    @test y.elevatorDeflection == -25.0                                # stick clamped at 1
    @test y.powerLeverAngle ≈ 100 * (0.1390191130965607 + 2 * 0.208744369535208)

    # heading 1 deg right of course: bank command -10 deg, roll error +10 deg
    y = DmlModels.control(merge(AP, (eulerAngle_Yaw = 46.0,)))
    lat = -(3.078043941515770 * 10); dir = -(-0.705817452754520 * 10)
    ail = -21.5 * clamp(lat, -1, 1)
    @test y.aileronDeflection ≈ ail
    @test y.rudderDeflection ≈ -30 * clamp(dir, -1, 1) + 0.008 * ail

    # angle wrap: psi -179 against course 179 is +2 deg
    a = DmlModels.control(merge(AP, (eulerAngle_Yaw = -179.0, trueBaseCourseCommand = 179.0)))
    b = DmlModels.control(merge(AP, (eulerAngle_Yaw = 47.0,)))
    @test a.aileronDeflection ≈ b.aileronDeflection

    # autopilot and SAS off: stick passes through
    off = merge(AP, (autopilotOn_disc = 0.0, pilotControl_long = 0.1, angleOfAttack = 9.0))
    @test DmlModels.control(off).elevatorDeflection ≈ -25 * (0.1296382327486013 + 0.1)
    @test allocs(DmlModels.control, AP) == 0
end

@testset "guidance by hand" begin
    base = merge(SENS, (autopilotOn_disc = 1.0, equivalentAirspeedCommand = 287.8088596053291,
                        altitudeMslCommand = 10013.0, selectCircumnavigator_disc = 0.0))
    R = 3 * 6076.12
    # 3 nmi due east of the equator / date line point, heading north: on the circle and on course
    east = -180 + 3 * 6076.12 / (60 * 6076.12)
    y = DmlModels.gnc(merge(base, (geLatitude = 0.0, geLongitude = east, eulerAngle_Yaw = 0.0)))
    @test y.aileronDeflection ≈ 0 atol = 1e-6
    @test y.elevatorDeflection ≈ -25 * 0.1296382327486013
    # due north of it, the course is west. The file uses pi = 3.14159265, hence the looser tolerance.
    y = DmlModels.gnc(merge(base, (geLatitude = 0.05, geLongitude = 180.0, eulerAngle_Yaw = -90.0)))
    @test y.aileronDeflection ≈ 0 atol = 1e-4
    # 3 nmi from the North Pole, heading east: on course
    y = DmlModels.gnc(merge(base, (selectCircumnavigator_disc = 1.0, geLatitude = 90 - R / (60 * 6076.12),
                                   geLongitude = 0.0, eulerAngle_Yaw = 90.0)))
    @test y.aileronDeflection ≈ 0 atol = 1e-6
    @test allocs(DmlModels.gnc, merge(base, (geLatitude = 0.0, geLongitude = east))) == 0
end
