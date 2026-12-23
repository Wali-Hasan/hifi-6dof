using Hifi6DOF, StaticArrays, LinearAlgebra, DelimitedFiles
const D="data/nasa/cases/Atmospheric_checkcases"
struct Ball<:Vehicle; mp::MassProps; S::Float64; CD::Float64; end
Hifi6DOF.massprops(b::Ball,t)=b.mp
Hifi6DOF.loads(b::Ball,u,fc,t)=(fc.V>1e-9 ? -fc.qbar*b.S*b.CD*fc.v_air_b/fc.V : zero(fc.v_air_b), zero(fc.v_air_b))
struct Brick<:Vehicle; mp::MassProps; S::Float64;b::Float64;c::Float64;d::Float64;end
Hifi6DOF.massprops(b::Brick,t)=b.mp
function Hifi6DOF.loads(k::Brick,u,fc,t)
  w=fc.omega_n; V=max(fc.V,1e-9); q=fc.qbar*k.S*k.d
  (zero(w), SVector(-q*k.b*w[1]*k.b/2V, -q*k.c*w[2]*k.c/2V, -q*k.b*w[3]*k.b/2V))
end
ball(CD)=Ball(MassProps(1.0*SLUG, SMatrix{3,3}(Diagonal(SVector(3.6,3.6,3.6)*SLUGFT2))),0.1963495*FT^2,CD)
Jb=SMatrix{3,3}(Diagonal(SVector(0.00189422,0.006211019,0.007194665)*SLUGFT2))
brick(d)=Brick(MassProps(0.155404754SLUG,Jb),0.22222FT^2,0.33333FT,0.66667FT,d)
function cmp(name,veh,env,x0,sims)
  tr=simulate(veh,env,x0;dt=0.005,tf=30.0,save_every=20)
  get(tr,i)=(f=tr.fc[i]; Dict("altitudeMsl_ft"=>f.alt/FT,"latitude_deg"=>f.lat/DEG,"longitude_deg"=>f.lon/DEG,"feVelocity_ft_s_X"=>f.v_ned[1]/FT,"feVelocity_ft_s_Y"=>f.v_ned[2]/FT,"feVelocity_ft_s_Z"=>f.v_ned[3]/FT,"eulerAngle_deg_Roll"=>f.euler[1]/DEG,"eulerAngle_deg_Pitch"=>f.euler[2]/DEG,"eulerAngle_deg_Yaw"=>f.euler[3]/DEG,"bodyAngularRateWrtEi_deg_s_Roll"=>f.omega_i[1]/DEG,"localGravity_ft_s2"=>norm(f.g)/FT,"airDensity_slug_ft3"=>f.air.rho/(SLUG/FT^3)))
  for s in sims
    f=only(filter(contains("sim_0$s"),readdir(joinpath(D,name),join=true)))
    A,h=readdlm(f,',',header=true); h=vec(strip.(string.(h)))
    println(name," sim$s")
    for k in sort(collect(keys(get(tr,1))))
      j=findfirst(==(k),h); j===nothing && continue
      m=0.0
      for i in eachindex(tr.t)
        r=argmin(abs.(Float64.(A[:,1]).-tr.t[i])); abs(A[r,1]-tr.t[i])<1e-6 || continue
        d=abs(get(tr,i)[k]-A[r,j]); k=="eulerAngle_deg_Yaw"||k=="eulerAngle_deg_Roll" ? (d=min(d,abs(360-d))) : 0; m=max(m,d)
      end
      println("   ",rpad(k,36),m, "   final ",get(tr,length(tr.t))[k],"  ref ",A[end,j])
    end
  end
end
E0=Environment(WGS84)
cmp("Atmos_01_DroppedSphere",ball(0.0),E0,initial_state(E0;alt=30000FT,omega_n=SVector(-0.004178073,0,0)DEG),[2,4])
w=SVector(9.995821927,20.,30.)DEG
cmp("Atmos_02_TumblingBrickNoDamping",brick(0.),E0,initial_state(E0;alt=30000FT,omega_n=w),[2,4])
cmp("Atmos_03_TumblingBrickDamping",brick(1.),E0,initial_state(E0;alt=30000FT,omega_n=w),[2,4])
cmp("Atmos_09_EastwardCannonball",ball(0.1),E0,initial_state(E0;v_ned=SVector(0,1000.,-1000.)FT,euler=SVector(0,0,90DEG)),[2,4])
b=ball(.1);x=initial_state(E0;alt=100.0,v_ned=SVector(10.,0,0));step_rk4(b,E0,x,nothing,0.,.01)
f(b,E,x)=(for i in 1:1000; x=step_rk4(b,E,x,nothing,0.,.01);end;x)
f(b,E0,x); println("allocs ",@allocated(f(b,E0,x)),"  ns/step ",1e6*@elapsed(f(b,E0,x)))
