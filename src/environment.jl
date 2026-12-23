# Earth shape, rotation, gravitation, atmosphere and wind.
export Earth, WGS84, ROUND_FIXED, ROUND_ROTATING, Environment, geodetic_to_ecef, ecef_to_geodetic,
       gravitation, atmosphere, no_wind, AirState

struct Earth
    a::Float64       # equatorial radius, m
    e2::Float64      # first eccentricity squared
    omega::Float64   # rotation rate, rad/s
    mu::Float64      # gravitational parameter, m^3/s^2
    J2::Float64
end

const WGS84 = Earth(6378137.0, 0.00669437999014, 7.292115e-5, 3.986004418e14, 1.08262982e-3)
# Round Earth of NASA cases 4 and 5: a sphere with the surface area of WGS-84, no J2.
const ROUND_FIXED = Earth(6371007.1809, 0.0, 0.0, 3.986004418e14, 0.0)
const ROUND_ROTATING = Earth(6371007.1809, 0.0, 7.292115e-5, 3.986004418e14, 0.0)

@inline no_wind(alt, t) = SVector(0.0, 0.0, 0.0)

"""
Environment(earth; wind, atmosphere). `wind(alt_m, t)` returns the air velocity over the ground in
NED, m/s. `atmosphere(alt_m, t)` returns an AirState and defaults to the US 1976 standard day.
"""
struct Environment{W,A}
    earth::Earth
    wind::W
    atmosphere::A
end
Environment(earth::Earth = WGS84; wind = no_wind, atmosphere = standard_day) =
    Environment(earth, wind, atmosphere)

@inline standard_day(alt, t) = atmosphere(alt)

@inline function geodetic_to_ecef(e::Earth, lat, lon, h)
    sl, cl = sincos(lat); so, co = sincos(lon)
    N = e.a / sqrt(1 - e.e2 * sl^2)
    SVector((N + h) * cl * co, (N + h) * cl * so, (N * (1 - e.e2) + h) * sl)
end

"Latitude, longitude (rad) and height (m). Newton steps on Bowring's reduced latitude, good to under a micron near Earth."
@inline function ecef_to_geodetic(e::Earth, r)
    p = hypot(r[1], r[2])
    lon = atan(r[2], r[1])
    b = e.a * sqrt(1 - e.e2)
    ep2 = e.e2 / (1 - e.e2)
    beta = atan(r[3] * e.a, p * b)
    lat = 0.0
    for _ in 1:3
        sb, cb = sincos(beta)
        lat = atan(r[3] + ep2 * b * sb^3, p - e.e2 * e.a * cb^3)
        beta = atan(sqrt(1 - e.e2) * sin(lat), cos(lat))
    end
    sl, cl = sincos(lat)
    N = e.a / sqrt(1 - e.e2 * sl^2)
    h = p * cl + r[3] * sl - e.a^2 / N
    SVector(lat, lon, h)
end

"Rotation matrix from ECEF to NED."
@inline function ecef_to_ned(lat, lon)
    sl, cl = sincos(lat); so, co = sincos(lon)
    SMatrix{3,3}(-sl*co, -so, -cl*co, -sl*so, co, -cl*so, cl, 0.0, -sl)
end

"Gravitational acceleration (no centrifugal term) at r, in the frame r is given in."
@inline function gravitation(e::Earth, r)
    r2 = r[1]^2 + r[2]^2 + r[3]^2
    rm = sqrt(r2)
    k = -e.mu / (r2 * rm)
    j = 1.5 * e.J2 * e.a^2 / r2
    z2 = 5 * r[3]^2 / r2
    SVector(k * r[1] * (1 + j * (1 - z2)), k * r[2] * (1 + j * (1 - z2)), k * r[3] * (1 + j * (3 - z2)))
end

struct AirState
    T::Float64     # K
    p::Float64     # Pa
    rho::Float64   # kg/m^3
    a::Float64     # speed of sound, m/s
end

# US Standard Atmosphere 1976, geopotential layers up to 84.852 km.
const US76_H = (0.0, 11000.0, 20000.0, 32000.0, 47000.0, 51000.0, 71000.0)
const US76_T = (288.15, 216.65, 216.65, 228.65, 270.65, 270.65, 214.65)
const US76_L = (-0.0065, 0.0, 0.001, 0.0028, 0.0, -0.0028, -0.002)
const US76_P = (101325.0, 22632.0639734629, 5474.88866967777, 868.018684755228,
                110.906305554966, 66.9388731186873, 3.95642042804073)
const US76_R0 = 6356766.0
const GAS_R = 8314.32 / 28.9644
const US76_G0 = 9.80665

"US Standard Atmosphere 1976 at geometric altitude h (m). Held at the top layer lapse above 86 km."
@inline function atmosphere(h)
    H = US76_R0 * h / (US76_R0 + h)
    i = 1
    @inbounds while i < 7 && H >= US76_H[i+1]
        i += 1
    end
    @inbounds begin
        dH = H - US76_H[i]; L = US76_L[i]; Tb = US76_T[i]
        T = max(Tb + L * dH, 150.0)
        p = L == 0 ? US76_P[i] * exp(-US76_G0 * dH / (GAS_R * Tb)) :
                     US76_P[i] * (Tb / T)^(US76_G0 / (GAS_R * L))
    end
    AirState(T, p, p / (GAS_R * T), sqrt(1.4 * GAS_R * T))
end
