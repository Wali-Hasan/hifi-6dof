# The simulator works in SI and radians. These convert at the edges only.
export FT, SLUG, LBF, KT, SLUGFT2, FTLBF, DEG

const FT = 0.3048                      # m per ft
const LBF = 4.4482216152605            # N per lbf
const SLUG = LBF / FT                  # kg per slug
const KT = 1852 / 3600                 # m/s per knot
const SLUGFT2 = SLUG * FT^2            # kg m^2 per slug ft^2
const FTLBF = LBF * FT                 # N m per ft lbf
const DEG = pi / 180                   # rad per deg
