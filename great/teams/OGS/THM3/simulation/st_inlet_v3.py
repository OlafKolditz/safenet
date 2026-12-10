"""Spec v3 (Eq. 4) energy-consistent inlet heat source at the centre node (OGS Python nodal source term):
   Q_T = Q_m(t) c_w (T_in - T_w)   [W per m thickness]
Q_m(t): 0 before 2000 s, linear to Q_m0 = 999.1 * 8.333e-9 kg/s per m at 2020 s, then constant.
The injected mass itself enters through the pressure source term at the resident temperature T_w;
this term adds the enthalpy difference between the injected (15 degC) and the resident water."""
try:
    import ogs.callbacks as OpenGeoSys      # OGS from the Python wheel
except ImportError:
    import OpenGeoSys                       # OGS binary built with OGS_USE_PYTHON

Q2D = 0.1e-6 / 60.0 / 0.2           # m3/s per m
QM0 = 999.1 * Q2D                   # kg/s per m
C_W = 4189.0                        # J/(kg K), IF97 at 15 degC, 1 atm
T_IN = 288.15                       # K
T0, T1 = 2000.0, 2020.0


def qm(t):
    if t <= T0:
        return 0.0
    if t < T1:
        return QM0 * (t - T0) / (T1 - T0)
    return QM0


class InletHeat(OpenGeoSys.SourceTerm):
    def getFlux(self, t, coords, primary_vars):
        T_w = primary_vars[0]                       # process variable order: T, p, u_x, u_y
        a = qm(t) * C_W
        # Jacobian entry set to zero on purpose: with dflux = -a the OGS 6.5.9 Newton iteration converged only
        # linearly (factor 0.7-0.8, no convergence in 20 iterations), with dflux = 0 in 2-3 iterations.
        # The term is small against the conductive stiffness (a = Q_m c_w = 0.035 W/(K m) << lambda ~ 2.5 W/(K m)),
        # so the fixed-point update of this term converges to machine precision within the Newton loop.
        return (a * (T_IN - T_w), [0.0] * len(primary_vars))


inlet_heat = InletHeat()
