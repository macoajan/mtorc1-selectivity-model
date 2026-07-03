"""
mtorc1_model.py — ODE bicompartimental de activación selectiva de mTORC1
(músculo caquéctico vs tumor mCRC KRAS G13D) en caquexia.

Fase 1 del diseño multimodal (ver model_architecture.md).
Modelo generador de hipótesis, NO predictor cuantitativo ni guía clínica.

Estados (11):
    0 Leu  leucina plasmática        6 S    síntesis proteica miofibrilar
    1 Ins  insulina plasmática       7 Q    masa proteica muscular (proxy)
    2 Glc  glucosa plasmática        8 T    mTORC1 tumoral
    3 M    mTORC1 muscular           9 G    flujo glucolítico tumoral (Warburg)
    4 A    AMPK muscular            10 Lac  lactato
    5 (reservado)                   11 P    proliferación tumoral (proxy)

Nota: índice 5 se omite; el vector de estado tiene 11 componentes en el orden
[Leu, Ins, Glc, M, A, S, Q, T, G, Lac, P].
"""
from __future__ import annotations
import numpy as np
from dataclasses import dataclass, field, asdict
from scipy.integrate import solve_ivp

STATE_NAMES = ["Leu", "Ins", "Glc", "M", "A", "S", "Q", "T", "G", "Lac", "P"]
IDX = {n: i for i, n in enumerate(STATE_NAMES)}


_trapz = getattr(np, "trapezoid", getattr(np, "trapz", None))


def hill(x, K, n):
    """Función de Hill; robusta a x<0 (se satura a 0)."""
    x = np.maximum(x, 0.0)
    xn = x ** n
    return xn / (xn + K ** n)


def _smooth_window(t, starts, dur, eps=0.15):
    """Suma de ventanas rectangulares suavizadas [t0, t0+dur] con bordes sigmoides."""
    e = 0.0
    for t0 in starts:
        up = 1.0 / (1.0 + np.exp(-np.clip((t - t0) / eps, -50, 50)))
        dn = 1.0 / (1.0 + np.exp(-np.clip(((t0 + dur) - t) / eps, -50, 50)))
        e += up * dn
    return float(np.clip(e, 0.0, 1.0))


@dataclass
class Params:
    # --- resistencia anabólica / inflamación (P1, sólida) ---
    beta_phi: float = 1.5      # fuerza de resistencia anabólica
    phi: float = 0.6           # tono inflamatorio [0-1]
    delta: float = 0.8         # sensibilidad de degradación a inflamación
    # --- palanca de ejercicio en músculo (L1: P2, sólida-media) ---
    gamma: float = 0.8         # ganancia mecánica del ejercicio (CRÍTICO)
    tau_win: float = 3.0       # duración de la ventana post-ejercicio, h (CRÍTICO)
    rho: float = 0.5           # co-activación AMPK por ejercicio
    # --- tumor G13D (L2: P4, hipótesis central) ---
    F_G13D: float = 0.5        # piso oncogénico constitutivo de mTORC1 (DECISIVO)
    d: float = 0.4             # grado de desacople nutriente [0-1] (HIPÓTESIS)
    theta: float = 0.0         # exposición diferencial ejercicio→tumor (L3, signo incierto)
    a_G13D: float = 0.4        # amplificador Warburg
    MCT4: float = 1.3          # export de lactato (MCT4↑ en G13D)
    # --- pesos de señal a mTORC1 (canónico, compartido) ---
    w_L: float = 0.6           # leucina→mTORC1
    w_I: float = 0.4           # insulina→mTORC1
    K_L: float = 0.6           # Hill leucina
    K_I: float = 0.5           # Hill insulina
    # --- constantes músculo (calibradas: basal cuasi-estacionario, cinética de masa lenta) ---
    k_M: float = 1.4; k_Md: float = 0.45; k_Mi: float = 0.30
    k_A: float = 1.0; k_Ad: float = 0.9; K_Aglc: float = 0.5
    k_S: float = 1.0; k_Sd: float = 0.7; K_M: float = 0.5
    k_QS: float = 0.04056    # acoplamiento síntesis→masa (calibrado para Q0≈1)
    k_deg: float = 0.010     # recambio proteico basal (vida media ~2 días)
    # --- constantes tumor ---
    k_T: float = 1.0; k_Td: float = 0.8; K_T: float = 0.5
    k_G: float = 1.0; k_Gd: float = 0.8; K_G: float = 0.5
    k_lac: float = 1.0; k_lacc: float = 1.0
    k_P: float = 0.5; k_Pd: float = 0.4
    # --- pools sistémicos ---
    k_leuc: float = 1.2; k_insc: float = 1.5; k_glcc: float = 0.8
    k_ins_g: float = 1.0; K_glc: float = 0.6; k_glut4: float = 0.6
    Leu_base: float = 0.3; Ins_base: float = 0.2
    # --- terapia simulada (rapamicina): multiplicadores ---
    rapa_M: float = 1.0; rapa_T: float = 1.0


@dataclass
class Protocol:
    """Define las entradas exógenas u(t): pulsos e ingesta y sesiones de ejercicio."""
    name: str = "protocol"
    meal_times: list = field(default_factory=list)   # h de comidas/pulsos
    leu_dose: float = 1.0                             # amplitud pulso leucina
    glc_dose: float = 1.0                             # amplitud carbohidrato
    ins_bolus: float = 0.0                            # bolo insulina exógena extra
    pulse_width: float = 0.5                          # anchura del pulso (h)
    exercise_times: list = field(default_factory=list)  # h de sesiones de fuerza
    carb_restricted: bool = False                     # fondo de restricción glucídica
    horizon: float = 72.0                             # h totales

    def u_leu(self, t):
        return self.leu_dose * self._pulses(t, self.meal_times)

    def u_glc(self, t):
        scale = 0.25 if self.carb_restricted else 1.0
        return scale * self.glc_dose * self._pulses(t, self.meal_times)

    def u_ins(self, t):
        return self.ins_bolus * self._pulses(t, self.meal_times)

    def _pulses(self, t, times):
        w = self.pulse_width
        return sum(np.exp(-((t - tm) ** 2) / (2 * w ** 2)) for tm in times)

    def E(self, t, p: Params):
        return _smooth_window(t, self.exercise_times, p.tau_win)


def rhs(t, y, p: Params, proto: Protocol):
    Leu, Ins, Glc, M, A, S, Q, T, G, Lac, P = y
    E = proto.E(t, p)

    # nutrient drive to mTORC1 (shared signal shape)
    nut = p.w_L * hill(Leu, p.K_L, 2) + p.w_I * hill(Ins, p.K_I, 2)
    Phi = 1.0 / (1.0 + p.beta_phi * p.phi)           # anabolic resistance factor (P1)

    # --- systemic pools ---
    M_upt = p.k_glut4 * Glc * (0.3 + 0.7 * E)         # exercise-enhanced muscle glucose uptake
    dLeu = proto.u_leu(t) - p.k_leuc * (Leu - p.Leu_base)
    dGlc = proto.u_glc(t) - p.k_glcc * Glc - M_upt
    dIns = p.k_ins_g * hill(Glc, p.K_glc, 2) + proto.u_ins(t) - p.k_insc * (Ins - p.Ins_base)

    # --- muscle (L1 lever: gamma*E amplifies nutrient response locally) ---
    dA = p.k_A * hill(1.0 - Glc, p.K_Aglc, 2) * (1 + p.rho * E) - p.k_Ad * A
    drive_m = Phi * nut * (1 + p.gamma * E)
    dM = p.rapa_M * p.k_M * drive_m - p.k_Mi * A * M - p.k_Md * M
    dS = p.k_S * hill(M, p.K_M, 3) - p.k_Sd * S
    dQ = p.k_QS * S - p.k_deg * (1 + p.delta * p.phi) * Q

    # --- tumor G13D (L2: constitutive floor + partial nutrient decoupling) ---
    drive_t = p.F_G13D + (1 - p.d) * nut * (1 + p.theta * E)
    dT = p.rapa_T * p.k_T * drive_t - p.k_Td * T
    dG = p.k_G * hill(T, p.K_T, 2) * (1 + p.a_G13D) - p.k_Gd * G
    dLac = p.k_lac * G * p.MCT4 - p.k_lacc * Lac
    dP = p.k_P * hill(T, p.K_T, 2) * hill(G, p.K_G, 2) - p.k_Pd * P

    return [dLeu, dIns, dGlc, dM, dA, dS, dQ, dT, dG, dLac, dP]


def initial_state(p: Params):
    """Estado basal caquéctico: músculo en valle, tumor con piso oncogénico."""
    M0 = 0.35                       # mTORC1 muscular deprimido (caquexia)
    A0 = 0.5
    S0 = p.k_S * hill(M0, p.K_M, 3) / p.k_Sd
    # masa en cuasi-equilibrio con el balance síntesis/degradación basal (Q≈1)
    Q0 = p.k_QS * S0 / (p.k_deg * (1 + p.delta * p.phi))
    T0 = p.rapa_T * p.k_T * (p.F_G13D + (1 - p.d) * 0.15) / p.k_Td   # tumor cerca de su piso
    G0 = p.k_G * hill(T0, p.K_T, 2) * (1 + p.a_G13D) / p.k_Gd
    Lac0 = p.k_lac * G0 * p.MCT4 / p.k_lacc
    P0 = p.k_P * hill(T0, p.K_T, 2) * hill(G0, p.K_G, 2) / p.k_Pd
    return [p.Leu_base, p.Ins_base, 0.5, M0, A0, S0, Q0, T0, G0, Lac0, P0]


def simulate(p: Params, proto: Protocol, dt: float = 0.05):
    t_eval = np.arange(0, proto.horizon + dt, dt)
    y0 = initial_state(p)
    sol = solve_ivp(rhs, (0, proto.horizon), y0, args=(p, proto),
                    t_eval=t_eval, method="LSODA", rtol=1e-6, atol=1e-8, max_step=0.25)
    out = {"t": sol.t, "success": sol.success}
    for i, n in enumerate(STATE_NAMES):
        out[n] = sol.y[i]
    return out


def selectivity_index(sim):
    """ISA = ∫ S dt / ∫ (T·G) dt  — impulso anabólico muscular / impulso pro-tumoral."""
    t = sim["t"]
    num = _trapz(sim["S"], t)
    den = _trapz(sim["T"] * sim["G"], t)
    return num / den if den > 0 else np.nan


def auc(sim, name):
    return float(_trapz(sim[name], sim["t"]))
