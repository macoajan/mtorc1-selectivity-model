"""
mtorc1_reform.py — Doble reformulación del modelo de selectividad mTORC1
tras el hallazgo de novedad (PMID 40437561): el tumor CRC KRAS-mutante puede
ser LEUCINA-ÁVIDO (acumula BCAA → mTORC1), no leucina-desacoplado.

Reformulación A — 'leu_avid': el tumor responde a la leucina sistémica
    (término de avidez). Test: ¿el timing de un pulso corto todavía da
    selectividad, o el pulso alimenta también al tumor?

Reformulación B — 'hmb': suplementación con β-hidroxi-β-metilbutirato (HMB),
    metabolito de leucina que (i) da señal anabólica al músculo (mTORC1 +
    anti-catabólico) pero (ii) NO es un sustrato BCAA que el tumor acumule,
    de modo que el tumor no lo 've'. Selectividad por diferencia de sustrato.

Estado extendido (12): [Leu, Ins, Glc, M, A, S, Q, T, G, Lac, P, HMB].
Evidencia HMB: PMID 42124050 (MPS aguda, ancianos), 41683256 (transcriptoma
muscular), 41502437 (rescata músculo en ratón con tumor sin cambiar peso).
Modelo generador de hipótesis; no es guía clínica.
"""
from __future__ import annotations
import numpy as np
from dataclasses import dataclass, field
from scipy.integrate import solve_ivp
from mtorc1_model import hill, _smooth_window, _trapz

STATE_NAMES2 = ["Leu","Ins","Glc","M","A","S","Q","T","G","Lac","P","HMB"]
IDX2 = {n:i for i,n in enumerate(STATE_NAMES2)}


@dataclass
class Params2:
    # resistencia anabólica / inflamación
    beta_phi: float = 1.5; phi: float = 0.6; delta: float = 0.8
    # palanca ejercicio
    gamma: float = 0.8; tau_win: float = 3.0; rho: float = 0.5
    # tumor G13D
    F_G13D: float = 0.5; d: float = 0.4; theta: float = 0.0
    a_G13D: float = 0.4; MCT4: float = 1.3
    # --- NUEVO: avidez de leucina del tumor (reformulación A) ---
    avid: float = 0.0          # 0 = modelo original (desacople); >0 = tumor ávido de leucina
    K_avid: float = 0.6        # Hill de la avidez
    # --- NUEVO: canal HMB (reformulación B) ---
    w_H: float = 0.6           # peso HMB→mTORC1 muscular
    K_H: float = 0.5           # Hill HMB
    anti_cat: float = 0.5      # atenuación anti-catabólica de HMB sobre degradación [0-1]
    hmb_tumor_vis: float = 0.0 # fracción del HMB que el tumor 've' (~0: no es sustrato BCAA)
    k_hmbc: float = 1.0        # aclaramiento HMB
    HMB_base: float = 0.0
    # pesos señal mTORC1
    w_L: float = 0.6; w_I: float = 0.4; K_L: float = 0.6; K_I: float = 0.5
    # músculo
    k_M: float = 1.4; k_Md: float = 0.45; k_Mi: float = 0.30
    k_A: float = 1.0; k_Ad: float = 0.9; K_Aglc: float = 0.5
    k_S: float = 1.0; k_Sd: float = 0.7; K_M: float = 0.5
    k_QS: float = 0.04056; k_deg: float = 0.010
    # tumor
    k_T: float = 1.0; k_Td: float = 0.8; K_T: float = 0.5
    k_G: float = 1.0; k_Gd: float = 0.8; K_G: float = 0.5
    k_lac: float = 1.0; k_lacc: float = 1.0
    k_P: float = 0.5; k_Pd: float = 0.4
    # pools sistémicos
    k_leuc: float = 1.2; k_insc: float = 1.5; k_glcc: float = 0.8
    k_ins_g: float = 1.0; K_glc: float = 0.6; k_glut4: float = 0.6
    Leu_base: float = 0.3; Ins_base: float = 0.2
    rapa_M: float = 1.0; rapa_T: float = 1.0


@dataclass
class Protocol2:
    name: str = "protocol"
    meal_times: list = field(default_factory=list)
    leu_dose: float = 1.0
    hmb_dose: float = 0.0            # NUEVO: amplitud del pulso de HMB
    glc_dose: float = 1.0
    ins_bolus: float = 0.0
    pulse_width: float = 0.5
    exercise_times: list = field(default_factory=list)
    carb_restricted: bool = False
    horizon: float = 168.0

    def _pulses(self, t, times):
        w=self.pulse_width
        return sum(np.exp(-((t-tm)**2)/(2*w**2)) for tm in times)
    def u_leu(self, t): return self.leu_dose*self._pulses(t, self.meal_times)
    def u_hmb(self, t): return self.hmb_dose*self._pulses(t, self.meal_times)
    def u_glc(self, t):
        scale=0.25 if self.carb_restricted else 1.0
        return scale*self.glc_dose*self._pulses(t, self.meal_times)
    def u_ins(self, t): return self.ins_bolus*self._pulses(t, self.meal_times)
    def E(self, t, p): return _smooth_window(t, self.exercise_times, p.tau_win)


def rhs2(t, y, p: Params2, proto: Protocol2):
    Leu, Ins, Glc, M, A, S, Q, T, G, Lac, P, HMB = y
    E = proto.E(t, p)

    # señal nutriente compartida (leucina + insulina)
    nut = p.w_L*hill(Leu, p.K_L, 2) + p.w_I*hill(Ins, p.K_I, 2)
    # señal visible por el MÚSCULO: además HMB (metabolito anabólico)
    nut_m = nut + p.w_H*hill(HMB, p.K_H, 2)
    Phi = 1.0/(1.0 + p.beta_phi*p.phi)

    # pools
    M_upt = p.k_glut4*Glc*(0.3+0.7*E)
    dLeu = proto.u_leu(t) - p.k_leuc*(Leu - p.Leu_base)
    dGlc = proto.u_glc(t) - p.k_glcc*Glc - M_upt
    dIns = p.k_ins_g*hill(Glc, p.K_glc, 2) + proto.u_ins(t) - p.k_insc*(Ins - p.Ins_base)
    dHMB = proto.u_hmb(t) - p.k_hmbc*(HMB - p.HMB_base)

    # músculo — HMB entra en el drive Y atenúa la degradación (anti-catabólico)
    dA = p.k_A*hill(1.0-Glc, p.K_Aglc, 2)*(1+p.rho*E) - p.k_Ad*A
    drive_m = Phi*nut_m*(1+p.gamma*E)
    dM = p.rapa_M*p.k_M*drive_m - p.k_Mi*A*M - p.k_Md*M
    dS = p.k_S*hill(M, p.K_M, 3) - p.k_Sd*S
    anti = 1.0 - p.anti_cat*hill(HMB, p.K_H, 2)          # HMB reduce catabolismo
    dQ = p.k_QS*S - p.k_deg*(1+p.delta*p.phi)*anti*Q

    # tumor — avidez de leucina (reform A) + HMB que el tumor NO ve (reform B)
    hmb_tumor = p.hmb_tumor_vis*p.w_H*hill(HMB, p.K_H, 2)
    drive_t = (p.F_G13D + (1-p.d)*nut*(1+p.theta*E)
               + p.avid*hill(Leu, p.K_avid, 2) + hmb_tumor)
    dT = p.rapa_T*p.k_T*drive_t - p.k_Td*T
    dG = p.k_G*hill(T, p.K_T, 2)*(1+p.a_G13D) - p.k_Gd*G
    dLac = p.k_lac*G*p.MCT4 - p.k_lacc*Lac
    dP = p.k_P*hill(T, p.K_T, 2)*hill(G, p.K_G, 2) - p.k_Pd*P

    return [dLeu, dIns, dGlc, dM, dA, dS, dQ, dT, dG, dLac, dP, dHMB]


def initial_state2(p: Params2):
    M0=0.35; A0=0.5
    S0=p.k_S*hill(M0, p.K_M, 3)/p.k_Sd
    Q0=p.k_QS*S0/(p.k_deg*(1+p.delta*p.phi))
    T0=p.rapa_T*p.k_T*(p.F_G13D+(1-p.d)*0.15)/p.k_Td
    G0=p.k_G*hill(T0, p.K_T, 2)*(1+p.a_G13D)/p.k_Gd
    Lac0=p.k_lac*G0*p.MCT4/p.k_lacc
    P0=p.k_P*hill(T0, p.K_T, 2)*hill(G0, p.K_G, 2)/p.k_Pd
    return [p.Leu_base, p.Ins_base, 0.5, M0, A0, S0, Q0, T0, G0, Lac0, P0, p.HMB_base]


def simulate2(p: Params2, proto: Protocol2, dt=0.05):
    t_eval=np.arange(0, proto.horizon+dt, dt)
    y0=initial_state2(p)
    sol=solve_ivp(rhs2, (0, proto.horizon), y0, args=(p, proto),
                  t_eval=t_eval, method="LSODA", rtol=1e-6, atol=1e-8, max_step=0.25)
    out={"t":sol.t, "success":sol.success}
    for i,n in enumerate(STATE_NAMES2): out[n]=sol.y[i]
    return out


def auc2(sim, key): return float(_trapz(sim[key], sim["t"]))

def selectivity_index2(sim):
    """ISA = ∫S dt / ∫(T·G) dt (misma métrica que Fase 1)."""
    num=_trapz(sim["S"], sim["t"])
    den=_trapz(sim["T"]*sim["G"], sim["t"])
    return float(num/den) if den>1e-9 else float("inf")
