"""Unit conversions. The only place in the project where conversion factors live.

Internal units: length nm, force pN, energy pN nm, temperature K.
"""

# Exact SI definitions (2019 SI) and the thermochemical calorie.
BOLTZMANN_J_PER_K = 1.380649e-23
AVOGADRO_PER_MOL = 6.02214076e23
JOULE_PER_CAL = 4.184
ZERO_CELSIUS_K = 273.15

PN_NM_PER_JOULE = 1e21  # 1 pN nm = 1e-12 N * 1e-9 m
CAL_PER_KCAL = 1e3
UM_TO_NM = 1e3

KB_PN_NM_PER_K = BOLTZMANN_J_PER_K * PN_NM_PER_JOULE
PN_NM_PER_KCAL_MOL = (
    CAL_PER_KCAL * JOULE_PER_CAL / AVOGADRO_PER_MOL * PN_NM_PER_JOULE
)


def celsius_to_kelvin(t_celsius):
    return t_celsius + ZERO_CELSIUS_K


def kelvin_to_celsius(t_kelvin):
    return t_kelvin - ZERO_CELSIUS_K


def kbt(t_kelvin):
    """Thermal energy in pN nm."""
    return KB_PN_NM_PER_K * t_kelvin


def kcal_mol_to_pn_nm(energy):
    """Energy per mole (kcal/mol) to energy per molecule (pN nm)."""
    return energy * PN_NM_PER_KCAL_MOL


def pn_nm_to_kcal_mol(energy):
    return energy / PN_NM_PER_KCAL_MOL


def cal_mol_k_to_pn_nm_k(entropy):
    """Entropy per mole (cal/mol/K) to entropy per molecule (pN nm/K)."""
    return entropy / CAL_PER_KCAL * PN_NM_PER_KCAL_MOL


def pn_per_um_to_pn_per_nm(stiffness):
    return stiffness / UM_TO_NM
