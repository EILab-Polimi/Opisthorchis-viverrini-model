import numpy as np


def common_parameters():
    """Epidemiological parameters of the O. viverrini model (Trevisin et al. 2025)."""
    par = {}

    # Mortality
    par["mu_H"] = 1 / (365.25 * 68.5)       # human death rate (life expectancy, Lao PDR)
    par["mu_W"] = 1 / (365.25 * 10)         # adult worm death rate
    par["mu_E"] = -np.log(0.8) / 21         # egg death rate

    # Egg shedding
    par["rho_E"] = 4.848252470797727e+02 * 200   # eggs per worm per day (200 g of stool)
    par["alpha"] = 23.241262353988635            # half-saturation constant of egg output

    # Cercariae
    par["rho_C"] = (263 * 6 + 98 * 9 + 91 * 17) / (6 + 9 + 17)  # cercariae per snail per day
    par["mu_C"] = -np.log(0.01) / 2

    # Exposure to raw fish
    par["epsilon0"] = 0.2

    # Calibrated parameters
    par["beta_E"] = 5e-9
    par["beta_C"] = 0.04
    par["c"] = 5e-9
    par["dF"] = 0.08          # fish density [fish m-2 of river]
    par["dS"] = 20            # snail density [snails m-2 of habitat]
    par["mu_F"] = 1 / (365 * 2.5)
    par["mu_S"] = 1 / (365 * 1)

    return par
