#pragma once
#include "canal.hpp"

double temperature_surface_pastille(double T_eau, double q_lin, const Parametres& p);
std::vector<double> puissance_lineique(double n, const Parametres& p);