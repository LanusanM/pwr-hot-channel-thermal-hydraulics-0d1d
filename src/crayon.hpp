#pragma once
#include <vector>
#include "canal.hpp"


std::vector<double> conduction_pastille(double q_lin, double T_surface, int M, const Parametres& p);
void pas_pastille(std::vector<double>& T, double q_lin, double T_surface, double dt, const Parametres& p);;