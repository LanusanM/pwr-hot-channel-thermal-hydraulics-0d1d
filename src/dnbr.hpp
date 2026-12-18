#pragma once
#include "canal.hpp"
#include "couplage.hpp"


double flux_critique_W3(double x_e, const Parametres& p);  
double dnbr_min(const EtatCoeur& etat, const Parametres& p);