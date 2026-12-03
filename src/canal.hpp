#pragma once

double temperature_sortie(double T_entree, double puissance, double debit, double cp);

std::vector<double> profil_temperature(double T_entree, double puissance, double debit, double cp, int N);

