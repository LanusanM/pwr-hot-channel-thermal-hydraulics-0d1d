#pragma once

double temperature_sortie(double T_entree, double puissance, double debit, double cp);
std::vector<double> profil_temperature(double T_entree, double puissance, double debit, double cp, int N);
std::vector<double> profil_temperature_cosinus(double T_entree, double puissance, double debit, double cp, double H, int N);
std::vector<double> poids_cosinus(double H, int N);
std::vector<double> profil_temperature_gaine(const std::vector<double>& T, double puissance, double H, int N, double D, double h);

