#include <vector>
#include <cmath>
#include <fstream>
#include "cinetique.hpp"
#include "constantes.hpp"



double puissance_finale(double rho, double t_final, double dt, const ParametresCinetique& pc){
    double n = 1.;
    double C = pc.beta / (pc.lambda_prec*pc.temps_generation);

    int nb_pas = t_final / dt;

    for (int k = 0 ; k< nb_pas ; k++) {
        double dn = (rho - pc.beta) / pc.temps_generation * n + pc.lambda_prec * C;
        double dC = pc.beta / pc.temps_generation * n - pc.lambda_prec*C ;
        n += dt*dn;
        C += dt*dC;
    }
    return n;
}



double puissance_finale_implicite(double rho, double t_final, double dt, const ParametresCinetique& pc){
    double n = 1.;
    double C = pc.beta / (pc.lambda_prec*pc.temps_generation);

    int nb_pas = std::round(t_final / dt);
    //double a = 1 + dt*pc.lambda_prec;

    //for (int k = 0 ; k< nb_pas ; k++) {
    //    double numerateur   = n + dt * pc.lambda_prec * C / a;
    //    double denominateur = 1. - dt * (rho - pc.beta) / pc.temps_generation - dt * pc.lambda_prec * dt * pc.beta / pc.temps_generation / a;
    //    n = numerateur / denominateur;
    //    C = (C + dt * pc.beta / pc.temps_generation * n) / a;
    //}

    for (int k = 0 ; k< nb_pas ; k++) {
        pas_cinetique(n, C, rho, dt, pc);
    }

    return n;

}

double reactivite_contre_reaction(double T_comb, double T_mod, const ParametresCinetique& pc) {
    double rho_cr = pc.alpha_D * (T_comb - pc.T_comb_ref) + pc.alpha_M * (T_mod - pc.T_mod_ref);
    return rho_cr * pcm_to_rho;
}


void pas_cinetique(double& n, double& C, double rho, double dt, const ParametresCinetique& pc){
    double a = 1 + dt*pc.lambda_prec;
    double numerateur   = n + dt * pc.lambda_prec * C / a;
    double denominateur = 1. - dt * (rho - pc.beta) / pc.temps_generation - dt * pc.lambda_prec * dt * pc.beta / pc.temps_generation / a;
    n = numerateur / denominateur;
    C = (C + dt * pc.beta / pc.temps_generation * n) / a;
}



double puissance_couplee(double rho_ext, double t_final, double dt, const ParametresCinetique& pc){
    double n = 1.;
    double C = pc.beta / (pc.lambda_prec*pc.temps_generation);

    int nb_pas = std::round(t_final / dt);

    for (int k = 0 ; k< nb_pas ; k++) {
        double T_comb = pc.T_mod_ref + (pc.T_comb_ref-pc.T_mod_ref)*n;
        double rho = rho_ext + reactivite_contre_reaction(T_comb,pc.T_mod_ref,pc);
        pas_cinetique(n, C, rho, dt, pc);
    }

    return n;

}


double puissance_couplee_inertie(double rho_ext, double t_final, double dt, const ParametresCinetique& pc){
    double n = 1.;
    double C = pc.beta / (pc.lambda_prec*pc.temps_generation);

    int nb_pas = std::round(t_final / dt);

    double T_comb = pc.T_comb_ref;

    for (int k = 0 ; k< nb_pas ; k++) {
        double rho = rho_ext + reactivite_contre_reaction(T_comb, pc.T_mod_ref, pc);
        pas_cinetique(n, C, rho, dt, pc);
        double T_eq = pc.T_mod_ref + (pc.T_comb_ref - pc.T_mod_ref) * n;
        T_comb = (T_comb + dt / pc.tau_comb * T_eq) / (1+ dt/pc.tau_comb);
    }

    return n;

}


void transitoire_csv(double rho_ext, double t_final, double dt, const ParametresCinetique& pc, const std::string& nom_fichier){
    double n = 1.;
    double C = pc.beta / (pc.lambda_prec*pc.temps_generation);

    int nb_pas = std::round(t_final / dt);

    double T_comb = pc.T_comb_ref;
    double T_mod = pc.T_mod_ref;

    std::ofstream fichier(nom_fichier);   // crée (ou écrase) le fichier
    fichier << "t,n,T_comb,T_mod" << std::endl;
    fichier << 0. << "," << n << "," << T_comb << "," << T_mod << std::endl;       // même syntaxe que std::cout

    for (int k = 0 ; k< nb_pas ; k++) {
        double rho = rho_ext + reactivite_contre_reaction(T_comb, T_mod, pc);
        pas_cinetique(n, C, rho, dt, pc);
        double T_mod_eq = pc.T_entree + (pc.T_mod_ref - pc.T_entree) * n;
        T_mod = (T_mod + dt / pc.tau_mod * T_mod_eq) / (1. + dt / pc.tau_mod);
        double T_eq = T_mod + (pc.T_comb_ref - pc.T_mod_ref) * n;
        T_comb = (T_comb + dt / pc.tau_comb * T_eq) / (1+ dt/pc.tau_comb);
        if (k % 10 == 9) {
            double t = (k + 1) * dt;
            fichier << t  << "," << n << "," << T_comb << "," << T_mod << std::endl;
            
        }
    }
}


void pas_cinetique_6g(double& n, std::vector<double>& C, double rho, double dt, const ParametresCinetique& pc) {
    double L = pc.temps_generation;

    // beta total = somme des 6 groupes
    double beta_tot = 0.;
    for (int i = 0; i < 6; i++) {
        beta_tot += pc.beta_i[i];
    }

    // Euler implicite : on écrit n_nouveau = numerateur / denominateur
    double numerateur = n;
    double denominateur = 1. - dt * (rho - beta_tot) / L;
    for (int i = 0; i < 6; i++) {
        double facteur = dt * pc.lambda_i[i] / (1. + dt * pc.lambda_i[i]);
        numerateur   += facteur * C[i];
        denominateur -= facteur * dt * pc.beta_i[i] / L;
    }
    n = numerateur / denominateur;

    // mise à jour des 6 groupes avec le nouveau n
    for (int i = 0; i < 6; i++) {
        C[i] = (C[i] + dt * pc.beta_i[i] / L * n) / (1. + dt * pc.lambda_i[i]);
    }
}