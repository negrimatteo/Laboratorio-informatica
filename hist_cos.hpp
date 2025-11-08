#ifndef HIST_COS_HPP
#define HIST_COS_HPP

#include <TCanvas.h>
#include <TF1.h>
#include <TGraphErrors.h>
#include <TH1F.h>
#include <TLegend.h>
#include <TMath.h>
#include <TROOT.h>
#include <TRandom3.h>

#include <iostream>

class hist_cos {
 private:
  double k;
  double phi;
  double b;
  int B;
  int N;
  double dk;
  double dphi;
  double db;

  TF1* func;
  TH1F* histo;

 public:
  hist_cos(double k_ = 5.2, double phi_ = 1.8, double b_ = 0.2, int B_ = 500,
           int N_ = 100000, double dk_ = 0.02, double dphi_ = 0.05,
           double db_ = 0.01)
      : k{k_}, phi{phi_}, b{b_}, B{B_}, N{N_}, dk{dk_}, dphi{dphi_}, db{db_} {
    func = new TF1("fcos", "TMath::Power(cos([0]*x + [1]), 2) + [2]", 0,
                   2 * TMath::Pi());
    func->SetParameters(k, phi, b);
    func->SetTitle("Distribuzione cos^2(x)");

    histo = new TH1F("hcos", "Distribuzione simulata; x; Counts", B, 0,
                     2 * TMath::Pi());
  }

  ~hist_cos() {
    delete func;
    delete histo;
  }

  double get_k() const { return k; }
  double get_phi() const { return phi; }
  double get_b() const { return b; }
  int get_B() const { return B; }
  int get_N() const { return N; }
  double get_integral() const { return func->Integral(0, 2 * TMath::Pi()); }

  TF1* get_func() { return func; }
  TH1F* get_histo() { return histo; }

  void print_params() const {
    std::cout << "k = " << k << ", phi = " << phi << ", b = " << b << std::endl;
  }

  void generate();
  void draw_normalized(const char* filename = "MC_vs_func_normalized.png");
  double scarto();
};

void distribution();
void sigma_bin_smearing();
void sigma_parameters();

#endif