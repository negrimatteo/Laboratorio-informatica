#include "hist_cos.hpp"

#include <cmath>
#include <numeric>
#include <vector>

void hist_cos::generate() {
  histo->Reset();
  for (int j = 0; j < N; ++j) {
    double x = func->GetRandom();
    histo->Fill(x);
  }
}

void hist_cos::draw_normalized(const char* filename) {
  double integral = func->Integral(0, 2 * TMath::Pi());
  histo->Scale(integral * 500 / (histo->GetEntries() * 2 * TMath::Pi()));

  TCanvas* c = new TCanvas("c1", "Distribuzione normalizzata", 600, 400);

  histo->SetLineColor(kBlue);
  histo->SetFillColor(38);
  histo->Draw("HIST");

  func->SetLineColor(kRed);
  func->Draw("SAME");

  c->SaveAs(filename);
  delete c;
}

double hist_cos::scarto() {
  double scarto{0};
  for (int i{0}; i < B; ++i) {
    double x = (2 * TMath::Pi() * i / B) + (TMath::Pi() / B);
    double y = func->Eval(x);
    double s = TMath::Power(y - histo->GetBinContent(i + 1), 2);
    scarto += s;
  }
  return TMath::Sqrt(scarto) / B;
}

// Stima incertezza statistica tramite rigenerazione multipla
void distribution() {
  int M = 100;
  double k = 5.2;
  double phi = 1.8;
  double b = 0.2;
  int B = 500;
  int N = 100000;

  std::vector<std::vector<double>> conteggi(B, std::vector<double>(M, 0.0));
  hist_cos simulazione(k, phi, b, B, N);

  for (int m = 0; m < M; ++m) {
    simulazione.generate();
    TH1F* h = simulazione.get_histo();
    for (int i = 1; i <= B; ++i) {
      conteggi[i - 1][m] = h->GetBinContent(i);
    }
  }

  double* x_bin = new double[B];
  double* mean_bin = new double[B];
  double* sigma_bin = new double[B];

  double bin_width = 2 * TMath::Pi() / B;

  for (int i = 0; i < B; ++i) {
    double media =
        std::accumulate(conteggi[i].begin(), conteggi[i].end(), 0.0) / M;

    double varianza = 0.0;
    for (int m = 0; m < M; ++m) {
      varianza += TMath::Power(conteggi[i][m] - media, 2);
    }
    double sigma = TMath::Sqrt(varianza / (M - 1));

    x_bin[i] = (2 * TMath::Pi() / B) * (i + 0.5);

    // Normalizzazione: densità di probabilità
    mean_bin[i] = media * simulazione.get_integral() / (N * bin_width);
    sigma_bin[i] = sigma * simulazione.get_integral() / (N * bin_width);
  }

  TGraphErrors* graph =
      new TGraphErrors(B, x_bin, mean_bin, nullptr, sigma_bin);
  graph->SetTitle("Media e incertezze da rigenerazione; x; Densita");
  graph->SetMarkerStyle(20);
  graph->SetMarkerSize(0.6);
  graph->SetMarkerColor(kBlue);

  // Funzione teorica normalizzata
  TF1* f = new TF1("f", "TMath::Power(cos([0]*x + [1]), 2) + [2]", 0,
                   2 * TMath::Pi());
  f->SetParameters(k, phi, b);
  f->SetParNames("k", "phi", "b");
  f->SetLineColor(kRed);
  f->SetLineWidth(2);

  graph->Fit(f, "R");

  TCanvas* c1 = new TCanvas("c1", "Fit distribuzione", 800, 600);
  graph->Draw("APE");
  f->Draw("SAME");

  c1->SaveAs("mean_variance_graph.png");

  std::cout << "\nRisultati Fit" << std::endl;
  std::cout << "k   = " << f->GetParameter(0) << " +/- " << f->GetParError(0)
            << std::endl;
  std::cout << "phi = " << f->GetParameter(1) << " +/- " << f->GetParError(1)
            << std::endl;
  std::cout << "b   = " << f->GetParameter(2) << " +/- " << f->GetParError(2)
            << std::endl;
  std::cout << "Chi2/NDF = " << f->GetChisquare() / f->GetNDF() << std::endl;

  // Calcolo della distanza tra fit e distribuzione
  std::vector<double> spread{};
  TH1F* h = simulazione.get_histo();
  double chi_squared{0.};
  for (int j = 1; j <= B; ++j) {
    double x = h->GetBinCenter(j);
    double e = f->Eval(x);
    double o = mean_bin[j - 1];
    double s = sigma_bin[j - 1];
    double spread_j2 = (e - o) * (e - o);
    spread.push_back(spread_j2);
    chi_squared += spread_j2 / (s * s);
  }
  double chi_ridotto = chi_squared / (f->GetNDF());
  double spread_total_2 = std::accumulate(spread.begin(), spread.end(), 0.0);
  double spread_total = sqrt(spread_total_2);
  double spread_mean = spread_total / B;

  std::cout << "spread between fit and distribution " << spread_total
            << std::endl;
  std::cout << "mean spread between fit and distribution " << spread_mean
            << std::endl;
  std::cout << "our chi square = " << chi_squared << std::endl;
  std::cout << "our reduced chi square = " << chi_ridotto << std::endl;
  std::vector<double> mean_value;
  for (int j = 1; j <= B; ++j) {
    double x = h->GetBinCenter(j);
    double y = f->Eval(x);
    mean_value.push_back(y);
  }
  std::vector<std::vector<double>> product_mean(B, std::vector<double>(B, 0.));
  for (int j = 1; j <= B; ++j) {
    for (int k = 1; k <= B; ++k) {
      double ps{0.};
      for (int m = 1; m <= M; ++m) {
        ps += conteggi[j - 1][m - 1] * conteggi[k - 1][m - 1];
      }
      ps /= B;
      double xj = h->GetBinCenter(j - 1);
      double xk = h->GetBinCenter(k - 1);
      double yj = f->Eval(xj);
      double yk = f->Eval(xk);
      product_mean[j - 1][k - 1] = ps - (yj * yk);
    }
  }
  // Le righe successive, che sono commentate, servono a stampare i 500 valori
  // sulla fiagonale della matrice.
  /*for (int i = 1; i <= B; ++i) {
    for (int j =1; j <= B; ++j){
    std::cout << "Elemento diagonale " << i << " " << j << " = "
              << conteggi[i - 1][j - 1] << std::endl;
  }
  }*/

  // Calcola matrice di correlazione
  std::vector<std::vector<double>> correlation(B, std::vector<double>(B, 0.));

  for (int i = 0; i < B; ++i) {
    for (int j = 0; j < B; ++j) {
      double var_i = product_mean[i][i];
      double var_j = product_mean[j][j];

      if (var_i > 0 && var_j > 0) {
        correlation[i][j] = product_mean[i][j] / TMath::Sqrt(var_i * var_j);
      }
    }
  }
  // Le righe successive, che sono commentate, servono a stampare TUTTI i valori
  // della matrice di correlazione.
  /*for (int i = 0; i < B; ++i) {
    for (int j = 0; j < B; ++j) {
        std::cout << "Elemento correlazione [" << i << "][" << j << "] = "
                  << correlation[i][j] << std::endl;
    }*/

  delete[] x_bin;
  delete[] mean_bin;
  delete[] sigma_bin;
  delete graph;
  delete f;
  delete c1;
}

// Stima incertezza tramite bin-smearing (fluttuazione Poissoniana)
void sigma_bin_smearing() {
  int M = 100;
  int B = 500;
  double k = 5.2;
  double phi = 1.8;
  double b = 0.2;

  TRandom3 rnd(0);

  hist_cos simulazione(k, phi, b, B, 0);
  TH1F* h_theo = simulazione.get_histo();

  for (int i = 1; i <= B; ++i) {
    double x = h_theo->GetBinCenter(i);
    double y = simulazione.get_func()->Eval(x);
    h_theo->SetBinContent(i, y);
  }

  std::vector<std::vector<double>> conteggi(B, std::vector<double>(M, 0.0));

  for (int m = 0; m < M; ++m) {
    for (int i = 1; i <= B; ++i) {
      double y = h_theo->GetBinContent(i);
      double sigma = TMath::Sqrt(y);
      double y_fluttuato = rnd.Gaus(y, sigma);
      conteggi[i - 1][m] = y_fluttuato;
    }
  }

  TH1F* h_mean =
      new TH1F("h_mean", "Media bin-smearing", B, 0, 2 * TMath::Pi());
  TH1F* h_sigma =
      new TH1F("h_sigma", "Sigma bin-smearing", B, 0, 2 * TMath::Pi());

  for (int i = 0; i < B; ++i) {
    double media =
        std::accumulate(conteggi[i].begin(), conteggi[i].end(), 0.0) / M;

    double varianza = 0.0;
    for (int m = 0; m < M; ++m) {
      varianza += TMath::Power(conteggi[i][m] - media, 2);
    }
    double sigma = TMath::Sqrt(varianza / (M - 1));

    h_mean->SetBinContent(i + 1, media);
    h_sigma->SetBinContent(i + 1, sigma);
  }

  TCanvas* c = new TCanvas("c", "Bin-smearing", 800, 600);
  h_mean->SetLineColor(kRed);
  h_mean->SetLineWidth(2);
  h_mean->Draw("HIST");
  h_mean->GetYaxis()->SetRangeUser(0, h_mean->GetMaximum() * 1.2);

  h_sigma->SetLineColor(kBlue);
  h_sigma->SetLineWidth(2);
  h_sigma->Draw("HIST SAME");

  TLegend* legend = new TLegend(0.1, 0.8, 0.3, 0.9);
  legend->AddEntry(h_mean, "Media", "l");
  legend->AddEntry(h_sigma, "Sigma", "l");
  legend->Draw();

  c->SaveAs("bin_smearing.png");

  delete h_mean;
  delete h_sigma;
  delete legend;
  delete c;
}

// Propagazione incertezze sui parametri
void sigma_parameters() {
  int M = 100;
  int B = 500;

  double k0 = 5.2;
  double phi0 = 1.8;
  double b0 = 0.2;

  double dkr = 0.02;
  double dphir = 0.05;
  double dbr = 0.01;

  double dk = k0 * dkr;
  double dphi = phi0 * dphir;
  double db = b0 * dbr;

  TRandom3 rnd(0);
  std::vector<std::vector<double>> conteggi(B, std::vector<double>(M, 0.0));

  for (int m = 0; m < M; ++m) {
    double k = rnd.Gaus(k0, dk);
    double phi = rnd.Gaus(phi0, dphi);
    double b = rnd.Gaus(b0, db);

    TF1 f("fcos", "TMath::Power(cos([0]*x + [1]), 2) + [2]", 0,
          2 * TMath::Pi());
    f.SetParameters(k, phi, b);

    TH1F h(Form("h%d", m), "Distribuzione fluttuata", B, 0, 2 * TMath::Pi());
    for (int i = 1; i <= B; ++i) {
      double x = h.GetBinCenter(i);
      double y = f.Eval(x);
      h.SetBinContent(i, y);
    }

    for (int i = 1; i <= B; ++i) {
      conteggi[i - 1][m] = h.GetBinContent(i);
    }
  }

  double* x_bin = new double[B];
  double* mean_bin = new double[B];
  double* sigma_bin = new double[B];

  for (int i = 0; i < B; ++i) {
    double media =
        std::accumulate(conteggi[i].begin(), conteggi[i].end(), 0.0) / M;

    double varianza = 0.0;
    for (int m = 0; m < M; ++m) {
      varianza += TMath::Power(conteggi[i][m] - media, 2);
    }
    double sigma = TMath::Sqrt(varianza / (M - 1));

    x_bin[i] = (2 * TMath::Pi() / B) * (i + 0.5);
    mean_bin[i] = media;
    sigma_bin[i] = sigma;
  }

  TGraphErrors* graph =
      new TGraphErrors(B, x_bin, mean_bin, nullptr, sigma_bin);
  graph->SetTitle("Incertezze da propagazione parametri; x; Media conteggi");
  graph->SetMarkerStyle(20);
  graph->SetMarkerSize(0.6);
  graph->SetLineColor(kRed);

  TCanvas* c2 = new TCanvas("c2", "Canvas parametri variati", 800, 600);
  graph->Draw("APE");
  c2->SaveAs("varying_parameters_graph.png");

  delete[] x_bin;
  delete[] mean_bin;
  delete[] sigma_bin;
  delete graph;
  delete c2;
}