#include "hist_cos.hpp"

int main() {
  hist_cos my_func;
  my_func.print_params();

  my_func.generate();
  my_func.draw_normalized();

  double s = my_func.scarto();
  std::cout << "Scarto quadratico medio: " << s << std::endl;

  distribution();
  sigma_bin_smearing();
  sigma_parameters();

  return 0;
}