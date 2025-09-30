#pragma once

const int two_sites_basis_size = 9; //Size of the 2-sites basis of the Hamiltonian
const int max_vector_size = 12; //Rows of the array that will hold the matrix elements

const int L = 30; //Lattice length
const int trotter_num = 125;
const long double beta0 = 125L; //Temperature in units of kB
const long double delta_tau = beta0/(1.*trotter_num); //Imaginary-time constant
const long double mu = 1; //Chemical potential

const int min_iterations = 200*L*( (2*trotter_num)+1); //Iterations needed to update the whole configuration
const int MCS = 100*min_iterations; //Monte Carlo Steps
const int worldline_configuration_number = 10000; //Number of WLC used to plot
const int multiple = 10000; //Number of WLC used to plot
const long double thermalization = 0.3L; //Percentage of the MCS used to make measurements

const long double theta1 = -0.85L; //Interaction strength in pi units
const long double D = -0.8L; // External field strength

const int threads_set = 45; //Number of threads used to parallelize

const long double energy_threshold = -2.67; //Energy treshold
const int experiments_number = 10; //Number of configurations to generate