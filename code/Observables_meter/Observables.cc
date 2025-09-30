#include "../Constants.h"
#include <fstream>
#include <iostream>
#include <string>
#include <math.h>

//Random numbers
#include <time.h> //Seed for random numbers
#include <boost/random/mersenne_twister.hpp> //Random number generator
#include <boost/random/uniform_int.hpp> //Uniform integer-distribution
#include <boost/random/uniform_real.hpp> //Uniform real-distribution
#include <boost/random/variate_generator.hpp> //Joins the random generator with the distribution

#include <omp.h>

using namespace std;

#define PI 3.14159265;
const long double theta = theta1*PI;

const string phase = "LD"; //Phase name

//Random numbers: Generators and distributions
using base_gen_type = boost::mt19937; //Random number generator
base_gen_type gen(time(NULL)); //Generator with a given seed (time)

using uni_int_dist = boost::uniform_int<>; //Uniform integer-distribution
using uni_real_dist = boost::uniform_real<>; //Uniform real-distribution
using var_uni_int = boost::variate_generator<base_gen_type &, uni_int_dist>; //Variate generator: Joins the uniform distribution with the random generator
using var_uni_real = boost::variate_generator<base_gen_type &, uni_real_dist>;

uni_int_dist uni_int_dist_time_index(0, (2*trotter_num)-3); //Integer-distribution for the imaginary-time evolution index values. It excludes the last 3 rows due to the periodic boundary conditions constrained by the trace
uni_int_dist uni_int_dist_space_index(0, L-1); //Integer-distribution for the spatial index values. It excludes the last column due to spatial periodic boundary conditions
uni_int_dist uni_int_dist_0_2(0, 2); //Integer-distribution within [0,2] to set the initial spin projections
uni_int_dist uni_int_dist_0_1(0, 1); //Integer-distribution within [0,1] for the local updates

uni_real_dist uni_real_dist_0_1(0, 1); //Real-distribution within [0,1] for the transition rate

var_uni_int random_int_time_index(gen, uni_int_dist_time_index); 
var_uni_int random_int_space_index(gen, uni_int_dist_space_index);
var_uni_int random_int_0_2(gen, uni_int_dist_0_2); 
var_uni_int random_int_0_1(gen, uni_int_dist_0_1); 

var_uni_real random_real_0_1(gen, uni_real_dist_0_1);


void create_matrix_elements(long double ** matrix_elements, long double D, long double theta) //Plaquettes: matrix elements of the imaginary time evolution operators
{
    for (int m = 0; m < two_sites_basis_size; m++) //Initially fills the matrix with nines, zeros are not a good option
    {
        for (int n = 0; n < max_vector_size; n++)
            matrix_elements[m][n] = 9.;
    }

    //This is how the positions of this array are filled with the matrix elements: m,0 -> number of matrix elements (#). m,[1,2] -> bra : < (m,1) ; (m,2) |. m,[i,i+1] with i = 3, 5 or 7 if # = 1, 2 or 3, respectively -> each pair on this interval is a ket that makes a non-zero matrix element with the row's bra : | (m,i) ; (m,i+1) > , so if # = 1 the only ket is | (m,3) ; (m,4) >, but if # = 3 then there are 3 possible kets: | (m,3) ; (m,4) >, | (m,5) ; (m,6) > and | (m,7) ; (m,8) >. m,[=>i+2] -> the value of the matrix element between the bra and each ket.

	//<-1;-1|
    matrix_elements[0][0] = 1.;
    matrix_elements[0][1] = -1.;
    matrix_elements[0][2] = -1.;
    matrix_elements[0][3] = -1.;
    matrix_elements[0][4] = -1.;
    matrix_elements[0][5] = exp(-delta_tau*( (-2.*D+cos(theta)+sin(theta) ) - (mu*2.) ) );

    //<0;-1|
    matrix_elements[1][0] = 2.;
    matrix_elements[1][1] = 0.;
    matrix_elements[1][2] = -1.;
    matrix_elements[1][3] = -1.;
    matrix_elements[1][4] = 0.;
    matrix_elements[1][5] = 0.;
    matrix_elements[1][6] = -1.;
    matrix_elements[1][7] = exp(-delta_tau*( (-D+sin(theta) ) - (mu*2.) ) );
    matrix_elements[1][8] = exp(-delta_tau*(cos(theta) ) );

    //<1;-1|
    matrix_elements[2][0] = 3.;
    matrix_elements[2][1] = 1.;
    matrix_elements[2][2] = -1.;
    matrix_elements[2][3] = -1.;
    matrix_elements[2][4] = 1.;
    matrix_elements[2][5] = 0.;
    matrix_elements[2][6] = 0.;
    matrix_elements[2][7] = 1.;
    matrix_elements[2][8] = -1.;
    matrix_elements[2][9] = exp(-delta_tau*( (-2.*D-cos(theta) ) + (2.*sin(theta) ) - (mu*2.) ) );
    matrix_elements[2][10] = exp(-delta_tau*(cos(theta)-sin(theta) ) );
    matrix_elements[2][11] = exp(-delta_tau*(sin(theta) ) );

    //<-1;0|
    matrix_elements[3][0] = 2.;
    matrix_elements[3][1] = -1.;
    matrix_elements[3][2] = 0.;
    matrix_elements[3][3] = 0.;
    matrix_elements[3][4] = -1.;
    matrix_elements[3][5] = -1.;
    matrix_elements[3][6] = 0.;
    matrix_elements[3][7] = exp(-delta_tau*( (-D+sin(theta) )-mu) );
    matrix_elements[3][8] = exp(-delta_tau*(cos(theta) ) );

    //<0;0|
    matrix_elements[4][0] = 3.;
    matrix_elements[4][1] = 0.;
    matrix_elements[4][2] = 0.;
    matrix_elements[4][3] = 0.;
    matrix_elements[4][4] = 0.;
    matrix_elements[4][5] = -1.;
    matrix_elements[4][6] = 1.;
    matrix_elements[4][7] = 1.;
    matrix_elements[4][8] = -1.;
    matrix_elements[4][9] = exp(-delta_tau*( (2*sin(theta) ) - mu) );
    matrix_elements[4][10] = exp(-delta_tau*(cos(theta)-sin(theta) ) );
    matrix_elements[4][11] = exp(-delta_tau*(cos(theta)-sin(theta) ) );

  	//<1;0|
    matrix_elements[5][0] = 2.;
    matrix_elements[5][1] = 1.;
    matrix_elements[5][2] = 0.;
    matrix_elements[5][3] = 0.;
    matrix_elements[5][4] = 1.;
    matrix_elements[5][5] = 1.;
    matrix_elements[5][6] = 0.;
    matrix_elements[5][7] = exp(-delta_tau*( (-D+sin(theta) ) - mu) );
    matrix_elements[5][8] = exp(-delta_tau*(cos(theta) ) );

	//<-1;1|
    matrix_elements[6][0] = 3.;
    matrix_elements[6][1] = -1.;
    matrix_elements[6][2] = 1.;
    matrix_elements[6][3] = 1.;
    matrix_elements[6][4] = -1.;
    matrix_elements[6][5] = -1.;
    matrix_elements[6][6] = 1.;
    matrix_elements[6][7] = 0.;
    matrix_elements[6][8] = 0.;
    matrix_elements[6][9] = exp(-delta_tau*( (-2.*D-cos(theta) ) + (2.*sin(theta) ) ) );
    matrix_elements[6][10] = exp(-delta_tau*(sin(theta) ) );
    matrix_elements[6][11] = exp(-delta_tau*(cos(theta)-sin(theta) ) );

    //<0;1|
    matrix_elements[7][0] = 2.;
    matrix_elements[7][1] = 0.;
    matrix_elements[7][2] = 1.;
    matrix_elements[7][3] = 1.;
    matrix_elements[7][4] = 0.;
    matrix_elements[7][5] = 0.;
    matrix_elements[7][6] = 1.;
    matrix_elements[7][7] = exp(-delta_tau*(-D+sin(theta) ) );
    matrix_elements[7][8] = exp(-delta_tau*(cos(theta) ) );

    //<1;1|
    matrix_elements[8][0] = 1.;
    matrix_elements[8][1] = 1.;
    matrix_elements[8][2] = 1.;
    matrix_elements[8][3] = 1.;
    matrix_elements[8][4] = 1.;
    matrix_elements[8][5] = exp(-delta_tau*( (-2.*D+cos(theta) ) + sin(theta) ) );
}

void create_two_sites_energy(long double ** two_sites_energy, long double D, long double theta) //Matrix elements of the Hamiltonian
{
    for (int m = 0; m < two_sites_basis_size; m++) //Initially fills the matrix with nines, zeros are not a good option
    {
        for (int n = 0; n < max_vector_size; n++)
            two_sites_energy[m][n] = 9.;
    }

    //This is how the positions of this array are filled with the matrix elements: m,0 -> number of matrix elements (#). m,[1,2] -> bra : < (m,1) ; (m,2) |. m,[i,i+1] with i = 3, 5 or 7 if # = 1, 2 or 3, respectively -> each pair on this interval is a ket that makes a non-zero matrix element with the row's bra : | (m,i) ; (m,i+1) > , so if # = 1 the only ket is | (m,3) ; (m,4) >, but if # = 3 then there are 3 possible kets: | (m,3) ; (m,4) >, | (m,5) ; (m,6) > and | (m,7) ; (m,8) >. m,[=>i+2] -> the value of the matrix element between the bra and each ket.

    //<-1;-1|
    two_sites_energy[0][0] = 1.;
    two_sites_energy[0][1] = -1.;
    two_sites_energy[0][2] = -1.;
    two_sites_energy[0][3] = -1.;
    two_sites_energy[0][4] = -1.;
    two_sites_energy[0][5] = -2.*D + cos(theta) + sin(theta) - 2*mu;

    //<0;-1|
    two_sites_energy[1][0] = 2.;
    two_sites_energy[1][1] = 0.;
    two_sites_energy[1][2] = -1.;
    two_sites_energy[1][3] = -1.;
    two_sites_energy[1][4] = 0.;
    two_sites_energy[1][5] = 0.;
    two_sites_energy[1][6] = -1.;
    two_sites_energy[1][7] = -D + sin(theta)  - 2*mu;
    two_sites_energy[1][8] = cos(theta);

    //<1;-1|
    two_sites_energy[2][0] = 3.;
    two_sites_energy[2][1] = 1.;
    two_sites_energy[2][2] = -1.;
    two_sites_energy[2][3] = -1.;
    two_sites_energy[2][4] = 1.;
    two_sites_energy[2][5] = 0.;
    two_sites_energy[2][6] = 0.;
    two_sites_energy[2][7] = 1.;
    two_sites_energy[2][8] = -1.;
    two_sites_energy[2][9] = -2.*D - cos(theta) + 2.*sin(theta) - 2*mu;
    two_sites_energy[2][10] = cos(theta)-sin(theta);
    two_sites_energy[2][11] = sin(theta);

    //<-1;0|
    two_sites_energy[3][0] = 2.;
    two_sites_energy[3][1] = -1.;
    two_sites_energy[3][2] = 0.;
    two_sites_energy[3][3] = 0.;
    two_sites_energy[3][4] = -1.;
    two_sites_energy[3][5] = -1.;
    two_sites_energy[3][6] = 0.;
    two_sites_energy[3][7] = -D + sin(theta) - mu;
    two_sites_energy[3][8] = cos(theta);

    //<0;0|
    two_sites_energy[4][0] = 3.;
    two_sites_energy[4][1] = 0.;
    two_sites_energy[4][2] = 0.;
    two_sites_energy[4][3] = 0.;
    two_sites_energy[4][4] = 0.;
    two_sites_energy[4][5] = -1.;
    two_sites_energy[4][6] = 1.;
    two_sites_energy[4][7] = 1.;
    two_sites_energy[4][8] = -1.;
    two_sites_energy[4][9] = 2*sin(theta) - mu;
    two_sites_energy[4][10] = cos(theta) - sin(theta);
    two_sites_energy[4][11] = cos(theta) - sin(theta);

    //<1;0|
    two_sites_energy[5][0] = 2.;
    two_sites_energy[5][1] = 1.;
    two_sites_energy[5][2] = 0.;
    two_sites_energy[5][3] = 0.;
    two_sites_energy[5][4] = 1.;
    two_sites_energy[5][5] = 1.;
    two_sites_energy[5][6] = 0.;
    two_sites_energy[5][7] = -D + sin(theta) - mu;
    two_sites_energy[5][8] = cos(theta);

    //<-1;1|
    two_sites_energy[6][0] = 3.;
    two_sites_energy[6][1] = -1.;
    two_sites_energy[6][2] = 1.;
    two_sites_energy[6][3] = 1.;
    two_sites_energy[6][4] = -1.;
    two_sites_energy[6][5] = -1.;
    two_sites_energy[6][6] = 1.;
    two_sites_energy[6][7] = 0.;
    two_sites_energy[6][8] = 0.;
    two_sites_energy[6][9] = -2.*D - cos(theta) + 2.*sin(theta);
    two_sites_energy[6][10] = sin(theta);
    two_sites_energy[6][11] = cos(theta) - sin(theta);

    //<0;1|
    two_sites_energy[7][0] = 2.;
    two_sites_energy[7][1] = 0.;
    two_sites_energy[7][2] = 1.;
    two_sites_energy[7][3] = 1.;
    two_sites_energy[7][4] = 0.;
    two_sites_energy[7][5] = 0.;
    two_sites_energy[7][6] = 1.;
    two_sites_energy[7][7] = -D + sin(theta);
    two_sites_energy[7][8] = cos(theta);

    //<1;1|
    two_sites_energy[8][0] = 1.;
    two_sites_energy[8][1] = 1.;
    two_sites_energy[8][2] = 1.;
    two_sites_energy[8][3] = 1.;
    two_sites_energy[8][4] = 1.;
    two_sites_energy[8][5] = -2.*D + cos(theta) + sin(theta);
}

long double f_worldline_configuration_magnetization(int ** worldline_configuration) //Calculates the absolute value of the magnetization of a world line configuration
{
    int worldline_configuration_magnetization = 0;

    for (int t = 1; t < ( (2*trotter_num)+1); t++)
    {
        for (int x = 0; x < L; x++)
            worldline_configuration_magnetization += worldline_configuration[t][x];
    }

    return worldline_configuration_magnetization*1.;
}

void initial_worldline_configuration_M0_generator(int ** worldline_configuration) //Creates an initial configuration with straight world lines
{
	int spin_proyection;
  long double magnetization_test = 0.;

  do {
    for(int x = 0; x < L; x++)
    {
    	spin_proyection = random_int_0_2()-1;

        for(int t = 0; t < ( (2 * trotter_num) + 1 ); t++)
           worldline_configuration[t][x] = spin_proyection;
    }
    magnetization_test = f_worldline_configuration_magnetization(worldline_configuration);
  } while (magnetization_test != 0.);


}

void random_point(int &i, int &j) //A random position from the worldline configuration is selected. It does it such that its coordinates (i,j) are always both odd or even. The last 3 i are forbidden due to the boundary conditions imposed by the trace
{
   	//Random point in the worldline
    i = random_int_time_index();
    j = random_int_space_index();

    if ( (i%2 == 0 && j%2 != 0) || (i%2 != 0 && j%2 == 0) )
    {
        if (j == 0)
            j = L-1;

        else
            j = j-1;
    }
}

long double matrix_element_calculator2(int ** worldline_configuration, long double ** matrix_elements, int t, int x) //Calculates a matrix element (plaquette) given by t,x on a world line configuration
{
    int matrix_elements_value_start, aux = 0;

    long double bra1 = worldline_configuration[t][x], bra2 = worldline_configuration[t][(x+1)%L], ket1 = worldline_configuration[t+1][x], ket2 = worldline_configuration[t+1][(x+1)%L], matrix_element_value;

    for (int m = 0; m < two_sites_basis_size; m++)
    {
        if ( (matrix_elements[m][2] == bra1) && (matrix_elements[m][1] == bra2) )
        {
            matrix_elements_value_start = 3+( (int)matrix_elements[m][0] * 2);

            for (int n = 3; n < matrix_elements_value_start; n += 2)
            {

                if ( (matrix_elements[m][n] == ket1) && (matrix_elements[m][n+1] == ket2) )
                {
                    matrix_element_value = matrix_elements[m][matrix_elements_value_start + aux];

                    n = matrix_elements_value_start;
                }

                aux++;
            }

            m = two_sites_basis_size;
        }
    }

    return matrix_element_value;
}

    long double matrix_element_calculator_Splus(int ** worldline_configuration, long double ** matrix_elements, int t, int x) //Calculates a matrix element (plaquette) given by t,x on a world line configuration
    {
        int matrix_elements_value_start, aux = 0;

        long double bra1 = worldline_configuration[t][x], bra2 = worldline_configuration[t][(x+1)%L], ket1 = (worldline_configuration[t+1][x]+1), ket2 = worldline_configuration[t+1][(x+1)%L], matrix_element_value;

        for (int m = 0; m < two_sites_basis_size; m++)
        {
            if ( (matrix_elements[m][2] == bra1) && (matrix_elements[m][1] == bra2) )
            {
                matrix_elements_value_start = 3+( (int)matrix_elements[m][0] * 2);

                for (int n = 3; n < matrix_elements_value_start; n += 2)
                {
                    if ( (matrix_elements[m][n] == ket1) && (matrix_elements[m][n+1] == ket2) )
                    {
                        matrix_element_value = matrix_elements[m][matrix_elements_value_start + aux];

                        n = matrix_elements_value_start;
                    }

                    aux++;
                }

                m = two_sites_basis_size;
            }
        }

        return matrix_element_value;
    }

    long double matrix_element_calculator_Sminus(int ** worldline_configuration, long double ** matrix_elements, int t, int x) //Calculates a matrix element (plaquette) given by t,x on a world line configuration
    {
        int matrix_elements_value_start, aux = 0;

        long double bra1 = worldline_configuration[t][x], bra2 = worldline_configuration[t][(x+1)%L], ket1 = (worldline_configuration[t+1][x]-1), ket2 = worldline_configuration[t+1][(x+1)%L], matrix_element_value;

        for (int m = 0; m < two_sites_basis_size; m++)
        {
            if ( (matrix_elements[m][2] == bra1) && (matrix_elements[m][1] == bra2) )
            {
                matrix_elements_value_start = 3+( (int)matrix_elements[m][0] * 2);

                for (int n = 3; n < matrix_elements_value_start; n += 2)
                {

                    if ( (matrix_elements[m][n] == ket1) && (matrix_elements[m][n+1] == ket2) )
                    {
                        matrix_element_value = matrix_elements[m][matrix_elements_value_start + aux];

                        n = matrix_elements_value_start;
                    }

                    aux++;
                }

                m = two_sites_basis_size;
            }
        }

        return matrix_element_value;
    }

long double matrix_element_calculator(int ** worldline_configuration, long double ** matrix_elements, int t, int x) //Calculates a matrix element (plaquette) given by t,x on a world line configuration
{
    int matrix_elements_value_start, aux = 0;

    long double bra1 = worldline_configuration[t][x], bra2 = worldline_configuration[t][(x+1)%L], ket1 = worldline_configuration[t+1][x], ket2 = worldline_configuration[t+1][(x+1)%L];
    long double matrix_element_value = 1;

    for (int m = 0; m < two_sites_basis_size; m++)
    {
        if ( (matrix_elements[m][2] == bra1) && (matrix_elements[m][1] == bra2) )
        {
            matrix_elements_value_start = 3+( (int)matrix_elements[m][0] * 2);

            for (int n = 3; n < matrix_elements_value_start; n += 2)
            {

                if ( (matrix_elements[m][n] == ket1) && (matrix_elements[m][n+1] == ket2) )
                {
                    matrix_element_value = matrix_elements[m][matrix_elements_value_start + aux];

                    n = matrix_elements_value_start;
                }

                aux++;
            }

            m = two_sites_basis_size;
        }
    }

    return matrix_element_value;
}

long double local_weight(int ** worldline_configuration, long double ** matrix_elements, int i, int j) // Calculates the local weight (the product of the weight of four adjacent plaquettes) of a worldline configuration
{
	int t = i, x = j;

    //The weights of the four plaquettes that constitute the local weight are calculated and multiplied
    long double local_weight = matrix_element_calculator2(worldline_configuration, matrix_elements, t, x);

    if (j == 0)
    {
    	t = i+1; x = L-1;
        local_weight *= matrix_element_calculator2(worldline_configuration, matrix_elements, t, x);
    } else {
    	t = i+1; x = j-1;
        local_weight *= matrix_element_calculator2(worldline_configuration, matrix_elements, t, x);
    	}

    t = i+1; x = (j+1)%L;
    local_weight *= matrix_element_calculator2(worldline_configuration, matrix_elements, t, x);

    t = i+2; x = j;
    local_weight *= matrix_element_calculator2(worldline_configuration, matrix_elements, t, x);

    return local_weight;
}

void copy_worldline_configuration(int ** worldline_configuration1, int * worldline_configuration2, int i, int j) //Makes a copy 4 spin projections that are effectivel envolved in the update
{
    worldline_configuration2[0]=worldline_configuration1[i+1][j];
		worldline_configuration2[1]=worldline_configuration1[i+1][(j+1)%L];
		worldline_configuration2[2]=worldline_configuration1[i+2][j];
		worldline_configuration2[3]=worldline_configuration1[i+2][(j+1)%L];
}

void copy_worldline_configuration_2D(int ** worldline_configuration1, int ** worldline_configuration2) //Makes a copy of worldline_configuration1 into worldline_configuration2
{
    for (int t = 0; t < (2*trotter_num)+1; t++)
    {
        for (int x = 0; x < L; x++)
            worldline_configuration2[t][x] = worldline_configuration1[t][x];
    }
}

void worldline_configuration_update(int ** worldline_configuration, int * aux_worldline_configuration, long double ** matrix_elements, int i, int j) //Does a local update on a worldline configuration based on the transition rate. We want to find the possible updates, determined by the possible non-zero matrix elements, for the two initial states given by i,j and i,j+1 and randomly do one local update: Modify the four adjacent plaquettes determined by i,j while we respect all the boundary conditions
{
    int matrix_elements_number, random_update, aux = 0;

    long double * state_update = new long double [4];

    copy_worldline_configuration(worldline_configuration, aux_worldline_configuration,i,j);

    for (int m = 0; m < two_sites_basis_size; m++)
    {
        if ( (matrix_elements[m][2] == worldline_configuration[i][j]) && (matrix_elements[m][1] == worldline_configuration[i][(j+1)%L]) )
        {
            matrix_elements_number = (int)matrix_elements[m][0];

            if (matrix_elements_number == 2)
            {
            	if ( (matrix_elements[m][3] == worldline_configuration[i+1][j]) && (matrix_elements[m][4] == worldline_configuration[i+1][(j+1)%L]) )
            	{
            		worldline_configuration[i+1][j] = matrix_elements[m][5];
                	worldline_configuration[i+1][(j+1)%L] = matrix_elements[m][6];
            	}

            	else
            	{
            		worldline_configuration[i+1][j] = matrix_elements[m][3];
                worldline_configuration[i+1][(j+1)%L] = matrix_elements[m][4];
                }

  				worldline_configuration[i+2][j] = worldline_configuration[i+1][j];
    			worldline_configuration[i+2][(j+1)%L] = worldline_configuration[i+1][(j+1)%L];
            }

            else if (matrix_elements_number == 3)
            {
            	for (int n = 3; n < 9; n += 2)
            	{
            		if ( (matrix_elements[m][n] != worldline_configuration[i+1][j]) && (matrix_elements[m][n+1] != worldline_configuration[i+1][(j+1)%L]) )
            		{
            			state_update[aux] = matrix_elements[m][n];
            			aux++;

            			state_update[aux] = matrix_elements[m][n+1];
            			aux++;
            		}
            	}

            	random_update = random_int_0_1()*2;

                worldline_configuration[i+1][j] = state_update[random_update];
                worldline_configuration[i+1][(j+1)%L] = state_update[random_update+1];

  				worldline_configuration[i+2][j] = worldline_configuration[i+1][j];
    			worldline_configuration[i+2][(j+1)%L] = worldline_configuration[i+1][(j+1)%L];
            }

            m = two_sites_basis_size;
        }
    }

    delete[] state_update;
}

void copyback_worldline_configuration(int ** worldline_configuration1, int * worldline_configuration2, int i, int j) //Makes a copy 4 spin projections that are effectivel envolved in the update
{
    worldline_configuration1[i+1][j]=worldline_configuration2[0];
		worldline_configuration1[i+1][(j+1)%L]=worldline_configuration2[1];
		worldline_configuration1[i+2][j]=worldline_configuration2[2];
		worldline_configuration1[i+2][(j+1)%L]=worldline_configuration2[3];

}

void transition_rate(int ** worldline_configuration, int * aux_worldline_configuration, long double local_weight_i, long double local_weight_f, int i, int j) //If the updated configuration has a larger weight it is immediately accepted, if not, there is still a probability to do so. Accepting an update means copying it in worldline_configuration
{
	if ( !((local_weight_f/local_weight_i) >= random_real_0_1()) )
		copyback_worldline_configuration(worldline_configuration, aux_worldline_configuration, i, j);
}

void worldline_montecarlo(int ** worldline_configuration, int * aux_worldline_configuration, long double ** matrix_elements) //World line Monte Carlo: after the world line configuration has been created, we select a random position in it, measure the local weight, do a local update, measure the local weight again and depending on the transition rate, the updates are accepted or rejected
{
    int i, j;
    long double local_weight_i, local_weight_f;

    random_point(i, j);

    local_weight_i = local_weight(worldline_configuration, matrix_elements, i, j);

    worldline_configuration_update(worldline_configuration, aux_worldline_configuration, matrix_elements, i, j);

    local_weight_f = local_weight(worldline_configuration, matrix_elements, i, j);

    if (local_weight_f != 0){
			if ( !((local_weight_f/local_weight_i) >= random_real_0_1()) )
				copyback_worldline_configuration(worldline_configuration, aux_worldline_configuration, i, j);
		}
}

long double total_worldline_weight(int ** worldline_configuration, long double ** matrix_elements) //Calculates the total weight of a world line configuration by multiplying all of its plaquettes. First it calculates the even,even plaquettes and then the odd,odd
{
    long double total_weight = 1.;

    for (int even_odd = 0; even_odd <= 1; even_odd++)
    {
        for (int t = even_odd; t < (2*trotter_num); t += 2)
        {
            for (int x = even_odd; x < L; x += 2){
               total_weight *= matrix_element_calculator(worldline_configuration, matrix_elements, t, x);
             }
        }
    }

    return abs(total_weight);
}

void save_configuration(int ** worldline_montecarlo, std::ofstream& file)
{
  for(int t = 0; t < ( (2*trotter_num)+1 ); t++){
    for (int x = 0; x < L ; x++)
      file<<worldline_montecarlo[t][x]<<" ";

    file<<endl;
  }
}

void site_to_state(int ** worldline_configuration, int t, int x, long double &bra1, long double &bra2, long double &ket1, long double &ket2) //Transforms the coordinate of a plaquette into bras and kets
{
    bra1 = 1.*worldline_configuration[t][x];
    bra2 = 1.*worldline_configuration[t][(x+1)%L];
    ket1 = 1.*worldline_configuration[t+1][x];
    ket2 = 1.*worldline_configuration[t+1][(x+1)%L];
}

void f_best_worldline_configuration(int ** worldline_configuration, int ** best_worldline_configuration, long double worldline_configuration_weight, long double best_worldline_configuration_weight, int &aux_first_worldline_configuration_counter)
{
    if (aux_first_worldline_configuration_counter  == 0)
    {
        aux_first_worldline_configuration_counter++;

        best_worldline_configuration_weight = worldline_configuration_weight;

        copy_worldline_configuration_2D(worldline_configuration, best_worldline_configuration);
    }

    else
    {
    	if (worldline_configuration_weight > best_worldline_configuration_weight)
    	{
    		best_worldline_configuration_weight = worldline_configuration_weight;

    		copy_worldline_configuration_2D(worldline_configuration, best_worldline_configuration);
    	}
    }
}

    long double f_worldline_configuration_energy(int ** worldline_configuration, long double ** matrix_elements, long double ** two_sites_energy) //Calculates the expected value of the Hamiltonian (mean energy) based on a world line configuration
    {
        int matrix_elements_number, matrix_elements_value_start, aux;

        long double bra1, bra2, ket1, ket2, worldline_configuration_energy = 0., site_energy, site_denominator, matrix_element;

        for (int even_odd = 0; even_odd <= 1; even_odd++)
        {
            for (int t = even_odd; t < (2*trotter_num); t += 2)
            {
                for (int x = even_odd; x < L; x += 2)
                {
                    site_to_state(worldline_configuration, t, x, bra1, bra2, ket1, ket2);

                    aux = 0; site_energy = 0;

                    site_denominator = matrix_element_calculator2(worldline_configuration, matrix_elements, t, x);

                    for (int m = 0; m < two_sites_basis_size; m++)
                    {

                        if ( (two_sites_energy[m][2] == bra1) && (two_sites_energy[m][1] == bra2) )
                        {
                            matrix_elements_number = (int)two_sites_energy[m][0];

                            matrix_elements_value_start = 3+( matrix_elements_number * 2);

                            for (int n = 3; n < matrix_elements_value_start; n += 2)
                            {
                                ket1 = two_sites_energy[m][n];
                                ket2 = two_sites_energy[m][n+1];

                                matrix_element = matrix_element_calculator2(worldline_configuration, matrix_elements, t, x);

                                site_energy += two_sites_energy[m][matrix_elements_value_start + aux] * matrix_element;

                                aux++;
                            }

                            m = two_sites_basis_size;
                        }
                    }

                    worldline_configuration_energy += site_energy/site_denominator;
                }
            }
        }

        return worldline_configuration_energy;
    }

    long double f_worldline_configuration_Sx(int ** worldline_configuration, long double ** matrix_elements, long double ** two_sites_energy) //Calculates the expected value of the Hamiltonian (mean energy) based on a world line configuration
    {
        int matrix_elements_number, matrix_elements_value_start;

        long double bra1, bra2, ket1, ket2, worldline_configuration_Sx = 0., site_energy, site_denominator, matrix_element_plus = 0, matrix_element_minus = 0;
        long double Splus_coefficient = 0., Sminus_coefficient = 0;

        for (int even_odd = 0; even_odd <= 1; even_odd++)
        {
            for (int t = even_odd; t < (2*trotter_num); t += 2)
            {
                for (int x = even_odd; x < L; x += 2)
                {

                    site_to_state(worldline_configuration, t, x, bra1, bra2, ket1, ket2);

                    site_denominator = matrix_element_calculator2(worldline_configuration, matrix_elements, t, x);

                    Splus_coefficient = sqrt(ket1+1);
                    if (ket1 == -1){
                        Sminus_coefficient = 0;
                    } else {
                      Sminus_coefficient = sqrt(ket1);
                    }

                    if (!(Splus_coefficient == 0 && Sminus_coefficient == 0)){

                      matrix_element_plus = matrix_element_calculator_Splus(worldline_configuration, matrix_elements, t, x);
                      matrix_element_minus = matrix_element_calculator_Sminus(worldline_configuration, matrix_elements, t, x);

                      worldline_configuration_Sx +=  (matrix_element_plus*Splus_coefficient + matrix_element_minus*Sminus_coefficient)/(1.*site_denominator);
                    }
                }
            }
        }
        return worldline_configuration_Sx;

    }

    long double av_f_worldline_configuration_magnetization(int ** worldline_configuration) //Calculates the absolute value of the magnetization of a world line configuration
    {
        int worldline_configuration_magnetization = 0;

        for (int t = 1; t < ( (2*trotter_num)+1); t++)
        {
            for (int x = 0; x < L; x++)
                worldline_configuration_magnetization += worldline_configuration[t][x];
        }

        return abs(worldline_configuration_magnetization)*1.;
    }


    void getBestConfig(string filename, int **worldline_configuration)
    {
      ifstream best_config;
      best_config.open(filename);
      string line = "", temp = "";
      int row = (2*trotter_num)+1, col = L;

      if(best_config.is_open()){
        int r = 0, c = 0;

        while (r < row) {
          getline(best_config,line);
          if(line != ""){
            c = 0;
            for(int i = 0; i < line.length(); i++){
              if(line[i] != ' '){
                temp += line[i];
              } else {
                worldline_configuration[r][c] = stoi(temp);
                temp = "";
                c++;
              }
            }
          }
          r++;
        }
      } else {
        cout<<"No opened filed!!"<<endl;
      }
      best_config.close();
    }

    void f_magnetization_site_profile(int ** worldline_configuration, long double ** magnetization_profile, long double scaled_worldline_configuration_weight)
    {
    int minus_one_counter, cero_counter, plus_one_counter;

    for (int x = 0; x < L; x++)
    {
    	minus_one_counter = 0, cero_counter = 0, plus_one_counter = 0;

	    for (int t = 1; t < ((2*trotter_num)+1); t++)
	    {
	        if (worldline_configuration[t][x] == -1)
	            minus_one_counter++;

	        else if (worldline_configuration[t][x] == 0)
	            cero_counter++;

	        else if (worldline_configuration[t][x] == 1)
	            plus_one_counter++;
	    }

	    magnetization_profile[0][x] += (scaled_worldline_configuration_weight*minus_one_counter);
    	magnetization_profile[1][x] += (scaled_worldline_configuration_weight*cero_counter);
    	magnetization_profile[2][x] += (scaled_worldline_configuration_weight*plus_one_counter);
	}
}

    void f_worldline_configuration_sziszj(int ** worldline_configuration, long double * sziszj, long double scaled_worldline_configuration_weight)
    {
    long double sziszj_aux;

    for (int x = 0; x < L/2; x++)
    {
        sziszj_aux = 0;

        for (int t = 1; t < ( (2*trotter_num)+1); t++)
            sziszj_aux += (worldline_configuration[t][0]*worldline_configuration[t][x]);

        sziszj[x] += (scaled_worldline_configuration_weight*sziszj_aux);
    }
}

    long double f_worldline_configuration_splussminus(int ** worldline_configuration)
    {
    long double splussminus = 0.;

    for(int t = 1; t < ( (2 * trotter_num) + 1); t++)
    {
        for(int x = 0; x < L; x++)
        	splussminus += (4. - (2.*worldline_configuration[t][x]*worldline_configuration[t][x]) );
    }


    return splussminus;
}

    long double f_worldline_configuration_chirality(int ** worldline_configuration)
    {
    long double chirality = 0.;

    for(int t = 1; t < ( (2 * trotter_num) + 1); t++)
    {
        for(int x = 0; x < L; x++)
        	chirality += ((3.*worldline_configuration[t][x]*worldline_configuration[t][x]) - 2.);
    }
    return chirality;
}

    void f_worldline_configuration_splussminusisplussminusj(int ** worldline_configuration, long double * splussminusisplussminusj, long double scaled_worldline_configuration_weight)
    {
    long double splussminusisplussminusj_aux;

    for (int x = 0; x < L/2; x++)
    {
        splussminusisplussminusj_aux = 0;

        for (int t = 1; t < ( (2*trotter_num)+1); t++)
            splussminusisplussminusj_aux += (4. -2.*worldline_configuration[t][0]*worldline_configuration[t][0] -2.*worldline_configuration[t][x]*worldline_configuration[t][x] +2.*worldline_configuration[t][0] +2.*worldline_configuration[t][x] + worldline_configuration[t][0]*worldline_configuration[t][0]*worldline_configuration[t][x]*worldline_configuration[t][x] -worldline_configuration[t][0]*worldline_configuration[t][0]*worldline_configuration[t][x] -worldline_configuration[t][0]*worldline_configuration[t][x]*worldline_configuration[t][x] +worldline_configuration[t][0]*worldline_configuration[t][x] );

        splussminusisplussminusj[x] += (scaled_worldline_configuration_weight*splussminusisplussminusj_aux);
    }
}

    long double f_worldline_configuration_totalnumberofparticles(int ** worldline_configuration)
    {
      int minus_one_counter = 0, zero_counter = 0, plus_one_counter = 0;
      long double total_number_of_particles = 0.;

      for (int x = 0; x < L; x++)
      {
        minus_one_counter = 0, zero_counter = 0, plus_one_counter = 0;

        for (int t = 1; t < ((2 * trotter_num) + 1); t++)
          {
            if (worldline_configuration[t][x] == -1)
              minus_one_counter++;

              else if (worldline_configuration[t][x] == 0)
                zero_counter++;

                else if (worldline_configuration[t][x] == 1)
                  plus_one_counter++;
          }


          total_number_of_particles += (minus_one_counter + zero_counter + plus_one_counter)*1.;

      }


      return total_number_of_particles;
    }

    long double f_worldline_configuration_squaredtotalnumberofparticles (int ** worldline_configuration)
    {
      int minus_one_counter = 0, zero_counter = 0, plus_one_counter = 0;
      long double squared_total_number_of_particles = 0., aux_total_number_of_particles = 0.;

      for (int t = 1; t < ((2 * trotter_num) + 1); t++)
      {
        minus_one_counter = 0., zero_counter = 0., plus_one_counter = 0.;
        for (int x = 0; x < L; x++)
          {
            if (worldline_configuration[t][x] == -1)
              minus_one_counter++;

              else if (worldline_configuration[t][x] == 0)
                zero_counter++;

                else if (worldline_configuration[t][x] == 1)
                  plus_one_counter++;
          }

          aux_total_number_of_particles += 1.*(minus_one_counter + zero_counter + plus_one_counter)*(minus_one_counter + zero_counter + plus_one_counter);

      }

      squared_total_number_of_particles = aux_total_number_of_particles*1.;

      return squared_total_number_of_particles;

    }

long double f_worldline_configuration_susceptibility(int ** worldline_configuration){

  long double worldline_configuration_susceptibility = 0.0L;

  for (int t = 1; t < ( (2*trotter_num)+1); t++){

    for (int x = 0; x < L; x++){

      worldline_configuration_susceptibility += worldline_configuration[t][x]*worldline_configuration[t][x];
    }
  }

  return worldline_configuration_susceptibility;
}




int main() {

  cout << "------------------------------------------------------" << endl;
  cout << "SYSTEM AND PHASE DATA." << endl;
  cout << "Beta = " << beta0 << ", m = " << trotter_num << ", DeltaTau = " << delta_tau << ", L = " << L << endl;
  cout << phase << " phase, theta = " << theta1 << ", D = " << D << ", mu = " << mu << endl;
  cout << "------------------------------------------------------" << endl;

  int row_config, col_config;
  long double average_worldline_configuration_weight = 0.0L, scale_factor = 0.0L, scaled_worldline_configuration_weight = 0.0L, scaled_added_worldline_configuration_weight = 0.0L, final_average_worldline_configuration_weight = 0.0L;
  long double worldline_configuration_energy = 0.0L, worldline_configuration_magnetization = 0.0L, worldline_configuration_susceptibility = 0.0L, worldline_configuration_splussminus = 0.0L, worldline_configuration_chirality =0.0L, worldline_configuration_totalnumberofparticles = 0.0L, worldline_configuration_squaredtotalnumberofparticles = 0.0L, worldline_configuration_Sx = 0.0L;
  long double  final_worldline_configuration_energy = 0.0L, final_worldline_configuration_magnetization = 0.0L, final_worldline_configuration_susceptibility = 0.0L, final_worldline_configuration_splussminus=0.0L, final_worldline_configuration_chirality=0.0L, final_worldline_configuration_totalnumberofparticles = 0.0L, final_worldline_configuration_squaredtotalnumberofparticles = 0.0L, final_worldline_configuration_Sx = 0.0L;
  long double var_totalnumberofparticles = 0.0L;

  long double worldline_configuration_weight =0.0L, best_worldline_configuration_weight = 0.0L;

  long double ** matrix_elements = new long double * [two_sites_basis_size]; //2-D array for the plaquettes
  long double ** two_sites_energy = new long double * [two_sites_basis_size]; //2-D array for the Hamiltonian

  for (int m = 0; m < two_sites_basis_size; m++){ 

    matrix_elements[m] = new long double [max_vector_size];
    two_sites_energy[m] = new long double [max_vector_size];
  }

  //To asign the respective plaquetttes and Hamiltonian values in the arrays
  create_matrix_elements(matrix_elements, D, theta);
  create_two_sites_energy(two_sites_energy, D, theta);

  int ** worldline_configuration = new int * [(2*trotter_num)+1]; //2-D array for the classical effective system
  for (int t = 0; t < (2*trotter_num)+1; t++){
      
    worldline_configuration[t] = new int [L];
    for(int x = 0; x < L; x++){
        
      worldline_configuration[t][x]=0;
    }
  }

  int * aux_worldline_configuration = new int [4]; //1-D array that saves the 4 spin projections involved in the update
  for(int i=0; i<4 ; i++){

    aux_worldline_configuration[i]=9;
  }

  long double ** magnetization_profile = new long double * [3]; //2-D array of (3*L) dimension. Each element has how many particles of each spin projection are for the correspondent lattice site

  for (int m = 0; m < 3; m++){

    magnetization_profile[m] = new long double [L];
    for (int n = 0; n < L; n++){

      magnetization_profile[m][n] = 0.0L;
    }
  }

    long double ** final_magnetization_profile = new long double * [3];

    for (int m = 0; m < 3; m++){

      final_magnetization_profile[m] = new long double [L];
      for (int n = 0; n < L; n++){

        final_magnetization_profile[m][n] = 0.0L;
      }
    }

    long double * SziSzj = new long double [L/2];
    long double * final_SziSzj = new long double [L/2];

    long double * SplusSminusi_SplusSminusj = new long double [L/2];
    long double * final_SplusSminusi_SplusSminusj = new long double [L/2];

    ofstream file1, file2, file3, file4;
    file1.open("Magnetization_Profile_"+phase+"_L30_m"+std::to_string(trotter_num)+"_mu"+std::to_string(mu)+"_D"+std::to_string(D)+"_theta"+std::to_string(theta1)+"_beta"+std::to_string(beta0)+".dat");
    file2.open("Local_Observables_"+phase+"_L30_m"+std::to_string(trotter_num)+"_mu"+std::to_string(mu)+"_D"+std::to_string(D)+"_theta"+std::to_string(theta1)+"_beta"+std::to_string(beta0)+".dat");
    file3.open("SziSzj_"+phase+"_L30_m"+std::to_string(trotter_num)+"_mu"+std::to_string(mu)+"_D"+std::to_string(D)+"_theta"+std::to_string(theta1)+"_beta"+std::to_string(beta0)+".dat");
    file4.open("S+S-iS+S-j_"+phase+"_L30_m"+std::to_string(trotter_num)+"_mu"+std::to_string(mu)+"_D"+std::to_string(D)+"_theta"+std::to_string(theta1)+"_beta"+std::to_string(beta0)+".dat");

    string filename = "";

    //Takes experiments_number of experiments aka configurations generated for the same phase.
    for (int i = 0; i < experiments_number ; i++)
    {
      cout<<"Measuring on Config "<<i<<endl;
      filename = "BestWLC_"+phase+"_L"+std::to_string(L)+"_m"+std::to_string(trotter_num)+"_mu"+std::to_string(mu)+"_D"+std::to_string(D)+"_theta"+std::to_string(theta1)+"_beta"+std::to_string(beta0)+"_"+std::to_string(i)+".dat";

      getBestConfig(filename, worldline_configuration); //We recover the saved best_worldline_configuration and place it into worldline_configuration

      for(int MCS_counter = 0; MCS_counter < 50000000; MCS_counter++) {
        worldline_montecarlo(worldline_configuration, aux_worldline_configuration, matrix_elements);
      }


      for (int MCS_counter = 0; MCS_counter < (MCS*thermalization) ; MCS_counter++)
      {
        worldline_montecarlo(worldline_configuration, aux_worldline_configuration, matrix_elements);

        worldline_configuration_weight = total_worldline_weight(worldline_configuration, matrix_elements);
        average_worldline_configuration_weight =+ worldline_configuration_weight;

        if (MCS_counter == 0)
			    scale_factor = worldline_configuration_weight;


        scaled_worldline_configuration_weight = worldline_configuration_weight/scale_factor;

        scaled_added_worldline_configuration_weight += scaled_worldline_configuration_weight;


        worldline_configuration_energy += scaled_worldline_configuration_weight*f_worldline_configuration_energy(worldline_configuration, matrix_elements, two_sites_energy);
        worldline_configuration_magnetization += scaled_worldline_configuration_weight*f_worldline_configuration_magnetization(worldline_configuration);
        worldline_configuration_susceptibility += scaled_worldline_configuration_weight*f_worldline_configuration_susceptibility(worldline_configuration);
        worldline_configuration_splussminus += scaled_worldline_configuration_weight*f_worldline_configuration_splussminus(worldline_configuration);
    		worldline_configuration_chirality += scaled_worldline_configuration_weight*f_worldline_configuration_chirality(worldline_configuration);
        worldline_configuration_totalnumberofparticles += scaled_worldline_configuration_weight*f_worldline_configuration_totalnumberofparticles(worldline_configuration);
        worldline_configuration_squaredtotalnumberofparticles += scaled_worldline_configuration_weight*f_worldline_configuration_squaredtotalnumberofparticles(worldline_configuration);

        f_magnetization_site_profile(worldline_configuration, magnetization_profile, scaled_worldline_configuration_weight);
        f_worldline_configuration_sziszj(worldline_configuration, SziSzj, scaled_worldline_configuration_weight);
        f_worldline_configuration_splussminusisplussminusj(worldline_configuration, SplusSminusi_SplusSminusj, scaled_worldline_configuration_weight);
      }

      final_average_worldline_configuration_weight += (average_worldline_configuration_weight/(MCS*thermalization) );

      final_worldline_configuration_energy += (worldline_configuration_energy/(scaled_added_worldline_configuration_weight*L*trotter_num) );
      final_worldline_configuration_magnetization += (worldline_configuration_magnetization/(scaled_added_worldline_configuration_weight*2.*L*trotter_num) );
      final_worldline_configuration_susceptibility += worldline_configuration_susceptibility/(scaled_added_worldline_configuration_weight*2.*L*trotter_num);
      final_worldline_configuration_splussminus += (worldline_configuration_splussminus/(scaled_added_worldline_configuration_weight*2.*L*trotter_num) );
      final_worldline_configuration_chirality += (worldline_configuration_chirality/(1.*scaled_added_worldline_configuration_weight*2.*L*trotter_num) );
      final_worldline_configuration_totalnumberofparticles += (worldline_configuration_totalnumberofparticles/(1.*scaled_added_worldline_configuration_weight*2.*trotter_num));
      final_worldline_configuration_squaredtotalnumberofparticles += (worldline_configuration_squaredtotalnumberofparticles/(1.*scaled_added_worldline_configuration_weight*2.*trotter_num));

      for (int x = 0; x < L; x++)
      {
        final_magnetization_profile[0][x] += (magnetization_profile[0][x]/(scaled_added_worldline_configuration_weight*2.*trotter_num) );
        final_magnetization_profile[1][x] += (magnetization_profile[1][x]/(scaled_added_worldline_configuration_weight*2.*trotter_num) );
        final_magnetization_profile[2][x] += (magnetization_profile[2][x]/(scaled_added_worldline_configuration_weight*2.*trotter_num) );

        magnetization_profile[0][x]=0.;
        magnetization_profile[1][x]=0.;
        magnetization_profile[2][x]=0.;
      }

      for (int x=0; x < L/2; x++)
      {
        final_SziSzj[x] += (SziSzj[x]/(scaled_added_worldline_configuration_weight*2.*trotter_num));
        final_SplusSminusi_SplusSminusj[x] += (SplusSminusi_SplusSminusj[x]/(scaled_added_worldline_configuration_weight*2.*trotter_num));

        SziSzj[x] = 0.;
        SplusSminusi_SplusSminusj[x] = 0.;
      }

      //Since we start with a different configurations, these values should be zero again.
      average_worldline_configuration_weight = 0.;
      worldline_configuration_energy = 0.;
      worldline_configuration_magnetization = 0.;
      worldline_configuration_susceptibility = 0.;
      worldline_configuration_splussminus = 0.;
      worldline_configuration_chirality = 0.;
      scaled_worldline_configuration_weight = 0.;
      scaled_added_worldline_configuration_weight =0.;
      worldline_configuration_totalnumberofparticles = 0.;
      worldline_configuration_squaredtotalnumberofparticles = 0.;
    }


    //Saving final results
    for (int x = 0; x < L; x++)
    {
      final_magnetization_profile[0][x] /= experiments_number;
      final_magnetization_profile[1][x] /= experiments_number;
      final_magnetization_profile[2][x] /= experiments_number;

      file1 << x << " ";

      for(int m=0; m < 3; m++)
        file1 << final_magnetization_profile[m][x] << " ";

      file1<<endl;
    }

    for (int x = 0; x < L/2; x++)
    {
      final_SziSzj[x] /= experiments_number;
      final_SplusSminusi_SplusSminusj[x] /= experiments_number;

      file3 << x << " " << final_SziSzj[x]<<endl;
      file4 << x << " " << final_SplusSminusi_SplusSminusj[x]<<endl;
    }

    final_average_worldline_configuration_weight /= experiments_number;

    final_worldline_configuration_energy /= experiments_number;
    final_worldline_configuration_magnetization /= experiments_number;
    final_worldline_configuration_susceptibility /= experiments_number;
    final_worldline_configuration_splussminus /= experiments_number;
    final_worldline_configuration_chirality /= experiments_number;
    final_worldline_configuration_totalnumberofparticles /= experiments_number;
    final_worldline_configuration_squaredtotalnumberofparticles /= experiments_number;

    var_totalnumberofparticles = final_worldline_configuration_squaredtotalnumberofparticles - (final_worldline_configuration_totalnumberofparticles*final_worldline_configuration_totalnumberofparticles);
    var_totalnumberofparticles /= experiments_number;
    //saving order: total_weight | log total weight | energy | magnetization | S+S- | chirality | N | N² | Var(N)
    file2 << final_average_worldline_configuration_weight << " " << log(final_average_worldline_configuration_weight) << " " << final_worldline_configuration_energy << " " << final_worldline_configuration_magnetization << " " << final_worldline_configuration_splussminus << " " << final_worldline_configuration_chirality << " "<<final_worldline_configuration_Sx << " " << final_worldline_configuration_totalnumberofparticles << " " << final_worldline_configuration_squaredtotalnumberofparticles << " " << var_totalnumberofparticles << " " << final_worldline_configuration_susceptibility << endl;

    file1.close();
    file2.close();
    file3.close();
    file4.close();

    for(int m = 0; m < 3; m++)
       	delete[] magnetization_profile[m];

    delete[] magnetization_profile;

    delete[] SziSzj;
    delete[] SplusSminusi_SplusSminusj;

    for(int t = 0; t < (2*trotter_num)+1; t++)
            delete[] worldline_configuration[t];

            delete[] worldline_configuration;

            delete[] aux_worldline_configuration;

    for(int m = 0; m < two_sites_basis_size; m++)
      {
        delete[] matrix_elements[m];
        delete[] two_sites_energy[m];
      }
    	delete[] matrix_elements;
      delete[] two_sites_energy;
  

  return 0;
}
