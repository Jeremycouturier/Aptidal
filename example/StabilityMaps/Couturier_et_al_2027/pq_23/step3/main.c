/*
               AAA                PPPPPPPPPPPPPPPPP    TTTTTTTTTTTTTTTTTTTTTTT IIIIIIIIII DDDDDDDDDDDDD                   AAA                LLLLLLLLLLL             
              A:::A               P::::::::::::::::P   T:::::::::::::::::::::T I::::::::I D::::::::::::DDD               A:::A               L:::::::::L             
             A:::::A              P::::::PPPPPP:::::P  T:::::::::::::::::::::T I::::::::I D:::::::::::::::DD            A:::::A              L:::::::::L             
            A:::::::A             PP:::::P     P:::::P T:::::TT:::::::TT:::::T II::::::II DDD:::::DDDDD:::::D          A:::::::A             LL:::::::LL             
           A:::::::::A              P::::P     P:::::P TTTTTT  T:::::T  TTTTTT   I::::I     D:::::D    D:::::D        A:::::::::A              L:::::L               
          A:::::A:::::A             P::::P     P:::::P         T:::::T           I::::I     D:::::D     D:::::D      A:::::A:::::A             L:::::L               
         A:::::A A:::::A            P::::PPPPPP:::::P          T:::::T           I::::I     D:::::D     D:::::D     A:::::A A:::::A            L:::::L               
        A:::::A   A:::::A           P:::::::::::::PP           T:::::T           I::::I     D:::::D     D:::::D    A:::::A   A:::::A           L:::::L               
       A:::::A     A:::::A          P::::PPPPPPPPP             T:::::T           I::::I     D:::::D     D:::::D   A:::::A     A:::::A          L:::::L               
      A:::::AAAAAAAAA:::::A         P::::P                     T:::::T           I::::I     D:::::D     D:::::D  A:::::AAAAAAAAA:::::A         L:::::L               
     A:::::::::::::::::::::A        P::::P                     T:::::T           I::::I     D:::::D     D:::::D A:::::::::::::::::::::A        L:::::L               
    A:::::AAAAAAAAAAAAA:::::A       P::::P                     T:::::T           I::::I     D:::::D    D:::::D A:::::AAAAAAAAAAAAA:::::A       L:::::L         LLLLLL
   A:::::A             A:::::A    PP::::::PP                 TT:::::::TT       II::::::II DDD:::::DDDDD:::::D A:::::A             A:::::A    LL:::::::LLLLLLLLL:::::L
  A:::::A               A:::::A   P::::::::P                 T:::::::::T       I::::::::I D:::::::::::::::DD A:::::A               A:::::A   L::::::::::::::::::::::L
 A:::::A                 A:::::A  P::::::::P                 T:::::::::T       I::::::::I D::::::::::::DDD  A:::::A                 A:::::A  L::::::::::::::::::::::L
AAAAAAA                   AAAAAAA PPPPPPPPPP                 TTTTTTTTTTT       IIIIIIIIII DDDDDDDDDDDDD    AAAAAAA                   AAAAAAA LLLLLLLLLLLLLLLLLLLLLLLL
*/

/**************************************************************************************/
/**************************************************************************************/
/**************************************************************************************/
/******** @file    main.c                                                      ********/
/******** @brief   Stability map of the 4:6:9 chain                            ********/
/******** @author  Jérémy COUTURIER <jeremycouturier.com>                      ********/
/********                                                                      ********/
/******** @section LICENSE                                                     ********/
/******** Copyright (c) 2026 Jérémy COUTURIER                                  ********/
/********                                                                      ********/
/******** Aptidal is free software. You can redistribute it and/or modify      ********/
/******** it under the terms of the GNU General Public License as published by ********/
/******** the Free Software Foundation, either version 3 of the License, or    ********/
/******** (at your option) any later version.                                  ********/
/********                                                                      ********/
/******** Aptidal is distributed in the hope that it will be useful,           ********/
/******** but WITHOUT ANY WARRANTY; without even the implied warranty of       ********/
/******** MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the         ********/
/******** GNU General Public License for more details.                         ********/
/********                                                                      ********/
/******** You should have received a copy of the GNU General Public License    ********/
/******** along with Aptidal. If not, see <http://www.gnu.org/licenses/>.      ********/
/**************************************************************************************/
/**************************************************************************************/
/**************************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <errno.h>
#include <unistd.h>
#include <stdint.h>
#include <string.h>
#include "parameters.h"
#include "structure.h"
#include "coefficients.h"
#include "transformation.h"
#include "calculus.h"
#include "intpla.h"



int main(){

      init();
      transformation_display();

      int i, j;
      typ X[Nd*how_many_planet + 1];
      typ n[how_many_planet + 1];


      /******** Making the stability map of the 4:6:9 chain (Fig. 5 of Couturier et al. 2027). Delta_2P1R on X-axis, Sigma on Y-axis ********/
      /******** Each column of the map is a libration center of the file LibCen.txt. Moving vertically, Phi = Lbd1/p varies          ********/
      /******** while Gamma = (p+q)/p*Lbd1 + Lbd2 and Upsilon = Lbd1 + Lbd2 + Lbd3 are kept constant                                 ********/
      typ Lbd1, Lbd2, Lbd3, lbd1, lbd2, lbd3, g1, g2, g3, D1, D2, D3, Phi, Gamma, Upsilon, Phi_lc, nu3, lambda, n1_1, n2_1, n3_1, n1_2, n2_2, n3_2, B, P;
      typ X_old[Nd*how_many_planet + 1];
      typ freq[2][how_many_planet];
      int n_vertical = 539; //The map has 2*n_vertical + 1 pixels vertically
      typ * diffusion_rate;
      typ * n1n2;
      typ * n3n2;
      diffusion_rate = (typ *)malloc((2*n_vertical + 1)*sizeof(typ));
      n1n2 = (typ *)malloc((2*n_vertical + 1)*sizeof(typ));
      n3n2 = (typ *)malloc((2*n_vertical + 1)*sizeof(typ));
      if (diffusion_rate == NULL || n1n2 == NULL || n3n2 == NULL){
            fprintf(stderr, "\nError : Cannot allocate memory for array.\n");
            abort();
      }
      typ p = 2.;
      typ q = 3.;
      char LibCenPath[800];
      char out_diffusion[800];
      char out_n1n2[800];
      char out_n3n2[800];
      strcpy(LibCenPath, pth);
      strcat(LibCenPath, "LibCen.txt");
      strcpy(out_diffusion, pth);
      strcat(out_diffusion, "diffusion.txt");
      strcpy(out_n1n2, pth);
      strcat(out_n1n2, "n1n2.txt");
      strcpy(out_n3n2, pth);
      strcat(out_n3n2, "n3n2.txt");
      //The columns of diffusion.txt are n1/n2, Delta_2P1R, Sig_lc, B, Phi_lc, Gamma, Upsilon, diff rate at Sigma = Sig_lc - 8, ..., diff rate at Sig_lc, ..., diff rate at Sig_lc + 8
      FILE * file_diffusion = fopen(out_diffusion, "w");
      FILE * file_n1n2 = fopen(out_n1n2, "w");
      FILE * file_n3n2 = fopen(out_n3n2, "w");
      if (file_diffusion == NULL || file_n1n2 == NULL || file_n3n2 == NULL){
            fprintf(stderr, "\nError : Cannot create the output files.\n");
            abort();
      }
      typ * data = NULL;
      int n_data;
      data = readFromFile(LibCenPath, &n_data);
      if (n_data % 19 != 0){
            fprintf(stderr, "\nError : The file must have exactly 19 columns per line.\n");
            abort();
      }
      int n_lines = n_data/19;
      typ n1n2_before = 0.;
      int pixel = 0;
      for (i = 0; i < n_lines; i = i + 1){
            n1n2_before = data[19*i];
            pixel ++;
            printf("\ni = %d, pixel = %d, n1/n2 = %.12g\n\n", i, pixel, (double) n1n2_before);
            // Getting the old coordinates at the libration centers
            lbd1 = fmod(data[19*i + 7],  2.*M_PI); g1 = fmod(data[19*i + 8],  2.*M_PI); Lbd1 = data[19*i + 9];  D1 = data[19*i + 10];
            lbd2 = fmod(data[19*i + 11], 2.*M_PI); g2 = fmod(data[19*i + 12], 2.*M_PI); Lbd2 = data[19*i + 13]; D2 = data[19*i + 14];
            lbd3 = fmod(data[19*i + 15], 2.*M_PI); g3 = fmod(data[19*i + 16], 2.*M_PI); Lbd3 = data[19*i + 17]; D3 = data[19*i + 18];
            nu3    = data[19*i + 1];
            B      = data[19*i + 5];
            lambda = data[19*i + 6];
            P = 4.*max(fabs(2.*M_PI/nu3), 2.*M_PI/lambda); //Integration length. Will never be enough at the separatrix
            Phi_lc = Lbd1/p;  Gamma = (p+q)*Lbd1/p + Lbd2;  Upsilon = Lbd1 + Lbd2 + Lbd3;
            fprintf(file_diffusion, FMT16 " " FMT16 " " FMT16 " " FMT16 " " FMT16 " " FMT16 " " FMT16, data[19*i], data[19*i + 2], data[19*i + 3], B, Phi_lc, Gamma, Upsilon);
            // Moving vertically from the libration center
            printf("    j = ");
            #pragma omp parallel for num_threads(36) private(Phi, Lbd1, Lbd2, Lbd3, X_old, freq, n1_1, n2_1, n3_1, n1_2, n2_2, n3_2) shared(diffusion_rate, n1n2, n3n2)
            for (j = -n_vertical; j <= n_vertical; j = j + 1){
                  printf("%d,", j);
                  Phi  = Phi_lc + 8.*B*((typ) j)/((typ) n_vertical); //Sigma = Sig_lc + 8*j/n_vertical
                  Lbd1 = p*Phi;
                  Lbd2 = Gamma - (p+q)*Phi;
                  Lbd3 = q*Phi - Gamma + Upsilon;
                  X_old[1] = lbd1; X_old[2]  = g1; X_old[3]  = Lbd1; X_old[4]  = D1;
                  X_old[5] = lbd2; X_old[6]  = g2; X_old[7]  = Lbd2; X_old[8]  = D2;
                  X_old[9] = lbd3; X_old[10] = g3; X_old[11] = Lbd3; X_old[12] = D3;
                  FundamentalFrequency(0.03125, P, X_old, 2, 2, freq, 4); //SABA2 with timestep 2^-5 and Hanning filter of order 4. Two halves of length 2*P
                  n1_1 = freq[0][0];
                  n1_2 = freq[1][0];
                  n2_1 = freq[0][1];
                  n2_2 = freq[1][1];
                  n3_1 = freq[0][2];
                  n3_2 = freq[1][2];
                  diffusion_rate[j + n_vertical] = (fabs((n1_1-n1_2)/n1_1) + fabs((n2_1-n2_2)/n2_1) + fabs((n3_1-n3_2)/n3_1))/3.;
                  n1n2[j + n_vertical] = (n1_1 + n1_2)/(n2_1 + n2_2);
                  n3n2[j + n_vertical] = (n3_1 + n3_2)/(n2_1 + n2_2);
            }
            printf("\n");
            for (j = 0; j <= 2*n_vertical; j ++){
                  fprintf(file_diffusion, " " FMT16, diffusion_rate[j]);
                  fprintf(file_n1n2, j ? " " FMT16 : FMT16, n1n2[j]);
                  fprintf(file_n3n2, j ? " " FMT16 : FMT16, n3n2[j]);
            }
            fprintf(file_diffusion, "\n");  fprintf(file_n1n2, "\n");  fprintf(file_n3n2, "\n");
            fflush(file_diffusion);  fflush(file_n1n2);  fflush(file_n3n2);
      }
      printf("Horizontal pixels = %d\n", pixel);
      free(diffusion_rate); diffusion_rate = NULL;
      free(n1n2); n1n2 = NULL;
      free(n3n2); n3n2 = NULL;
      free(data); data = NULL;
      fclose(file_diffusion); fclose(file_n1n2); fclose(file_n3n2);

      deallocation();
      return 0;
}
