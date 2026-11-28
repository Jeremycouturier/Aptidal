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
/******** @file    parameters.h                                                ********/
/******** @brief   Main header file. The user who does not modify Aptidal      ********/
/********          shall only modify this file                                 ********/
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

#ifndef _PARAMETERS_H_
#define _PARAMETERS_H_

/*********************************************************************/
/******** Defining the output path. Must end with / and exist ********/
/*********************************************************************/
#define pth "/path/towards/output/location/with/slash/at/the/end/"



/********************************************************************************************/
/******** Defining the resonance chain p_1 : p_2 : ... : p_n. The p_i are integers   ********/
/******** given in increasing order whose ratio indicate the orbital periods ratios  ********/
/******** Two consecutive p_i can be equal (coorbital planets) and p_i = 0 indicates ********/
/******** that planet n° i is not in resonance with other planets. When working with ********/
/******** the complete Hamiltonian, this only affects the output coordinates.        ********/
/********************************************************************************************/
#define resonance_chain {0, 0, 0, 0, 0, 0, 0}



/****************************************/
/******** Defining some booleans ********/
/****************************************/

/******** Boolean relative to numerical simulations ********/
#define tides_bool 1         //Determines if there are tides raised by the star on the planets in the system. See Couturier et al. (2027), Appendix B.2.3.
#define GR_bool 0            //Determines if the first PPN order of General Relativity is included. See Saha&Tremaine (1994), Sect. 5. Implemented but not yet verified. Could contain errors.
#define _3D_bool 1           //Determines if the problem is 3D or coplanar. 3D is only possible with the complete Hamiltonian
#define toInvar_bool 1       //Determines if the system is rotated so that the total angular momentum points in the z-direction. Irrelevant if _3D_bool is 0. Planet's rotations are not rotated.
#define close_enc_bool 0     //Determines if close encounters are checked when integrating the complete system. Does not handle large timesteps.

/******** Boolean relative to coordinate systems ********/
#define canon_input_bool 1   //Determines if the heliocentric coordinates in input  are canonical (heliocentric position, barycentric speed) or not (heliocentric position, heliocentric speed)
#define canon_output_bool 1  //Determines if the heliocentric coordinates in output are canonical (heliocentric position, barycentric speed) or not (heliocentric position, heliocentric speed)
#define ellip_input_bool 1   //Determines if the input  coordinates are elliptic or cartesian. If cartesian (0), the center of mass must have zero speed.
#define ellip_output_bool 1  //Determines if the output coordinates are elliptic or cartesian.

/******** Boolean relative to the averaged model ********/
#define non_resonant_bool 1  //Determines if non-resonant terms (those associated with the inequality (ki,kj)=(0,0)) are taken into account in the averaged Hamiltonian
#define one_more_deg_bool 0  //Determines if non-resonant terms (those associated with the inequality (ki,kj)=(0,0)) are pushed one degree further in eccentricity than the resonant terms.


/**********************************************************************************************************************************/
/****************************************  Defining some physical constants *******************************************************/
/**********************************************************************************************************************************/
/******** By default, the units of mass, length and time are the star's mass, the initial semi-major axis of the innermost ********/
/******** planet and the orbital period of a massless particle with semi-major axis the unit of length.                    ********/
/**********************************************************************************************************************************/
#define how_many_planet 7              //Number of planets in the system. Must match the length of the resonance chain. Minimum is 2
#define G 39.478417604357434475337964  //Gravitational constant. Should be left to 4*pi^2 (the unit of time is the orbital period of a massless particle with semi-major axis the unit of length)
#define m0 1.                          //Mass of the star. Should be left to 1. (the unit of mass is the star mass)
#if GR_bool
#define c_light 1.e9                   //Speed of light in units of length per units of time. Only when GR_bool = 1
#endif
#define body_masses  {3.4441111046788264e-6, 5.006385307140297e-6, 5.098523511875069e-6, 1.2100080582565424e-5, 1.8110574767183746e-5, 1.0163623683153116e-5, 1.1231554910743344e-5} //Masses                              of the planets.
#define body_sma     {1.,                    1.405849712250732,    1.841685550334578,    2.4166699708090813,    3.1649937095083525,    3.8278412697379145,    5.396333153416171}     //Initial and nominal semi-major axes of the planets.
#define body_ecc     {.024811735891496517,   .07766009377916062,   .12162524097221987,   .04966311478765057,    .033377725032406276,   .07445790010177279,    .022427897517380543}   //Initial eccentricities              of the planets.
#define body_lambda {-2.2528309377327713,   -2.1339982888798703,   2.3878744905464764,  -1.7676471348488083,   -1.4659673999363996,   -.24797123764044776,    2.2339884324328354}    //Initial mean longitudes             of the planets.
#define body_varpi   {2.528221268504456,    -.8843142085925679,   -3.0174410561598943,   .659786403715292,      2.889181913716233,     .10876356574395767,   -.541762350471001}      //Initial longitudes of the periapses of the planets.

#if _3D_bool
#define body_inc     {.17547906999312193,    .11172037206374609,   .006722428448706527,  .03143059339382074,    .013591145845092552,   .022464498425872937,   .01208994631651904}    //Initial inclinations of the planets in radians.
#define body_Omeg   {-0.42887660077686823,   2.2985517298239966,   .5735373770827941,   -.874560860550921,      1.6569697571984747,   -2.956609751405752,    -1.2753958772284055}    //Initial longitudes of the ascending node of the planets in radians.
#endif

#if tides_bool
#define body_radii   {.0018494378572032591,  .002668711479582546,  .002716855133060715,  .006339436191818241,   .009413701223667024,   .005343133689986821,   .005893001327721096}   //Radii of the planets, in units of length
#define body_k2      {1.5,                   1.5,                  1.5,                  1.5,                   1.5,                    1.5,                    1.5}                   //Second Love number of the planets
#define body_Dt      {.004138021394492695,   .014499986495027591,  .007695873853896611,  .02031627039579169,    .028079028306872273,   .010330013725938593,   .11571610772595842}    //Tidal timelag of the planets, in units of time. k21/Q1 = 3.9e-2, k22/Q2 = 8.2e-2, k23/Q3 = 2.9e-2, k24/Q4 = 5.1e-2, k25/Q5 = 4.7e-2, k26/Q6 = 1.3e-2, , k27/Q7 = 8.7e-2
#define body_alpha   {.33,                   .33,                  .33,                  .33,                   .33,                   .33,                   .33}                   //Dimensionless momoent of inertia of the planets. 2/5 for an homogeneous body.
#if _3D_bool
#define body_Omegx   {0.,                    0.,                    0.,                    0.,                     0.,                     0.,                     0.}                    //x-coordinate of the initial sideral rotation of the bodies, in radians/unit of time
#define body_Omegy   {0.,                    0.,                    0.,                    0.,                     0.,                     0.,                     0.}                    //y-coordinate of the initial sideral rotation of the bodies, in radians/unit of time
#define body_Omegz   {6.283196127164415,     3.76940333938465,     2.5139564757683734,   1.6724628412250206,    1.115898064238376,     .8389792014414005,     .5012266756963253}     //z-coordinate of the initial sideral rotation of the bodies, in radians/unit of time
#else
#define body_Omega   {} //Initial sideral rotation of the planets, in radians/unit of time
#endif
#endif



/******************************************/
/******** Defining some thresholds ********/
/******************************************/
#define max_deg 3            //Maximum degree in eccentricity for the averaged model. Aptidal allows up to 3.
#define max_res 9            //Maximum value of q for a resonance p : q (with gcd(p,q) = 1 and q >= p) for the averaged model. Aptidal currently allows up to 9
#define dissipation_amp 18.  //When converging to a libration center with LibrationCenterFind: Above this amplitude, dissipation is used instead of frequency analysis filtering to decrease the amplitude
#define follow_amp 22.5      //When following a family of libration centers with LibrationCenterFollow: Takes step small enough so that the new initial amplitude is smaller than this threshold.


#define typ double           //Renaming double as typ. To color gedit, update the field <context id="types" style-ref="type"> of the file c.lang used by gedit
                             //The idea is to allow quadruple precision in a future update.
                             //Typical paths where this file is located are /usr/share/gtksourceview-5/language-specs or /usr/share/libgedit-gtksourceview-300/language-specs


#if _3D_bool
#define Nd 6
#else
#define Nd 4
#endif

#endif
