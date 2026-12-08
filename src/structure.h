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
/******** @file    structure.h                                                 ********/
/******** @brief   Header file to structure.c                                  ********/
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

#ifndef _STRUCTURE_H_
#define _STRUCTURE_H_

#include <float.h>                 //DBL_EPSILON, LDBL_EPSILON, DBL_MANT_DIG, LDBL_MANT_DIG
#include "parameters.h"

#define min(a, b) ((a) < (b) ? (a) : (b))
#define max(a, b) ((a) < (b) ? (b) : (a))


#if extended_bool                  //Renaming double or long double as typ to allow extended precision
#define typ          long double
#define typ_EPSILON  LDBL_EPSILON  //Machine epsilon
#define typ_MANT_DIG LDBL_MANT_DIG //Number of bits in the mantissa
#define PI           3.141592653589793238462643383279502884L
#define FMT16        "%.16Lg"      //Outputs with 16 significant digits
#define FMT_RESUME   "%.36LgL"     //Resume files: 36 digits are enough to read any long double back exactly regardless of the hardware
#define LM           "L"           //Length modifier: "%" LM "f" is "%Lf"
#define SQRT  sqrtl
#define COS   cosl
#define SIN   sinl
#define FABS  fabsl
#define ATAN2 atan2l
#define CEIL  ceill
#define FLOOR floorl
#define ASIN  asinl
#define FMOD  fmodl
#define POW   powl
#define LOG10 log10l
#define ROUND roundl
#define SINH  sinhl
#define ATANH atanhl

#else                         //To color gedit, update the field <context id="types" style-ref="type"> of the file c.lang used by gedit
#define typ          double
#define typ_EPSILON  DBL_EPSILON
#define typ_MANT_DIG DBL_MANT_DIG
#define PI           M_PI
#define FMT16        "%.16g"
#define FMT_RESUME   "%.17g"
#define LM           "l"
#define SQRT  sqrt
#define COS   cos
#define SIN   sin
#define FABS  fabs
#define ATAN2 atan2
#define CEIL  ceil
#define FLOOR floor
#define ASIN  asin
#define FMOD  fmod
#define POW   pow
#define LOG10 log10
#define ROUND round
#define SINH  sinh
#define ATANH atanh
#endif                        //Typical paths where this file is located are /usr/share/gtksourceview-5/language-specs or /usr/share/libgedit-gtksourceview-300/language-specs

/******** Coefficients of the SABAn (Laskar & Robutel, 2001, Table 1) and SABAH1064 (Blanes et al., 2013, Table 4) ********/
/******** SABAn_ci_n (resp. SABAn_di_n) is the coefficient c_i (resp. d_i) of the integrator SABAn.                ********/
#define SABAn_c1_1   .5
#define SABAn_d1_1   1.

#define SABAn_c1_2   (.5 - SQRT(3.)/6.)
#define SABAn_c2_2   (SQRT(3.)/3.)
#define SABAn_d1_2   .5

#define SABAn_c1_3   (.5 - SQRT(15.)/10.)
#define SABAn_c2_3   (SQRT(15.)/10.)
#define SABAn_d1_3   ((typ) 5./18.)
#define SABAn_d2_3   ((typ) 4./9.)

#define SABAn_c1_4   .069431844202973712388026755553595247L
#define SABAn_c2_4   .260577634004598155210640364894782408L
#define SABAn_c3_4   .339981043584856264802665759103244687L
#define SABAn_d1_4   .173927422568726928686531974610999703L
#define SABAn_d2_4   .326072577431273071313468025389000296L

#define SABAn_c1_5   .046910077030668003601186560850303517L
#define SABAn_c2_5   .183855267916490450880656228799592080L
#define SABAn_c3_5   .269234655052841545518157210350104402L
#define SABAn_d1_5   .118463442528094543757132020359958681L
#define SABAn_d2_5   .239314335249683234020645757417819096L
#define SABAn_d3_5   ((typ) 64./225.)

#define SABAn_c1_6   .033765242898423986093849222753002695L
#define SABAn_c2_6   .135630063868443757075450979737044631L
#define SABAn_c3_6   .211295100191533802515448936669596706L
#define SABAn_c4_6   .238619186083196908630501721680711935L
#define SABAn_d1_6   .085662246189585172520148071086366447L
#define SABAn_d2_6   .180380786524069303784916756918858056L
#define SABAn_d3_6   .233956967286345523694935171994775497L

#define SABAn_c1_7   .025446043828620737736905157976074369L
#define SABAn_c2_7   .103788363371682042331162455383531428L
#define SABAn_c3_7   .167843017110998636478629180601913472L
#define SABAn_c4_7   .202922575688698583453303206038480732L
#define SABAn_d1_7   .064742483084434846635305716339541009L
#define SABAn_d2_7   .139852695744638333950733885711889791L
#define SABAn_d3_7   .190915025252559472475184887744487567L
#define SABAn_d4_7   ((typ) 256./1225.)

#define SABAn_c1_8   .019855071751231884158219565715263505L
#define SABAn_c2_8   .081811689541954746046003466046821277L
#define SABAn_c3_8   .135567033748648876886907443643292044L
#define SABAn_c4_8   .171048883710339590439131453414531184L
#define SABAn_c5_8   .183434642495649804939476142360183981L
#define SABAn_d1_8   .050614268145188129576265677154981095L
#define SABAn_d2_8   .111190517226687235272177997213120442L
#define SABAn_d3_8   .156853322938943643668981100993300657L
#define SABAn_d4_8   .18134189168918099148257522463859781L

#define SABAn_c1_9   .015919880246186955082211898548163565L
#define SABAn_c2_9   .066064566090495147768073207416968997L
#define SABAn_c3_9   .111329837313022698495363874364130346L
#define SABAn_c4_9   .144559004648390734135082012349068788L
#define SABAn_c5_9   .162126711701904464519269007321668304L
#define SABAn_d1_9   .040637194180787205985946079055261825L
#define SABAn_d2_9   .090324080347428702029236015621456405L
#define SABAn_d3_9   .130305348201467731159371434709316425L
#define SABAn_d4_9   .156173538520001420034315203292221833L
#define SABAn_d5_9   ((typ) 16384./99225.)

#define SABAn_c1_10  .013046735741414139961017993957773973L
#define SABAn_c2_10  .054421580914093604672933661830479502L
#define SABAn_c3_10  .092826899194980052248884661654309736L
#define SABAn_c4_10  .123007087084888607717530710974544707L
#define SABAn_c5_10  .142260527573807989957219971018032089L
#define SABAn_c6_10  .148874338981631210884826001129719985L
#define SABAn_d1_10  .033335672154344068796784404946665896L
#define SABAn_d2_10  .074725674575290296572888169828848666L
#define SABAn_d3_10  .109543181257991021997767467114081596L
#define SABAn_d4_10  .134633359654998177545613460784734677L
#define SABAn_d5_10  .147762112357376435086946497325669165L

#define SABAH1064_c1 .047319086976533822704043717963208132L
#define SABAH1064_c2 .265110523574878515953948003618569320L
#define SABAH1064_c3 (-.009976522883811240843267468164812380L)
#define SABAH1064_c4 (-.059929199734941551263952479877296760L)
#define SABAH1064_c5 .257476112067340453449228226460331688L
#define SABAH1064_d1 .119688462458532203531286429748989214L
#define SABAH1064_d2 .375295585537937425042012853768750319L
#define SABAH1064_d3 (-.468459341832599378365082040980538174L)
#define SABAH1064_d4 .335139734275589701039309894294956904L
#define SABAH1064_d5 .276671119121080097504945726335683469L


#if _3D_bool
#define Nd 6
#else
#define Nd 4
#endif

struct pairOfReal {                          //Simple data structure defining a pair of real numbers
      typ fst;
      typ snd;
};


struct rational {                            //Simple data structure representing a rational number
      int numerator;
      int denominator;
};


#if (toInvar_bool && _3D_bool)
/******** Defining a quaternion structure to perform rotations from one vector to another ********/
struct quaternion {
      typ w;
      typ x;
      typ y;
      typ z;
};
#endif


/******** Parameters of the system ********/
extern typ masses[how_many_planet + 1];      //Masses                            of the planets
extern typ sma   [how_many_planet + 1];      //Semi-major axes                   of the planets
extern typ ecc   [how_many_planet + 1];      //Eccentricities                    of the planets
extern typ lbd   [how_many_planet + 1];      //Mean longitudes                   of the planets
extern typ vrp   [how_many_planet + 1];      //Longitudes of the periapses       of the planets
extern typ a_nom [how_many_planet + 1];      //Nominal semi-major axes           of the planets
#if _3D_bool
extern typ inc   [how_many_planet + 1];      //inclinations                      of the planets
extern typ Om    [how_many_planet + 1];      //Longitudes of the ascending nodes of the planets
#endif
extern typ Lbd_0 [how_many_planet + 1];      //Nominal circular angular momenta  of the planets
#if tides_bool
extern typ radii [how_many_planet + 1];      //Radii                             of the planets
extern typ k2s   [how_many_planet + 1];      //Second Love numbers               of the planets
extern typ Dts   [how_many_planet + 1];      //Tidal timelags                    of the planets
extern typ alps  [how_many_planet + 1];      //Dimensionless structure constants of the planets
#if _3D_bool
extern typ Omx   [how_many_planet + 1];      //x-coordinate of sideral rotations of the planets
extern typ Omy   [how_many_planet + 1];      //y-coordinate of sideral rotations of the planets
extern typ Omz   [how_many_planet + 1];      //z-coordinate of sideral rotations of the planets
#else
extern typ Omg   [how_many_planet + 1];      //Sideral rotations                 of the planets
#endif
#endif


/******** Some global variables and arrays ********/
extern int p_i     [how_many_planet + 1];
extern int k_ij    [how_many_planet + 1][how_many_planet + 1];
extern int q_ij    [how_many_planet]    [how_many_planet + 1];
extern int k_i     [how_many_planet];
extern int k_star_i[how_many_planet];
extern int q_i     [how_many_planet];
extern struct rational rat_k_ij    [how_many_planet + 1][how_many_planet + 1];
extern struct rational rat_q_ij    [how_many_planet]    [how_many_planet + 1];
extern struct rational rat_k_i     [how_many_planet];
extern struct rational rat_k_star_i[how_many_planet];
extern struct rational rat_q_i     [how_many_planet];
extern int how_many_resonant;                 //number of planets in the system that are resonant     and are not the first member of a co-orbital pair
extern int how_many_missed;                   //number of planets in the system that are not resonant or that are the first member of a co-orbital pair
extern int how_many_non_secular;              //number of planets in the system that are resonant
extern int * subchain;
extern int * chain_missed;
extern typ qnmlr[32][5];                        



void init();


void initialization();


void chain_validity();


void array_init();


void array2rational();


void deallocation();


struct pairOfReal b_12(typ alpha, typ precision);


struct pairOfReal b_k2(typ alpha, struct pairOfReal b_km12, int k);


int gcd(int a, int b);


int lcm(int a, int b);


struct rational ratmul(struct rational r1, struct rational r2);


struct rational ratadd(struct rational r1, struct rational r2);


struct rational ratopp(struct rational r1);


struct rational ratinv(struct rational r1);


struct rational ratdiff(struct rational r1, struct rational r2);


struct rational ratover(struct rational r1, struct rational r2);


struct rational int2rat(int a);


typ rat2real(struct rational r1);


struct rational real2rat(typ r, int maxDenom);


struct rational ratabs(struct rational r1);


void ratprint(struct rational r);


typ rdm(typ min, typ max);


typ continuousAngle(typ newAngle, typ oldAngle);


#if (toInvar_bool && _3D_bool)
void quaternion_norm(struct quaternion * q);


struct quaternion get_quaternion(typ ux, typ uy, typ uz, typ vx, typ vy, typ vz);


void rotate_with_quaternion(typ x, typ y, typ z, struct quaternion q, typ * xr, typ * yr, typ * zr);
#endif


typ * readFromFile(char * file_name, int * size);
#endif
