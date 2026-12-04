#include <stdio.h>
# define U(x) x
# define NLSTATE yyprevious=YYNEWLINE
# define BEGIN yybgin = yysvec + 1 +
# define INITIAL 0
# define YYLERR yysvec
# define YYSTATE (yyestate-yysvec-1)
# define YYOPTIM 1
# define YYLMAX BUFSIZ
#ifndef __cplusplus
# define output(c) (void)putc(c,yyout)
#else
# define lex_output(c) (void)putc(c,yyout)
#endif

#if defined(__cplusplus) || defined(__STDC__)

#if defined(__cplusplus) && defined(__EXTERN_C__)
extern "C" {
#endif
	int yyback(int *, int);
	int yyinput(void);
	int yylook(void);
	void yyoutput(int);
	int yyracc(int);
	int yyreject(void);
	void yyunput(int);
	int yylex(void);
#ifdef YYLEX_E
	void yywoutput(wchar_t);
	wchar_t yywinput(void);
#endif
#ifndef yyless
	int yyless(int);
#endif
#ifndef yywrap
	int yywrap(void);
#endif
#ifdef LEXDEBUG
	void allprint(char);
	void sprint(char *);
#endif
#if defined(__cplusplus) && defined(__EXTERN_C__)
}
#endif

#ifdef __cplusplus
extern "C" {
#endif
	void exit(int);
#ifdef __cplusplus
}
#endif

#endif
# define unput(c) {yytchar= (c);if(yytchar=='\n')yylineno--;*yysptr++=yytchar;}
# define yymore() (yymorfg=1)
#ifndef __cplusplus
# define input() (((yytchar=yysptr>yysbuf?U(*--yysptr):getc(yyin))==10?(yylineno++,yytchar):yytchar)==EOF?0:yytchar)
#else
# define lex_input() (((yytchar=yysptr>yysbuf?U(*--yysptr):getc(yyin))==10?(yylineno++,yytchar):yytchar)==EOF?0:yytchar)
#endif
#define ECHO fprintf(yyout, "%s",yytext)
# define REJECT { nstr = yyreject(); goto yyfussy;}
int yyleng;
char yytext[YYLMAX];
int yymorfg;
extern char *yysptr, yysbuf[];
int yytchar;
FILE *yyin = {stdin}, *yyout = {stdout};
extern int yylineno;
struct yysvf { 
	struct yywork *yystoff;
	struct yysvf *yyother;
	int *yystops;};
struct yysvf *yyestate;
extern struct yysvf yysvec[], *yybgin;
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include "mchemsyntax.h"
#include "mchemparse.h"

char yysubstname[TOKENLEN];
# define YYNEWLINE 10
yylex(){
int nstr; extern int yyprevious;
#ifdef __cplusplus
/* to avoid CC and lint complaining yyfussy not being used ...*/
static int __lex_hack = 0;
if (__lex_hack) goto yyfussy;
#endif
while((nstr = yylook()) >= 0)
yyfussy: switch(nstr){
case 0:
if(yywrap()) return(0); break;
case 1:

# line 16 "mcheminp.l"
;
break;
case 2:

# line 18 "mcheminp.l"
   {
	     strcpy(lasttoken, yytext);
	     return (THERMKIN);
	   }
break;
case 3:

# line 23 "mcheminp.l"
{
	     strcpy(lasttoken, yytext);
	     return (TERM2KIN);
	   }
break;
case 4:

# line 28 "mcheminp.l"
   {
	     strcpy(lasttoken, yytext);
	     return (TROEKIN);
	   }
break;
case 5:

# line 33 "mcheminp.l"
{
	     strcpy(lasttoken, yytext);
	     return (TROEQUILKIN);
	   }
break;
case 6:

# line 38 "mcheminp.l"
 {
	     strcpy(lasttoken, yytext);
	     return (PHOTOKIN);
	   }
break;
case 7:

# line 43 "mcheminp.l"
   {
	     strcpy(lasttoken, yytext);
	     return (SPECIALKIN);
	   }
break;
case 8:

# line 48 "mcheminp.l"
   {
	     strcpy(lasttoken, yytext);
	     konzunitfact = 0.001 * convertorfact;
	     return (A_UNIT);
	   }
break;
case 9:

# line 54 "mcheminp.l"
   {
	     strcpy(lasttoken, yytext);
	     konzunitfact = convertorfact;
	     return (A_UNIT);
	   }
break;
case 10:

# line 60 "mcheminp.l"
 {
	     strcpy(lasttoken, yytext);
	     konzunitfact = 1.;
	     return (A_UNIT);
	   }
break;
case 11:

# line 66 "mcheminp.l"
   {
	     strcpy(lasttoken, yytext);
	     timeunitfact = 1.;
	     return (A_UNIT);
	   }
break;
case 12:

# line 72 "mcheminp.l"
   {
	     strcpy(lasttoken, yytext);
	     timeunitfact = 1. / 60.;
	     return (A_UNIT);
	   }
break;
case 13:

# line 78 "mcheminp.l"
   {
	     strcpy(lasttoken, yytext);
	     return (UNIT);
	   }
break;
case 14:

# line 83 "mcheminp.l"
      {
	     strcpy(lasttoken, yytext);
	     return (REF);
	   }
break;
case 15:

# line 88 "mcheminp.l"
     {
	     strcpy(lasttoken, yytext);
	     yylval.dref = &reference.press;
	     return (A_REF);
	   }
break;
case 16:

# line 94 "mcheminp.l"
     {
	     strcpy(lasttoken, yytext);
	     yylval.dref = &reference.T;
	     return (A_REF);
	   }
break;
case 17:

# line 100 "mcheminp.l"
 {
	     strcpy(lasttoken, yytext);
	     return (REACTIONS);
           }
break;
case 18:

# line 105 "mcheminp.l"
 {
	     strcpy(lasttoken, yytext);
	     return (SUBSTANCES);
           }
break;
case 19:

# line 110 "mcheminp.l"
 	   {
	     strcpy(lasttoken, yytext);
	     return (END);
           }
break;
case 20:

# line 115 "mcheminp.l"
case 21:

# line 116 "mcheminp.l"
case 22:

# line 117 "mcheminp.l"
case 23:

# line 118 "mcheminp.l"
       {
	       yylval.dval = atof(yytext);
	       strcpy(lasttoken, yytext);
               return (FLOATNUM);
             }
break;
case 24:

# line 124 "mcheminp.l"
  case 25:

# line 125 "mcheminp.l"
           {
	       yylval.ival = atoi(yytext);
	       strcpy(lasttoken, yytext);
	       return (INTNUM);
	     }
break;
case 26:

# line 131 "mcheminp.l"
 {
			 yylval.item = yysubstname;
	       		 strcpy(lasttoken, yytext);
	       		 if ((int)strlen(yytext) >= TOKENLEN)  {
    			   fprintf(stderr, 
       			      "WARNING : %s is longer than %i characters and will be cut to ",
       			      yytext, TOKENLEN);
	       		   yytext[TOKENLEN-1] = '\0';
    			   fprintf(stderr, "%s\n", yytext);
	       		 }
	       		 strcpy(yysubstname, yytext);
			 return (SUBSTNAME);
		       }
break;
case 27:

# line 145 "mcheminp.l"
	{
	          strcpy(lasttoken, yytext);
		  return (DELIMITER);
		}
break;
case 28:

# line 150 "mcheminp.l"
	{
	          strcpy(lasttoken, yytext);
 		  return (*yytext);
 		}
break;
case 29:

# line 155 "mcheminp.l"
;
break;
case 30:

# line 157 "mcheminp.l"
lineno++;
break;
case 31:

# line 159 "mcheminp.l"
    {
	      yylval.item = (char *)malloc(strlen(yytext) - 1);
	      strncpy(yylval.item, yytext + 1, strlen(yytext) - 2);
	      yylval.item[strlen(yytext)-2] = 0;
	      return (STRING);
	    }
break;
case 32:

# line 166 "mcheminp.l"
    {
	      fprintf(stderr, "Illegal characters in inputfile: %s\nUse # for comments\n",
	             yytext);
	      return (NONSENSE);
	    }
break;
case -1:
break;
default:
(void)fprintf(yyout,"bad switch yylook %d",nstr);
} return(0); }
/* end of yylex */
int yyvstop[] = {
0,

32,
0, 

29,
32,
0, 

30,
0, 

32,
0, 

32,
-1,
0, 

28,
32,
0, 

32,
0, 

20,
32,
0, 

25,
32,
0, 

24,
32,
0, 

27,
32,
0, 

26,
32,
0, 

26,
32,
0, 

26,
32,
0, 

26,
32,
0, 

26,
32,
0, 

26,
32,
0, 

26,
32,
0, 

26,
32,
0, 

26,
32,
0, 

26,
32,
0, 

29,
0, 

31,
0, 

-1,
0, 

1,
0, 

20,
0, 

23,
0, 

24,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

21,
0, 

22,
0, 

19,
26,
0, 

26,
0, 

26,
0, 

12,
26,
0, 

26,
0, 

26,
0, 

9,
26,
0, 

8,
26,
0, 

26,
0, 

26,
0, 

11,
26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

14,
26,
0, 

26,
0, 

16,
26,
0, 

26,
0, 

4,
26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

15,
26,
0, 

26,
0, 

26,
0, 

13,
26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

26,
0, 

7,
26,
0, 

2,
26,
0, 

26,
0, 

26,
0, 

26,
0, 

17,
26,
0, 

26,
0, 

10,
0, 

6,
26,
0, 

18,
26,
0, 

3,
0, 

5,
0, 
0};
# define YYTYPE unsigned char
struct yywork { YYTYPE verify, advance; } yycrank[] = {
0,0,	0,0,	1,3,	0,0,	
7,27,	0,0,	0,0,	0,0,	
0,0,	0,0,	1,4,	1,5,	
7,27,	7,28,	4,24,	25,0,	
26,0,	0,0,	0,0,	0,0,	
0,0,	0,0,	0,0,	0,0,	
0,0,	0,0,	0,0,	0,0,	
0,0,	0,0,	0,0,	0,0,	
0,0,	0,0,	0,0,	1,6,	
1,7,	4,24,	0,0,	25,26,	
26,26,	1,8,	0,0,	7,27,	
2,6,	2,7,	1,9,	1,10,	
80,89,	1,11,	1,12,	7,27,	
7,27,	84,93,	103,109,	2,9,	
2,10,	107,113,	115,118,	0,0,	
1,13,	0,0,	0,0,	0,0,	
0,0,	0,0,	1,14,	37,56,	
7,27,	2,13,	1,15,	16,37,	
7,27,	6,25,	36,55,	30,33,	
38,57,	56,71,	82,91,	15,36,	
83,92,	6,25,	6,0,	1,16,	
1,17,	57,72,	17,38,	71,82,	
72,83,	91,98,	92,99,	98,105,	
2,16,	2,17,	99,106,	105,111,	
106,112,	109,115,	87,95,	88,96,	
45,65,	66,77,	1,14,	20,44,	
43,63,	44,64,	6,26,	30,33,	
18,39,	40,59,	1,18,	2,14,	
6,25,	1,19,	18,40,	1,20,	
1,21,	1,22,	1,23,	2,18,	
6,25,	6,25,	2,19,	19,41,	
2,20,	2,21,	2,22,	2,23,	
21,45,	23,50,	39,58,	19,42,	
41,60,	19,43,	46,66,	47,67,	
48,68,	6,25,	49,69,	21,46,	
9,29,	6,25,	9,30,	9,30,	
9,30,	9,30,	9,30,	9,30,	
9,30,	9,30,	9,30,	9,30,	
10,29,	10,29,	10,29,	10,29,	
10,29,	10,29,	10,29,	10,29,	
10,29,	10,29,	12,34,	12,34,	
12,34,	12,34,	12,34,	12,34,	
12,34,	12,34,	12,34,	12,34,	
11,29,	10,31,	11,32,	11,32,	
11,32,	11,32,	11,32,	11,32,	
11,32,	11,32,	11,32,	11,32,	
22,47,	42,61,	50,70,	22,48,	
59,73,	60,74,	63,75,	64,76,	
67,78,	68,79,	69,80,	11,33,	
42,62,	22,49,	70,81,	73,84,	
74,85,	75,86,	77,87,	79,88,	
81,90,	10,31,	85,94,	89,97,	
93,100,	94,101,	95,102,	14,35,	
14,35,	14,35,	14,35,	14,35,	
14,35,	14,35,	14,35,	14,35,	
14,35,	96,103,	97,104,	100,107,	
101,108,	104,110,	108,114,	11,33,	
14,35,	14,35,	14,35,	14,35,	
14,35,	14,35,	14,35,	14,35,	
14,35,	14,35,	14,35,	14,35,	
14,35,	14,35,	14,35,	14,35,	
14,35,	14,35,	14,35,	14,35,	
14,35,	14,35,	14,35,	14,35,	
14,35,	14,35,	110,116,	112,117,	
116,119,	0,0,	14,35,	0,0,	
14,35,	14,35,	14,35,	14,35,	
14,35,	14,35,	14,35,	14,35,	
14,35,	14,35,	14,35,	14,35,	
14,35,	14,35,	14,35,	14,35,	
14,35,	14,35,	14,35,	14,35,	
14,35,	14,35,	14,35,	14,35,	
14,35,	14,35,	31,51,	0,0,	
0,0,	31,52,	31,52,	31,52,	
31,52,	31,52,	31,52,	31,52,	
31,52,	31,52,	31,52,	33,53,	
0,0,	0,0,	33,54,	33,54,	
33,54,	33,54,	33,54,	33,54,	
33,54,	33,54,	33,54,	33,54,	
34,34,	34,34,	34,34,	34,34,	
34,34,	34,34,	34,34,	34,34,	
34,34,	34,34,	51,52,	51,52,	
51,52,	51,52,	51,52,	51,52,	
51,52,	51,52,	51,52,	51,52,	
53,54,	53,54,	53,54,	53,54,	
53,54,	53,54,	53,54,	53,54,	
53,54,	53,54,	0,0,	0,0,	
0,0};
struct yysvf yysvec[] = {
0,	0,	0,
yycrank+-1,	0,		0,	
yycrank+-10,	yysvec+1,	0,	
yycrank+0,	0,		yyvstop+1,
yycrank+5,	0,		yyvstop+3,
yycrank+0,	0,		yyvstop+6,
yycrank+-72,	0,		yyvstop+8,
yycrank+-3,	0,		yyvstop+10,
yycrank+0,	0,		yyvstop+13,
yycrank+94,	0,		yyvstop+16,
yycrank+104,	0,		yyvstop+18,
yycrank+126,	0,		yyvstop+21,
yycrank+114,	yysvec+11,	yyvstop+24,
yycrank+0,	0,		yyvstop+27,
yycrank+163,	0,		yyvstop+30,
yycrank+1,	yysvec+14,	yyvstop+33,
yycrank+2,	yysvec+14,	yyvstop+36,
yycrank+1,	yysvec+14,	yyvstop+39,
yycrank+3,	yysvec+14,	yyvstop+42,
yycrank+19,	yysvec+14,	yyvstop+45,
yycrank+2,	yysvec+14,	yyvstop+48,
yycrank+27,	yysvec+14,	yyvstop+51,
yycrank+83,	yysvec+14,	yyvstop+54,
yycrank+19,	yysvec+14,	yyvstop+57,
yycrank+0,	yysvec+4,	yyvstop+60,
yycrank+-5,	yysvec+6,	0,	
yycrank+-6,	yysvec+6,	yyvstop+62,
yycrank+0,	yysvec+7,	yyvstop+64,
yycrank+0,	0,		yyvstop+66,
yycrank+0,	yysvec+10,	yyvstop+68,
yycrank+6,	yysvec+9,	yyvstop+70,
yycrank+241,	0,		0,	
yycrank+0,	yysvec+11,	0,	
yycrank+254,	0,		0,	
yycrank+264,	yysvec+11,	yyvstop+72,
yycrank+0,	yysvec+14,	yyvstop+74,
yycrank+6,	yysvec+14,	yyvstop+76,
yycrank+2,	yysvec+14,	yyvstop+78,
yycrank+10,	yysvec+14,	yyvstop+80,
yycrank+20,	yysvec+14,	yyvstop+82,
yycrank+1,	yysvec+14,	yyvstop+84,
yycrank+21,	yysvec+14,	yyvstop+86,
yycrank+87,	yysvec+14,	yyvstop+88,
yycrank+3,	yysvec+14,	yyvstop+90,
yycrank+3,	yysvec+14,	yyvstop+92,
yycrank+1,	yysvec+14,	yyvstop+94,
yycrank+33,	yysvec+14,	yyvstop+96,
yycrank+26,	yysvec+14,	yyvstop+98,
yycrank+35,	yysvec+14,	yyvstop+100,
yycrank+27,	yysvec+14,	yyvstop+102,
yycrank+81,	yysvec+14,	yyvstop+104,
yycrank+274,	0,		0,	
yycrank+0,	yysvec+51,	yyvstop+106,
yycrank+284,	0,		0,	
yycrank+0,	yysvec+53,	yyvstop+108,
yycrank+0,	yysvec+14,	yyvstop+110,
yycrank+10,	yysvec+14,	yyvstop+113,
yycrank+2,	yysvec+14,	yyvstop+115,
yycrank+0,	yysvec+14,	yyvstop+117,
yycrank+87,	yysvec+14,	yyvstop+120,
yycrank+73,	yysvec+14,	yyvstop+122,
yycrank+0,	yysvec+14,	yyvstop+124,
yycrank+0,	yysvec+14,	yyvstop+127,
yycrank+75,	yysvec+14,	yyvstop+130,
yycrank+76,	yysvec+14,	yyvstop+132,
yycrank+0,	yysvec+14,	yyvstop+134,
yycrank+2,	yysvec+14,	yyvstop+137,
yycrank+80,	yysvec+14,	yyvstop+139,
yycrank+79,	yysvec+14,	yyvstop+141,
yycrank+93,	yysvec+14,	yyvstop+143,
yycrank+82,	yysvec+14,	yyvstop+145,
yycrank+3,	yysvec+14,	yyvstop+147,
yycrank+4,	yysvec+14,	yyvstop+149,
yycrank+100,	yysvec+14,	yyvstop+151,
yycrank+89,	yysvec+14,	yyvstop+153,
yycrank+86,	yysvec+14,	yyvstop+155,
yycrank+0,	yysvec+14,	yyvstop+157,
yycrank+97,	yysvec+14,	yyvstop+160,
yycrank+0,	yysvec+14,	yyvstop+162,
yycrank+94,	yysvec+14,	yyvstop+165,
yycrank+3,	yysvec+14,	yyvstop+167,
yycrank+89,	yysvec+14,	yyvstop+170,
yycrank+5,	yysvec+14,	yyvstop+172,
yycrank+15,	yysvec+14,	yyvstop+174,
yycrank+6,	yysvec+14,	yyvstop+176,
yycrank+106,	yysvec+14,	yyvstop+178,
yycrank+0,	yysvec+14,	yyvstop+180,
yycrank+1,	yysvec+14,	yyvstop+183,
yycrank+2,	yysvec+14,	yyvstop+185,
yycrank+106,	0,		0,	
yycrank+0,	yysvec+14,	yyvstop+187,
yycrank+10,	yysvec+14,	yyvstop+190,
yycrank+12,	yysvec+14,	yyvstop+192,
yycrank+109,	0,		0,	
yycrank+104,	yysvec+14,	yyvstop+194,
yycrank+102,	yysvec+14,	yyvstop+196,
yycrank+113,	yysvec+14,	yyvstop+198,
yycrank+109,	0,		0,	
yycrank+13,	yysvec+14,	yyvstop+200,
yycrank+27,	yysvec+14,	yyvstop+202,
yycrank+114,	0,		0,	
yycrank+109,	yysvec+14,	yyvstop+204,
yycrank+0,	yysvec+14,	yyvstop+206,
yycrank+9,	yysvec+14,	yyvstop+209,
yycrank+108,	0,		0,	
yycrank+12,	yysvec+14,	yyvstop+212,
yycrank+27,	yysvec+14,	yyvstop+214,
yycrank+6,	0,		0,	
yycrank+111,	yysvec+14,	yyvstop+216,
yycrank+13,	0,		0,	
yycrank+149,	0,		0,	
yycrank+0,	yysvec+14,	yyvstop+218,
yycrank+172,	yysvec+14,	yyvstop+221,
yycrank+0,	0,		yyvstop+223,
yycrank+0,	yysvec+14,	yyvstop+225,
yycrank+8,	0,		0,	
yycrank+148,	0,		0,	
yycrank+0,	yysvec+14,	yyvstop+228,
yycrank+0,	0,		yyvstop+231,
yycrank+0,	0,		yyvstop+233,
0,	0,	0};
struct yywork *yytop = yycrank+341;
struct yysvf *yybgin = yysvec+1;
char yymatch[] = {
  0,   1,   1,   1,   1,   1,   1,   1, 
  1,   9,  10,   1,   1,   1,   1,   1, 
  1,   1,   1,   1,   1,   1,   1,   1, 
  1,   1,   1,   1,   1,   1,   1,   1, 
  9,   1,   1,   1,   1,   1,   1,   1, 
 40,  40,   1,  40,  40,   1,   1,   1, 
 48,  49,  49,  49,  49,  49,  49,  49, 
 49,  49,   1,   1,   1,  40,   1,   1, 
  1,  65,  65,  65,  65,  69,  65,  65, 
 65,  65,  65,  65,  65,  65,  65,  65, 
 65,  65,  65,  65,  65,  65,  65,  65, 
 65,  65,  65,   1,   1,   1,   1,  65, 
  1,  65,  65,  65,  65,  69,  65,  65, 
 65,  65,  65,  65,  65,  65,  65,  65, 
 65,  65,  65,  65,  65,  65,  65,  65, 
 65,  65,  65,   1,   1,   1,   1,   1, 
  1,   1,   1,   1,   1,   1,   1,   1, 
  1,   1,   1,   1,   1,   1,   1,   1, 
  1,   1,   1,   1,   1,   1,   1,   1, 
  1,   1,   1,   1,   1,   1,   1,   1, 
  1,   1,   1,   1,   1,   1,   1,   1, 
  1,   1,   1,   1,   1,   1,   1,   1, 
  1,   1,   1,   1,   1,   1,   1,   1, 
  1,   1,   1,   1,   1,   1,   1,   1, 
  1,   1,   1,   1,   1,   1,   1,   1, 
  1,   1,   1,   1,   1,   1,   1,   1, 
  1,   1,   1,   1,   1,   1,   1,   1, 
  1,   1,   1,   1,   1,   1,   1,   1, 
  1,   1,   1,   1,   1,   1,   1,   1, 
  1,   1,   1,   1,   1,   1,   1,   1, 
  1,   1,   1,   1,   1,   1,   1,   1, 
  1,   1,   1,   1,   1,   1,   1,   1, 
0};
char yyextra[] = {
0,1,0,0,0,0,0,0,
0,0,0,0,0,0,0,0,
0,0,0,0,0,0,0,0,
0,0,0,0,0,0,0,0,
0,0,0,0,0,0,0,0,
0};
/*	Copyright (c) 1989 AT&T	*/
/*	  All Rights Reserved  	*/

/*	THIS IS UNPUBLISHED PROPRIETARY SOURCE CODE OF AT&T	*/
/*	The copyright notice above does not evidence any   	*/
/*	actual or intended publication of such source code.	*/

#pragma ident	"@(#)ncform	6.8	95/02/11 SMI"

int yylineno =1;
# define YYU(x) x
# define NLSTATE yyprevious=YYNEWLINE
struct yysvf *yylstate [YYLMAX], **yylsp, **yyolsp;
char yysbuf[YYLMAX];
char *yysptr = yysbuf;
int *yyfnd;
extern struct yysvf *yyestate;
int yyprevious = YYNEWLINE;
#if defined(__cplusplus) || defined(__STDC__)
int yylook(void)
#else
yylook()
#endif
{
	register struct yysvf *yystate, **lsp;
	register struct yywork *yyt;
	struct yysvf *yyz;
	int yych, yyfirst;
	struct yywork *yyr;
# ifdef LEXDEBUG
	int debug;
# endif
	char *yylastch;
	/* start off machines */
# ifdef LEXDEBUG
	debug = 0;
# endif
	yyfirst=1;
	if (!yymorfg)
		yylastch = yytext;
	else {
		yymorfg=0;
		yylastch = yytext+yyleng;
		}
	for(;;){
		lsp = yylstate;
		yyestate = yystate = yybgin;
		if (yyprevious==YYNEWLINE) yystate++;
		for (;;){
# ifdef LEXDEBUG
			if(debug)fprintf(yyout,"state %d\n",yystate-yysvec-1);
# endif
			yyt = yystate->yystoff;
			if(yyt == yycrank && !yyfirst){  /* may not be any transitions */
				yyz = yystate->yyother;
				if(yyz == 0)break;
				if(yyz->yystoff == yycrank)break;
				}
#ifndef __cplusplus
			*yylastch++ = yych = input();
#else
			*yylastch++ = yych = lex_input();
#endif
			if(yylastch > &yytext[YYLMAX]) {
				fprintf(yyout,"Input string too long, limit %d\n",YYLMAX);
				exit(1);
			}
			yyfirst=0;
		tryagain:
# ifdef LEXDEBUG
			if(debug){
				fprintf(yyout,"char ");
				allprint(yych);
				putchar('\n');
				}
# endif
			yyr = yyt;
			if ( (int)yyt > (int)yycrank){
				yyt = yyr + yych;
				if (yyt <= yytop && yyt->verify+yysvec == yystate){
					if(yyt->advance+yysvec == YYLERR)	/* error transitions */
						{unput(*--yylastch);break;}
					*lsp++ = yystate = yyt->advance+yysvec;
					if(lsp > &yylstate[YYLMAX]) {
						fprintf(yyout,"Input string too long, limit %d\n",YYLMAX);
						exit(1);
					}
					goto contin;
					}
				}
# ifdef YYOPTIM
			else if((int)yyt < (int)yycrank) {		/* r < yycrank */
				yyt = yyr = yycrank+(yycrank-yyt);
# ifdef LEXDEBUG
				if(debug)fprintf(yyout,"compressed state\n");
# endif
				yyt = yyt + yych;
				if(yyt <= yytop && yyt->verify+yysvec == yystate){
					if(yyt->advance+yysvec == YYLERR)	/* error transitions */
						{unput(*--yylastch);break;}
					*lsp++ = yystate = yyt->advance+yysvec;
					if(lsp > &yylstate[YYLMAX]) {
						fprintf(yyout,"Input string too long, limit %d\n",YYLMAX);
						exit(1);
					}
					goto contin;
					}
				yyt = yyr + YYU(yymatch[yych]);
# ifdef LEXDEBUG
				if(debug){
					fprintf(yyout,"try fall back character ");
					allprint(YYU(yymatch[yych]));
					putchar('\n');
					}
# endif
				if(yyt <= yytop && yyt->verify+yysvec == yystate){
					if(yyt->advance+yysvec == YYLERR)	/* error transition */
						{unput(*--yylastch);break;}
					*lsp++ = yystate = yyt->advance+yysvec;
					if(lsp > &yylstate[YYLMAX]) {
						fprintf(yyout,"Input string too long, limit %d\n",YYLMAX);
						exit(1);
					}
					goto contin;
					}
				}
			if ((yystate = yystate->yyother) && (yyt= yystate->yystoff) != yycrank){
# ifdef LEXDEBUG
				if(debug)fprintf(yyout,"fall back to state %d\n",yystate-yysvec-1);
# endif
				goto tryagain;
				}
# endif
			else
				{unput(*--yylastch);break;}
		contin:
# ifdef LEXDEBUG
			if(debug){
				fprintf(yyout,"state %d char ",yystate-yysvec-1);
				allprint(yych);
				putchar('\n');
				}
# endif
			;
			}
# ifdef LEXDEBUG
		if(debug){
			fprintf(yyout,"stopped at %d with ",*(lsp-1)-yysvec-1);
			allprint(yych);
			putchar('\n');
			}
# endif
		while (lsp-- > yylstate){
			*yylastch-- = 0;
			if (*lsp != 0 && (yyfnd= (*lsp)->yystops) && *yyfnd > 0){
				yyolsp = lsp;
				if(yyextra[*yyfnd]){		/* must backup */
					while(yyback((*lsp)->yystops,-*yyfnd) != 1 && lsp > yylstate){
						lsp--;
						unput(*yylastch--);
						}
					}
				yyprevious = YYU(*yylastch);
				yylsp = lsp;
				yyleng = yylastch-yytext+1;
				yytext[yyleng] = 0;
# ifdef LEXDEBUG
				if(debug){
					fprintf(yyout,"\nmatch ");
					sprint(yytext);
					fprintf(yyout," action %d\n",*yyfnd);
					}
# endif
				return(*yyfnd++);
				}
			unput(*yylastch);
			}
		if (yytext[0] == 0  /* && feof(yyin) */)
			{
			yysptr=yysbuf;
			return(0);
			}
#ifndef __cplusplus
		yyprevious = yytext[0] = input();
		if (yyprevious>0)
			output(yyprevious);
#else
		yyprevious = yytext[0] = lex_input();
		if (yyprevious>0)
			lex_output(yyprevious);
#endif
		yylastch=yytext;
# ifdef LEXDEBUG
		if(debug)putchar('\n');
# endif
		}
	}
#if defined(__cplusplus) || defined(__STDC__)
int yyback(int *p, int m)
#else
yyback(p, m)
	int *p;
#endif
{
	if (p==0) return(0);
	while (*p) {
		if (*p++ == m)
			return(1);
	}
	return(0);
}
	/* the following are only used in the lex library */
#if defined(__cplusplus) || defined(__STDC__)
int yyinput(void)
#else
yyinput()
#endif
{
#ifndef __cplusplus
	return(input());
#else
	return(lex_input());
#endif
	}
#if defined(__cplusplus) || defined(__STDC__)
void yyoutput(int c)
#else
yyoutput(c)
  int c; 
#endif
{
#ifndef __cplusplus
	output(c);
#else
	lex_output(c);
#endif
	}
#if defined(__cplusplus) || defined(__STDC__)
void yyunput(int c)
#else
yyunput(c)
   int c; 
#endif
{
	unput(c);
	}
