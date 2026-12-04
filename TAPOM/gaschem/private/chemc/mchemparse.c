/*
   IMPLEMENTATION MODULE mchemparse.c
   Dieses Modul interpretiert die chemischen Reaktionen
   des Modelles.
*/

#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "mchemparse.h"

#define TRUE 1
#define FALSE 0

Educt educt[MAXEDUCT];
Product product[MAXPRODUCT];
Substance subst[MAXSUBST], *fast[MAXSUBST], *slow[MAXSUBST];
Reaction reaction[MAXREACT];
int neduct, netot, nproduct, oldneduct, oldnproduct, nsubst, nreact, lineno, chemerror,
    nfast, nslow, nspecial, nreactptr, nm, nox, nn2, nwater;
double konzunitfact, timeunitfact, convertorfact, fixedconc;
char lasttoken[256];
Reaction *reactionptr[MAXEDUCT+MAXPRODUCT];
KinReference reference;

const double kBoltz = 1.380662e-23;


double spow(double x, int y)
{
  int i;
  double p;
  if (!y)  return (1.);
  p = x;
  while (--y)  p *= x;
  return (p);
}

void PrintChemStatus()
{
  int i;
  char txt[30];
  printf("Substances:\n\nname		     sources       sinks\n");
  for (i = 0; i < nsubst; i++)  {
    printf("%-16s%12i%12i\n", subst[i].name, subst[i].nproduction, subst[i].ndecay);
  }
}

void CalcConvertor(void)
{
  convertorfact = kBoltz * reference.T / (1.e-15 * reference.press);
}

void ConvertUnits()
{
  reaction[nreact].K *= spow(konzunitfact, reaction[nreact].netot-1) * timeunitfact * fixedconc;
}

Substance *PlaceSubstance(char *name, short mustbenew)
{
  int i;
  Substance *s;
  for (i = nsubst, s = subst; i && strcmp(name, s->name); i--, s++);
  if (i > 0)  {
    if (mustbenew)  {
      fprintf(stderr,
	 "CHEM-ERROR: Line %i. Substance \"%s\" was declared twice.\n", name);
      return (NULL);
    }
    return (subst + nsubst - i);
  }
  if (nsubst >= MAXSUBST)  {
    fprintf(stderr,
       "FATAL CHEM-ERROR: Too much substances.\n"
       "This version of gongcho supports a maximum of %i.\n", MAXSUBST);
    return (NULL);
  }
  strcpy(subst[nsubst].name, name);
  subst[nsubst].subs = nsubst;
  subst[nsubst].inert = mustbenew;
  return (subst + nsubst++);
}

int PlaceEduct(char *name, int fact)
{
  Substance *new;
  int i;
  if (!fact)  {
    fprintf(stderr,
       "CHEM-ERROR: Line %i.0 is not allowed as a prefactor. Set to 1.\n",
       lineno);
    chemerror = 1;
    fact = 1;
  }
  netot += fact;
#ifdef FULLM
  if (!strcmp(name, "M"))  {
    nm = fact;
    return (0);
  }
  if (!strcmp(name, "O2"))  {
    nox = fact;
    return (0);
  }
  if (!strcmp(name, "N2"))  {
    nn2 = fact;
    return (0);
  }
#else
  if (!strcmp(name, "M"))  {
    fixedconc *= spow(1.e9, fact);
    return (0);
  }
  if (!strcmp(name, "N2"))  {
    fixedconc *= spow(780.8e6, fact);  /* Nach Weischet p.37 */
    return (0);
  }
  if (!strcmp(name, "O2"))  {
    fixedconc *= spow(209.5e6, fact);
    return (0);
  }
#endif
#ifdef WITHWAT
  if (!strcmp(name, "H2O"))  {
    nwater = fact;
    return (0);
  }
#endif
  if (neduct >= MAXEDUCT)  {
    fprintf(stderr,
       "FATAL CHEM-ERROR: Too many reaction educts.\n"
       "This version of meteochem supports a maximum of %i.\n", MAXEDUCT);
    return (1);
  }
  if (!(educt[neduct].comp = new = PlaceSubstance(name, FALSE)))  return (1);
  for (i = neduct; i-- > oldneduct; )
    if (new == educt[i].comp)  {
      fprintf(stderr,
         "CHEM-ERROR: Line %i. Substance %s occurs twice in the educts of this reaction.\n",
         lineno, name);
      chemerror = 1;
    }
  educt[neduct].prefact = fact;
  neduct++;
  return (0);
}

int PlaceProduct(char *name, double fact)
{
  Substance *new;
  int i;
  if (!fact)  {
    fprintf(stderr,
       "CHEM-ERROR: Line %i. 0 is not allowed as a prefactor. Set to 1.\n",
       lineno);
    chemerror = 1;
    fact = 1;
  }
  if (!strcmp(name, "M") || !strcmp(name, "O2") || !strcmp(name, "N2"))
    return (0);
  if (nproduct >= MAXPRODUCT)  {
    fprintf(stderr,
       "FATAL CHEM-ERROR: Too many reaction products.\n"
       "This version of meteochem supports a maximum of %i.\n", MAXPRODUCT);
    fprintf(stderr,
       "FATAL CHEM-ERROR: Too many reaction products.\n"
       "but the number is %i.\n", nproduct);
    return (1);
  }
  if (!(product[nproduct].comp = new = PlaceSubstance(name, FALSE)))  return (1);
  for (i = nproduct; i-- > oldnproduct; )
    if (new == product[i].comp)  {
      fprintf(stderr,
         "CHEM-ERROR: Line %i. Substance %s occurs twice in the products of this reaction.\n",
         lineno, name);
      chemerror = 1;
    }
  product[nproduct].prefact = fact;
  nproduct++;
  return (0);
}

int EndReaction()
{
  if (nreact >= MAXREACT)  {
    fprintf(stderr, 
       "Too many reactions. Maximum of this version is %i\n",
       MAXREACT);
       return (1);
  }
  reaction[nreact].educt = educt + oldneduct;
  reaction[nreact].product = product + oldnproduct;
  reaction[nreact].neduct = neduct - oldneduct;
  reaction[nreact].nproduct = nproduct - oldnproduct;
  reaction[nreact].netot = netot;
#ifdef FULLM
  reaction[nreact].nm = nm;
  reaction[nreact].nox = nox;
  reaction[nreact].nn2 = nn2;
  nm = nox = nn2 = 0;
#endif
#ifdef WITHWAT
  reaction[nreact].nwater = nwater;
  nwater = 0;
#endif
  ConvertUnits();
  oldneduct = neduct; oldnproduct = nproduct;
  netot = 0; fixedconc = 1.;
  nreact++;
  return (0);
}

yyerror(char *s)
{
  extern char *yytext;
  fprintf(stderr,
     "CHEM-ERROR: %s at line %i. Offending token: \"%s\"\n",
     s, lineno, lasttoken);
}

void AssignReactToSubst()
{
  int i, j, k;
  Reaction **rptr, *r;
  Substance *s;
  Educt *e;
  Product *p;
  rptr = reactionptr;
  for (i = nsubst, s = subst; i--; s++)  {
    s->ndecay = s->nproduction = 0;
    s->decay = rptr;
    for (j = nreact, r = reaction; j--; r++)  {
      for (k = r->neduct, e = r->educt; k && e->comp != s; k--, e++);
      if (k)  {*rptr++ = r; s->ndecay++;}
    }
    s->production = rptr;
    for (j = nreact, r = reaction; j--; r++)  {
      for (k = r->nproduct, p = r->product; k && p->comp != s; k--, p++);
      if (k)  {*rptr++ = r; s->nproduction++;}
    }
  }
  nreactptr = rptr - reactionptr;
}

int yywrap()
{
  return (1);
}

int ReadChemFile(char *fname)
{
  extern FILE *yyin;
  int i;
  short int analyse = 0;
  neduct = netot = oldneduct = nproduct = oldnproduct = nreact = 
  nfast = nslow = nsubst = nspecial = 0;
#ifdef FULLM
  nm = nn2 = nox = 0;
#endif
#ifdef WITHWAT
  nwater = 0;
#endif
  lineno = 1;
  timeunitfact = konzunitfact = 1.;
  reference.T = 298.15; reference.press = 101325.;
  fixedconc = 1.;
  CalcConvertor();
  if (!(yyin = fopen(fname, "r")))  {
    fprintf(stderr, "Unable to open \"%s\".", fname);
    return (1);
  }
  chemerror |= yyparse();
  if (chemerror)  return (1);
  PrintChemStatus();
  return (0);
}

