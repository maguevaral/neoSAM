/* 
   MODULE GenChem
   This Program takes an input file and generates automaticly Fortran-Routines
   for the Calculation of Reaction-Constants, Reaction-Rates, Production, and
   Loss of all Species
*/

#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdarg.h>
#include <math.h>
#include "mchemparse.h"


short gongcho;

void FortPrint(FILE *f, char *fmt, ...)
{
  static char buff[20480], *ep = buff;
  char *sp, tmp, cc = ' ';
  va_list ap;
  va_start(ap, fmt);
  vsprintf(ep, fmt, ap);
  va_end(ap);
  for (sp = buff; *ep; )  {
    if (*ep == '\n' || *ep == ';')  {
      *ep = 0;
      while (ep - sp > 66)  {
        tmp = sp[66];
        sp[66] = 0;
        fprintf(f, "     %c%s\n", cc, sp);
        sp += 66;
        *sp = tmp;
        cc = '*';
      }
      fprintf(f, "     %c%s\n", cc, sp);
      strcpy(buff, ep+1);
      ep = sp = buff;
      cc = ' ';
    }
    else  ep++;
  }
}

void PrintNames(FILE *f, char *include)
{
  int i;
  Substance *s;
  FortPrint(f, "\nsubroutine subsname(nsubs, nreac, name)\n");
  FortPrint(f, "character*12 name(%d)\n"
  	       "nsubs = %d\n"
  	       "nreac = %d\n", nsubst, nsubst, nreact);
  for (i = nsubst, s = subst; i--; s++)
    FortPrint(f, "name(%d) = '%s'\n", nsubst-i, s->name);
  FortPrint(f, "end\n\n");
}

void PrintBlockData(FILE *f,char *include)
{
  int i, j, k;
  Substance *s;
  Educt *e;
  Product *p;
  Reaction *r;
  FortPrint(f, "blockdata chemdata\n"
	       "implicit none\n"
	       "include '%s'\n", include);
  FortPrint(f, "data isdecay/");
  for (i = nsubst, s = subst; i--; s++)  {
    FortPrint(f, "%d", s->decay - reactionptr + 1);
    if (i)  FortPrint(f, ",");
  }
  FortPrint(f, "/\ndata isprod/");
  for (i = nsubst, s = subst; i--; s++)  {
    FortPrint(f, "%d", s->production - reactionptr + 1);
    if (i)  FortPrint(f, ",");
  }
  FortPrint(f, "/\ndata nsdecay/");
  for (i = nsubst, s = subst; i--; s++)  {
    FortPrint(f, "%d", s->ndecay);
    if (i)  FortPrint(f, ",");
  }
  FortPrint(f, "/\ndata nsprod/");
  for (i = nsubst, s = subst; i--; s++)  {
    FortPrint(f, "%d", s->nproduction);
    if (i)  FortPrint(f, ",");
  }
  FortPrint(f, "/\ndata iepref/");
  for (i = neduct, e = educt; i--; e++)  {
    FortPrint(f, "%d", e->prefact);
    if (i)  FortPrint(f, ",");
  }
  FortPrint(f, "/\ndata iesubs/");
  for (i = neduct, e = educt; i--; e++)  {
    FortPrint(f, "%d", e->comp - subst + 1);
    if (i)  FortPrint(f, ",");
  }
  FortPrint(f, "/\ndata ppref/");
  for (i = nproduct, p = product; i--; p++)  {
    FortPrint(f, "%g", p->prefact);
    if (i)  FortPrint(f, ",");
  }
  FortPrint(f, "/\ndata ipsubs/");
  for (i = nproduct, p = product; i--; p++)  {
    FortPrint(f, "%d", p->comp - subst + 1);
    if (i)  FortPrint(f, ",");
  }
  FortPrint(f, "/\ndata ired/");
  for (i = nreact, r = reaction; i--; r++)  {
    FortPrint(f, "%d,", r->educt - educt + 1);
  }
  FortPrint(f, "%d/\ndata irprod/", neduct + 1);
  for (i = nreact, r = reaction; i--; r++)  {
    FortPrint(f, "%d,", r->product - product + 1);
  }
  FortPrint(f, "%d/\ndata nretot/", nproduct + 1);
  for (i = nreact, r = reaction; i--; r++)  {
    FortPrint(f, "%d", r->netot);
    if (i)  FortPrint(f, ",");
  }
  FortPrint(f, "/\ndata irptr/");
  for (i = 0; i < nreactptr; i++)  {
    if (i)  FortPrint(f, ",");
    FortPrint(f, "%d", reactionptr[i] - reaction + 1);
  }
  FortPrint(f, "/\nend\n\n");
}

/*
void PrintNames(FILE *f)
{
  int i;
  Substance *s;
  FortPrint(f, "\ncharacter*12 function subsname(idx)\n"
	       "character*12 sname(%d)\n"
	       "data sname/", nsubst);
  for (i = nsubst, s = subst; i--; s++)
    FortPrint(f, "'%s'%c", s->name, i ? ',' : '/');
  FortPrint(f, "\n"
	       "subsname = sname(idx)\n"
	       "end\n\n");
}
*/

#ifdef FULLM

void PrintMs(FILE *f, Reaction *r)
{
  int i;
  if (r->nm)  {
/*    FortPrint(f, "*airc");
    if (r->nm != 1)  FortPrint(f, "**%d", r->nm); */
  }
  if (r->nox)  {
    FortPrint(f, "*%.4le", pow(0.2095, r->nox));
/*    if (r->nox != 1)  FortPrint(f, "**%d", r->nox); */
  }
  if (r->nn2)  {
    FortPrint(f, "*%.4le", pow(0.7808, r->nn2));
/*    if (r->nn2 != 1)  FortPrint(f, "**%d", r->nn2); */
  }
}

#endif

char *PrDouble(double d)
{
  static char buff[32];
  char *p;
  sprintf(buff, "%.10lg", d);
  for (p = buff; *p; p++)
    if (*p == 'e')  *p = 'd';
  return buff;
}

void PrintConstants(FILE *f)
{
  int i;
  Reaction *r;
  char buff1[80];
  double K;
  fprintf(f, "      subroutine calcconst(temp,airc,ahumid,zang,cnst,kphot,swrad)\n"
             "      include 'dim.h'\n"
             "      implicit double precision (a-k,o-z)\n"
	     "      double precision temp, airc, ahumid, zang\n"
             "      double precision cnst(%d)\n"
             "      logical swrad\n"
             "      double precision kphot(njm)\n"
	     "      ti = -1./temp\n"
	     "      if (zang .gt. 0.01) then\n"
	     "        cozang = cos(zang)\n"
	     "        secans = 1. / cozang\n"
	     "      endif\n"
	     "      acw = 1.608e9*ahumid\n", nreact);
  for (i = nreact, r = reaction; i--; r++)  {
    sprintf(buff1, "cnst(%d) = ", nreact - i);
    K = spow(1.e-9, r->netot-1) * r->K;
    switch (r->type)  {
    case THERMAL :
      FortPrint(f, "K = %s * exp(%lg * Ti)", PrDouble(K), r->EoR);
      break;
    case THERMAL2 :
      FortPrint(f, "K = %s * temp * temp * exp(%lg * Ti)", PrDouble(K), r->EoR);
      break;
    case TROE :
      FortPrint(f, "k0t = %s * (temp/300.)**%lg\n", PrDouble(r->k0), - r->N);
      FortPrint(f, "kinf = %s * (temp/300.)**%lg\n", PrDouble(r->kinf), - r->M);
      FortPrint(f, "K = %s*k0t*airc/(1.+k0t*airc/kinf)*"
	           "0.6**(1./(1.+(log10(k0t*airc/kinf))**2))",
	      PrDouble(K));
      break;
    case TROEQUIL :
      FortPrint(f, "k0t = %s * (temp/300.)**%lg\n", PrDouble(r->k0), - r->N);
      FortPrint(f, "kinf = %s * (temp/300.)**%lg\n", PrDouble(r->kinf), - r->M);
      FortPrint(f, "K = %s*exp(%lg*ti)*k0t*airc/(1.+k0t*airc/kinf)*"
	           "0.6**(1./(1.+(log10(k0t*airc/kinf))**2))",
	      PrDouble(K), r->EoR);
      break;
    case PHORAT :
      FortPrint(f, "if (zang .lt. 1.57) then\n"
	         "  K = %6.4f*phorat(kphot,swrad,cozang,%i)\n"
	         "else\n"
	         "  K = 0.\n"
	         "endif"
	         , r->K, (int)r->EoR);
      break;
    case SPECIAL :
      FortPrint(f, "%s\nK = K*%lg", r->formula, K);
      break;
    }
    if (r->netot > 2)
      FortPrint(f, "\n%sK*airc**%d", buff1, r->netot-1);
    else if (r->netot == 2)
      FortPrint(f, "\n%sK*airc", buff1);
    else
      FortPrint(f, "\n%sK", buff1);
#ifdef FULLM
    PrintMs(f, r);
#endif
#if WITHWAT
    if (r->nwater)  {
      FortPrint(f, "*acw");
      if (r->nwater > 1)  FortPrint(f, "**%d", r->nwater);
    }
#endif
    FortPrint(f, "\n");
  }
  FortPrint(f, "end\n\n");
}

void PrintRates(FILE *f)
{
  int i, j, k;
  Reaction *r;
  Educt *e;
  fprintf(f, "      subroutine calcrates(cnst,cc,rate)\n"
	     "      implicit none\n"
  	     "      double precision cnst(%d),cc(%d),rate(%d)\n",
	  nreact, nsubst, nreact);
  for (i = nreact, r = reaction; i--; r++)  {
    FortPrint(f, "rate(%d) = cnst(%d)", nreact-i, nreact-i);
    for (j = r->neduct, e = r->educt; j--; e++)
      if (e->prefact > 3)
        FortPrint(f, "*cc(%d)**%d", e->comp - subst + 1, e->prefact);
      else
        for (k = e->prefact; k--; )
          FortPrint(f, "*cc(%d)", e->comp - subst + 1);
    FortPrint(f, "\n");
  }
  FortPrint(f, "end\n\n");
}

int EdPrefact(Reaction *r, Substance *s)
{
  Educt *e;
  for (e = r->educt; e->comp != s; e++);
  return (e->prefact);
}

double ProdPrefact(Reaction *r, Substance *s)
{
  Product *p;
  for (p = r->product; p->comp != s; p++);
  return (p->prefact);
}

void PrintProduction(FILE *f)
{
  int i, j;
  Substance *s;
  Reaction **r;
  double pref;
  FortPrint(f, "subroutine calcprod(cc,rate,pr)\n"
	       "implicit none\n"
  	       "double precision cc(%d),rate(%d),pr(%d)\n", nsubst, nreact, nsubst);
  for (i = nsubst, s = subst; i--; s++)  {
    FortPrint(f, "pr(%d) = ", nsubst-i);
    if (!s->nproduction)  FortPrint(f, "0.");
    for (j = s->nproduction, r = s->production; j--; r++)  {
      pref = ProdPrefact(*r, s);
      if (pref != 1.)
        FortPrint(f, "%.3lf*rate(%d)", pref, *r - reaction + 1);
      else
        FortPrint(f, "rate(%d)", *r - reaction + 1);
      if (j)  FortPrint(f, "+");
    }
    FortPrint(f, "\n");
  }
  FortPrint(f, "end\n\n");
}

void PrintLoss(FILE *f)
{
  int i, j, k, l;
  Substance *s;
  Reaction **r;
  Educt *e;
  int pref;
  FortPrint(f, "subroutine calcloss(cc,cnst,rl)\n"
	       "implicit none\n"
  	       "double precision cc(%d),cnst(%d),rl(%d)\n", nsubst, nreact, nsubst);
  for (i = nsubst, s = subst; i--; s++)  {
    FortPrint(f, "rl(%d) = ", nsubst-i);
    if (!s->ndecay)  FortPrint(f, "0.");
    for (j = s->ndecay, r = s->decay; j--; r++)  {
      pref = EdPrefact(*r, s);
      FortPrint(f, "cnst(%d)", *r-reaction+1);
      if (pref != 1)
        FortPrint(f, "*%d", pref);
      for (k = (*r)->neduct, e = (*r)->educt; k--; e++)  {
        pref = e->prefact - (e->comp == s);
        if (pref > 3)
          FortPrint(f, "*cc(%d)**%d", e->comp-subst+1, pref);
        else
          for (l = pref; l--; )
            FortPrint(f, "*cc(%d)", e->comp-subst+1);
      }
      if (j)  FortPrint(f, "+");
    }
    FortPrint(f, "\n");
  }
  FortPrint(f, "end\n\n");
}

void PrintCommons(FILE *f)
{
  FortPrint(f, "integer nsubst,neduct,nprod,nreact,nrptr\n");
  FortPrint(f, "double precision rth,dcdt,oldc,ppref\n");
  FortPrint(f, "integer isdecay,isprod,nsdecay,nsprod,isfast,iepref,iesubs,"
	       "ipsubs,ired,irprod,nretot,irptr,ifast,nfast,islow,nslow\n");
  FortPrint(f, "parameter (nsubst=%d,neduct=%d,nprod=%d,nreact=%d,nrptr=%d)\n",
     nsubst, neduct, nproduct, nreact, nreactptr);
  FortPrint(f, "logical isisfast(nsubst)\n");
  FortPrint(f, "common/chemc/rth(nsubst),dcdt(nsubst),oldc(nsubst),"
     "isdecay(nsubst),isprod(nsubst),nsdecay(nsubst),nsprod(nsubst),"
     "isfast(nsubst),isisfast,iepref(neduct),iesubs(neduct),"
     "ppref(nprod),ipsubs(nprod),ired(nreact+1),irprod(nreact+1),"
     "nretot(nreact),irptr(nrptr),ifast(nsubst),islow(nsubst),"
     "nfast,nslow\n");
}

int main(int argc, char *argv[])
{
  FILE *f;
  if (argc != 3 && (argc != 5 || strcmp(argv[1], "-gongcho")))  {
    fprintf(stderr, "Usage: %s <chem-file> <fortran-file>\n"
                    "or   : %s -gongcho <chem-file> <fortran-file> <include-file>\n",
                    argv[0], argv[0]);
    exit (1);
  }
  if (gongcho = (argc == 5))  {
    if (ReadChemFile(argv[2]))  exit (1);
    if (!strcmp("-", argv[3]))  f = stdout;
    else if (!(f = fopen(argv[3], "w")))  {
      fprintf(stderr, "Error opening \"%s\"\n", argv[3]);
      exit (2);
    }
    PrintBlockData(f, argv[4]);
    PrintNames(f, argv[4]);
    PrintConstants(f);
    fclose(f);
    if (!(f = fopen(argv[4], "w")))  {
      fprintf(stderr, "Error opening \"%s\"\n", argv[4]);
      exit (2);
    }
    PrintCommons(f);
    fclose(f);
  }
  else  {
    if (ReadChemFile(argv[1]))  exit (1);
    if (!strcmp("-", argv[2]))  f = stdout;
    else if (!(f = fopen(argv[2], "w")))  {
      fprintf(stderr, "Error opening \"%s\"\n", argv[2]);
      exit (2);
    }
    PrintNames(f, NULL);
    PrintConstants(f);
    PrintRates(f);
    PrintProduction(f);
    PrintLoss(f);
    fclose(f);
  }
  exit (0);
}
