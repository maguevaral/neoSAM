/*
   DEFINITION MODULE mchemparse.h
   Strukturdefinitionen fuer die Chemieberechnungen.
*/


#define MAXSUBST 150
#define MAXEDUCT 600
#define MAXPRODUCT 1800
#define MAXREACT 900
#define TOKENLEN 16

extern const double kBoltz;

typedef char Token[TOKENLEN];

typedef enum {THERMAL, THERMAL2, TROE, TROEQUIL, PHORAT, SPECIAL, PHOTODISS}  KinType;

typedef struct  {
  int subs;
  double ht, dcdt, oldc;
  Token name;
  struct Reaction **decay, **production;
  int ndecay, nproduction, fastidx, take_as_fast, inert;
}  Substance;

typedef struct  {
  int prefact;
  Substance *comp;
}  Educt;

typedef struct  {
  double prefact;
  Substance *comp;
}  Product;

typedef struct Reaction  {
  Educt *educt;
  Product *product;
  double K, EoR, N, M, k0, kinf, rate, Ke;
  char *formula;
  int neduct, nproduct, netot, specidx, specialine, nwater;
#ifdef FULLM
  int nm, nox, nn2;
#endif
  KinType type;
}  Reaction;

typedef struct  {
  double press, T;
}  KinReference;

typedef struct ProductionDesc  {
  double *pps;
  int subs;
  struct ProductionDesc *next;
}  ProductionDesc;

extern Educt educt[MAXEDUCT];
extern Product product[MAXPRODUCT];
extern Substance subst[MAXSUBST], *fast[MAXSUBST], *slow[MAXSUBST];
extern Reaction reaction[MAXREACT];
extern int neduct, netot, nproduct, oldneduct, oldnproduct, 
   nreact, nsubst, lineno, chemerror, nfast, nslow, nspecial, nreactptr;
extern double konzunitfact, timeunitfact, convertorfact, fixedconc;
extern char lasttoken[];
extern Reaction *reactionptr[];
extern KinReference reference;
extern int allfast;
extern ProductionDesc *prodd;

double spow(double x, int y);

Substance *PlaceSubstance(char *name, short mustbenew);

int PlaceEduct(char *name, int fact);

int PlaceProduct(char *name, double fact);

int EndReaction();

void SetSubstKonz(char *name, double conz);

void ConvertUnits(void);

int ReadChemFile(char *fname);

