typedef union  {
  int ival;
  double dval;
  double *dref;
  char *item;
} YYSTYPE;
#define	INTNUM	257
#define	DELIMITER	258
#define	NONSENSE	259
#define	PHOTOKIN	260
#define	THERMKIN	261
#define	TERM2KIN	262
#define	TROEKIN	263
#define	TROEQUILKIN	264
#define	SPECIALKIN	265
#define	UNIT	266
#define	A_UNIT	267
#define	REACTIONS	268
#define	SUBSTANCES	269
#define	END	270
#define	REF	271
#define	FLOATNUM	272
#define	SUBSTNAME	273
#define	STRING	274
#define	A_REF	275


extern YYSTYPE yylval;
