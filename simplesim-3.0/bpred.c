/* bpred.c - branch predictor routines */

/* SimpleScalar(TM) Tool Suite
 * Copyright (C) 1994-2003 by Todd M. Austin, Ph.D. and SimpleScalar, LLC.
 * All Rights Reserved.
 *
 * THIS IS A LEGAL DOCUMENT, BY USING SIMPLESCALAR,
 * YOU ARE AGREEING TO THESE TERMS AND CONDITIONS.
 *
 * No portion of this work may be used by any commercial entity, or for any
 * commercial purpose, without the prior, written permission of SimpleScalar,
 * LLC (info@simplescalar.com). Nonprofit and noncommercial use is permitted
 * as described below.
 *
 * 1. SimpleScalar is provided AS IS, with no warranty of any kind, express
 * or implied. The user of the program accepts full responsibility for the
 * application of the program and the use of any results.
 *
 * 2. Nonprofit and noncommercial use is encouraged. SimpleScalar may be
 * downloaded, compiled, executed, copied, and modified solely for nonprofit,
 * educational, noncommercial research, and noncommercial scholarship
 * purposes provided that this notice in its entirety accompanies all copies.
 * Copies of the modified software can be delivered to persons who use it
 * solely for nonprofit, educational, noncommercial research, and
 * noncommercial scholarship purposes provided that this notice in its
 * entirety accompanies all copies.
 *
 * 3. ALL COMMERCIAL USE, AND ALL USE BY FOR PROFIT ENTITIES, IS EXPRESSLY
 * PROHIBITED WITHOUT A LICENSE FROM SIMPLESCALAR, LLC (info@simplescalar.com).
 *
 * 4. No nonprofit user may place any restrictions on the use of this software,
 * including as modified by the user, by any other authorized user.
 *
 * 5. Noncommercial and nonprofit users may distribute copies of SimpleScalar
 * in compiled or executable form as set forth in Section 2, provided that
 * either: (A) it is accompanied by the corresponding machine-readable source
 * code, or (B) it is accompanied by a written offer, with no time limit, to
 * give anyone a machine-readable copy of the corresponding source code in
 * return for reimbursement of the cost of distribution. This written offer
 * must permit verbatim duplication by anyone, or (C) it is distributed by
 * someone who received only the executable form, and is accompanied by a
 * copy of the written offer of source code.
 *
 * 6. SimpleScalar was developed by Todd M. Austin, Ph.D. The tool suite is
 * currently maintained by SimpleScalar LLC (info@simplescalar.com). US Mail:
 * 2395 Timbercrest Court, Ann Arbor, MI 48105.
 *
 * Copyright (C) 1994-2003 by Todd M. Austin, Ph.D. and SimpleScalar, LLC.
 */


#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

#include "host.h"
#include "misc.h"
#include "machine.h"
#include "bpred.h"

/* turn this on to enable the SimpleScalar 2.0 RAS bug */
/* #define RAS_BUG_COMPATIBLE */

/* create a branch predictor */
struct bpred_t *			/* branch predictory instance */
bpred_create(enum bpred_class class,	/* type of predictor to create */
	     unsigned int bimod_size,	/* bimod table size */
	     unsigned int l1size,	/* 2lev l1 table size */
	     unsigned int l2size,	/* 2lev l2 table size */
	     unsigned int meta_size,	/* meta table size */
	     unsigned int shift_width,	/* history register width */
	     unsigned int xor,  	/* history xor address flag */
	     unsigned int btb_sets,	/* number of sets in BTB */
	     unsigned int btb_assoc,	/* BTB associativity */
	     unsigned int retstack_size) /* num entries in ret-addr stack */
{
  struct bpred_t *pred;

  if (!(pred = calloc(1, sizeof(struct bpred_t))))
    fatal("out of virtual memory");

  pred->class = class;

  switch (class) {
	  //add a case for our ahead predictor
  case BPredAhead:
  case BPredComb:
    /* bimodal component */
    pred->dirpred.bimod =
      bpred_dir_create(BPred2bit, bimod_size, 0, 0, 0);

    /* 2-level component */
    pred->dirpred.twolev =
      bpred_dir_create(BPred2Level, l1size, l2size, shift_width, xor);

    /* metapredictor component */
    pred->dirpred.meta =
      bpred_dir_create(BPred2bit, meta_size, 0, 0, 0);

    break;

  case BPred2Level:
    pred->dirpred.twolev =
      bpred_dir_create(class, l1size, l2size, shift_width, xor);

    break;

  case BPred2bit:
    pred->dirpred.bimod =
      bpred_dir_create(class, bimod_size, 0, 0, 0);

  case BPredTaken:
  case BPredNotTaken:
    /* no other state */
    break;

  default:
    panic("bogus predictor class");
  }

	int i;

  /* allocate ret-addr stack */
  switch (class) {
  case BPredAhead:
	/*(AHEAD) Allocate EBTBs, Registers, and Small Table*/
	//Small table
	if (!(pred->pred_table.btb_data = calloc(PRED_TABLE_SIZE, sizeof(struct bpred_btb_ent_t))))
		fatal("cannot allocate pred_table");
	pred->pred_table.sets = 1;
	pred->pred_table.assoc = PRED_TABLE_SIZE;

	if (pred->pred_table.assoc > 1)
	{
		for (i=0; i < (pred->pred_table.assoc*pred->pred_table.sets); i++)
	  {
	    if (i % pred->pred_table.assoc != pred->pred_table.assoc - 1)
	      pred->pred_table.btb_data[i].next = &pred->pred_table.btb_data[i+1];
	    else
	      pred->pred_table.btb_data[i].next = NULL;

	    if (i % pred->pred_table.assoc != pred->pred_table.assoc - 1)
	      pred->pred_table.btb_data[i+1].prev = &pred->pred_table.btb_data[i];
	  }
	}

	//dbpb
	if (!(pred->dbpb.dbpb_data = calloc(DBPB_ASSOC * DBPB_SETS, sizeof(struct dbpb_ent_t))))
		fatal("cannot allocate dbpb");
	pred->dbpb.sets = DBPB_SETS;
	pred->dbpb.assoc = DBPB_ASSOC;

	// initialize the plru values
	for (i = 0; i < pred->dbpb.assoc * pred->dbpb.sets; i += pred->dbpb.assoc)
	{
		int j;
		for (j = 0; j < pred->dbpb.assoc; j++)
		{
			pred->dbpb.dbpb_data[i+j].addr = 0; //effectively nullptr
			pred->dbpb.dbpb_data[i+j].plru = j;
		}
	}

	//sbpb
	if (!(pred->sbpb.sbpb_data = calloc(SBPB_ASSOC, sizeof(struct sbpb_ent_t))))
		fatal("cannot allocate sbpb");

	pred->sbpb.sets = SBPB_SETS;
	pred->sbpb.assoc = SBPB_ASSOC;

	for (i=0; i < pred->sbpb.assoc; i++)
	{
		pred->sbpb.sbpb_data[i].branch_update_count = 0;
		pred->sbpb.sbpb_data[i].pred_flag = 1;
		pred->sbpb.sbpb_data[i].plru = i;

		if (!(pred->sbpb.sbpb_data[i].target_pairs = calloc(SBPB_ASSOC, sizeof(struct targ_count_pair))))
			fatal("cannot allocate sbpb target_counter pairs");

		int k;
		for (k=0; k<pred->sbpb.sets; k++)
		{
			pred->sbpb.sbpb_data[i].target_pairs[k].address = 0; // nullptr
			pred->sbpb.sbpb_data[i].target_pairs[k].pmru = k;
		}
	}

	//tprt
	
	if (!(pred->tprt.tprt_data = calloc(TPRT_SIZE, sizeof(struct tprt_ent_t))))
		fatal("cannot allocate tprt");
	pred->tprt.size = TPRT_SIZE;

	for (i=0; i < pred->tprt.size; i++)
	{
		pred->tprt.tprt_data[i].addr = 0;
		pred->tprt.tprt_data[i].target = 0;
	}

	//tpht
	if (!(pred->tpht.tpht_data = calloc(TPHT_SIZE, sizeof(struct tpht_ent_t))))
		fatal("cannot allocate tpht");
	pred->tpht.size = TPHT_SIZE;

	for (i=0; i < pred->tpht.size; i++)
	{
		pred->tpht.tpht_data[i].next_targ_number = 0;
	}
		pred->ahead_conf_size = AHEAD_CONF_TABLE_SIZE;
	pred->ahead_conf_table =
	  calloc(pred->ahead_conf_size, sizeof(unsigned char));
	if (!pred->ahead_conf_table)
	  fatal("cannot allocate ahead confidence table");

	for (i = 0; i < pred->ahead_conf_size; i++)
	  pred->ahead_conf_table[i] = AHEAD_CONF_INIT;
	/* adaptive-ahead instrumentation defaults */
	pred->ahead_last_window = AHEAD_WIN_MED;
	pred->ahead_last_conf = AHEAD_CONF_MED;

  case BPredComb:
  case BPred2Level:
  case BPred2bit:
    {

      /* allocate BTB */
      if (!btb_sets || (btb_sets & (btb_sets-1)) != 0)
	fatal("number of BTB sets must be non-zero and a power of two");
      if (!btb_assoc || (btb_assoc & (btb_assoc-1)) != 0)
	fatal("BTB associativity must be non-zero and a power of two");

      if (!(pred->btb.btb_data = calloc(btb_sets * btb_assoc,
					sizeof(struct bpred_btb_ent_t))))
	fatal("cannot allocate BTB");

      pred->btb.sets = btb_sets;
      pred->btb.assoc = btb_assoc;

      if (pred->btb.assoc > 1)
	for (i=0; i < (pred->btb.assoc*pred->btb.sets); i++)
	  {
	    if (i % pred->btb.assoc != pred->btb.assoc - 1)
	      pred->btb.btb_data[i].next = &pred->btb.btb_data[i+1];
	    else
	      pred->btb.btb_data[i].next = NULL;

	    if (i % pred->btb.assoc != pred->btb.assoc - 1)
	      pred->btb.btb_data[i+1].prev = &pred->btb.btb_data[i];
	  }

      /* allocate retstack */
      if ((retstack_size & (retstack_size-1)) != 0)
	fatal("Return-address-stack size must be zero or a power of two");

      pred->retstack.size = retstack_size;
      if (retstack_size)
	if (!(pred->retstack.stack = calloc(retstack_size,
					    sizeof(struct bpred_btb_ent_t))))
	  fatal("cannot allocate return-address-stack");
      pred->retstack.tos = retstack_size - 1;

      break;
    }

  case BPredTaken:
  case BPredNotTaken:
    /* no other state */
    break;
  default:
    panic("bogus predictor class");
  }

  return pred;
}

/* create a branch direction predictor */
struct bpred_dir_t *		/* branch direction predictor instance */
bpred_dir_create (
  enum bpred_class class,	/* type of predictor to create */
  unsigned int l1size,	 	/* level-1 table size */
  unsigned int l2size,	 	/* level-2 table size (if relevant) */
  unsigned int shift_width,	/* history register width */
  unsigned int xor)	    	/* history xor address flag */
{
  struct bpred_dir_t *pred_dir;
  unsigned int cnt;
  int flipflop;

  if (!(pred_dir = calloc(1, sizeof(struct bpred_dir_t))))
    fatal("out of virtual memory");

  pred_dir->class = class;

  cnt = -1;
  switch (class) {
  case BPred2Level:
    {
      if (!l1size || (l1size & (l1size-1)) != 0)
	fatal("level-1 size, `%d', must be non-zero and a power of two",
	      l1size);
      pred_dir->config.two.l1size = l1size;

      if (!l2size || (l2size & (l2size-1)) != 0)
	fatal("level-2 size, `%d', must be non-zero and a power of two",
	      l2size);
      pred_dir->config.two.l2size = l2size;

      if (!shift_width || shift_width > 30)
	fatal("shift register width, `%d', must be non-zero and positive",
	      shift_width);
      pred_dir->config.two.shift_width = shift_width;

      pred_dir->config.two.xor = xor;
      pred_dir->config.two.shiftregs = calloc(l1size, sizeof(int));
      if (!pred_dir->config.two.shiftregs)
	fatal("cannot allocate shift register table");

      pred_dir->config.two.l2table = calloc(l2size, sizeof(unsigned char));
      if (!pred_dir->config.two.l2table)
	fatal("cannot allocate second level table");

      /* initialize counters to weakly this-or-that */
      flipflop = 1;
      for (cnt = 0; cnt < l2size; cnt++)
	{
	  pred_dir->config.two.l2table[cnt] = flipflop;
	  flipflop = 3 - flipflop;
	}

      break;
    }

  case BPred2bit:
    if (!l1size || (l1size & (l1size-1)) != 0)
      fatal("2bit table size, `%d', must be non-zero and a power of two",
	    l1size);
    pred_dir->config.bimod.size = l1size;
    if (!(pred_dir->config.bimod.table =
	  calloc(l1size, sizeof(unsigned char))))
      fatal("cannot allocate 2bit storage");
    /* initialize counters to weakly this-or-that */
    flipflop = 1;
    for (cnt = 0; cnt < l1size; cnt++)
      {
	pred_dir->config.bimod.table[cnt] = flipflop;
	flipflop = 3 - flipflop;
      }

    break;

  case BPredTaken:
  case BPredNotTaken:
    /* no other state */
    break;
  default:
    panic("bogus branch direction predictor class");
  }

  return pred_dir;
}

/* print branch direction predictor configuration */
void
bpred_dir_config(
  struct bpred_dir_t *pred_dir,	/* branch direction predictor instance */
  char name[],			/* predictor name */
  FILE *stream)			/* output stream */
{
  switch (pred_dir->class) {
  case BPred2Level:
    fprintf(stream,
      "pred_dir: %s: 2-lvl: %d l1-sz, %d bits/ent, %s xor, %d l2-sz, direct-mapped\n",
      name, pred_dir->config.two.l1size, pred_dir->config.two.shift_width,
      pred_dir->config.two.xor ? "" : "no", pred_dir->config.two.l2size);
    break;

  case BPred2bit:
    fprintf(stream, "pred_dir: %s: 2-bit: %d entries, direct-mapped\n",
      name, pred_dir->config.bimod.size);
    break;

  case BPredTaken:
    fprintf(stream, "pred_dir: %s: predict taken\n", name);
    break;

  case BPredNotTaken:
    fprintf(stream, "pred_dir: %s: predict not taken\n", name);
    break;

  default:
    panic("bogus branch direction predictor class");
  }
}

/* print branch predictor configuration */
void
bpred_config(struct bpred_t *pred,	/* branch predictor instance */
	     FILE *stream)		/* output stream */
{
  switch (pred->class) {
  case BPredAhead:
	  /*(AHEAD)*/
    bpred_dir_config (pred->dirpred.bimod, "bimod", stream);
    bpred_dir_config (pred->dirpred.twolev, "2lev", stream);
    bpred_dir_config (pred->dirpred.meta, "meta", stream);
    fprintf(stream, "btb: %d sets x %d associativity",
	    pred->btb.sets, pred->btb.assoc);
    fprintf(stream, "ret_stack: %d entries", pred->retstack.size);
    //pred_table
	fprintf(stream, "small table: %d sets x %d associativity",
	    pred->pred_table.sets, pred->pred_table.assoc);
    //dbpb
	fprintf(stream, "dbpb: %d sets x %d associativity",
	    pred->dbpb.sets, pred->dbpb.assoc);
    //sbpb
	fprintf(stream, "sbpb: %d sets x %d associativity",
	    pred->sbpb.sets, pred->sbpb.assoc);
    //tprt
	fprintf(stream, "tprt: %d size",
	    pred->tprt.size);
    //tpht
	fprintf(stream, "tpht: %d size",
	    pred->tpht.size);

    break;

  case BPredComb:
    bpred_dir_config (pred->dirpred.bimod, "bimod", stream);
    bpred_dir_config (pred->dirpred.twolev, "2lev", stream);
    bpred_dir_config (pred->dirpred.meta, "meta", stream);
    fprintf(stream, "btb: %d sets x %d associativity",
	    pred->btb.sets, pred->btb.assoc);
    fprintf(stream, "ret_stack: %d entries", pred->retstack.size);
    break;

  case BPred2Level:
    bpred_dir_config (pred->dirpred.twolev, "2lev", stream);
    fprintf(stream, "btb: %d sets x %d associativity",
	    pred->btb.sets, pred->btb.assoc);
    fprintf(stream, "ret_stack: %d entries", pred->retstack.size);
    break;

  case BPred2bit:
    bpred_dir_config (pred->dirpred.bimod, "bimod", stream);
    fprintf(stream, "btb: %d sets x %d associativity",
	    pred->btb.sets, pred->btb.assoc);
    fprintf(stream, "ret_stack: %d entries", pred->retstack.size);
    break;

  case BPredTaken:
    bpred_dir_config (pred->dirpred.bimod, "taken", stream);
    break;
  case BPredNotTaken:
    bpred_dir_config (pred->dirpred.bimod, "nottaken", stream);
    break;



  default:
    panic("bogus branch predictor class");
  }
}

/* print predictor stats */
void
bpred_stats(struct bpred_t *pred,	/* branch predictor instance */
	    FILE *stream)		/* output stream */
{
  fprintf(stream, "pred: addr-prediction rate = %f\n",
	  (double)pred->addr_hits/(double)(pred->addr_hits+pred->misses));
  fprintf(stream, "pred: dir-prediction rate = %f\n",
	  (double)pred->dir_hits/(double)(pred->dir_hits+pred->misses));
}

/* register branch predictor stats */
void
bpred_reg_stats(struct bpred_t *pred,	/* branch predictor instance */
		struct stat_sdb_t *sdb)	/* stats database */
{
  char buf[512], buf1[512], *name;

  /* get a name for this predictor */
  switch (pred->class)
    {
    case BPredComb:
      name = "bpred_comb";
      break;
    case BPred2Level:
      name = "bpred_2lev";
      break;
    case BPred2bit:
      name = "bpred_bimod";
      break;
    case BPredTaken:
      name = "bpred_taken";
      break;
    case BPredNotTaken:
      name = "bpred_nottaken";
      break;
    case BPredAhead:
      name = "bpred_ahead";
      break;
    default:
      panic("bogus branch predictor class");
    }

  sprintf(buf, "%s.lookups", name);
  stat_reg_counter(sdb, buf, "total number of bpred lookups",
		   &pred->lookups, 0, NULL);
  sprintf(buf, "%s.updates", name);
  sprintf(buf1, "%s.dir_hits + %s.misses", name, name);
  stat_reg_formula(sdb, buf, "total number of updates", buf1, "%12.0f");
  sprintf(buf, "%s.addr_hits", name);
  stat_reg_counter(sdb, buf, "total number of address-predicted hits",
		   &pred->addr_hits, 0, NULL);
  sprintf(buf, "%s.dir_hits", name);
  stat_reg_counter(sdb, buf,
		   "total number of direction-predicted hits "
		   "(includes addr-hits)",
		   &pred->dir_hits, 0, NULL);
  if (pred->class == BPredComb)
    {
      sprintf(buf, "%s.used_bimod", name);
      stat_reg_counter(sdb, buf,
		       "total number of bimodal predictions used",
		       &pred->used_bimod, 0, NULL);
      sprintf(buf, "%s.used_2lev", name);
      stat_reg_counter(sdb, buf,
		       "total number of 2-level predictions used",
		       &pred->used_2lev, 0, NULL);
    }
  sprintf(buf, "%s.misses", name);
  stat_reg_counter(sdb, buf, "total number of misses", &pred->misses, 0, NULL);
  sprintf(buf, "%s.jr_hits", name);
  stat_reg_counter(sdb, buf,
		   "total number of address-predicted hits for JR's",
		   &pred->jr_hits, 0, NULL);
  sprintf(buf, "%s.jr_seen", name);
  stat_reg_counter(sdb, buf,
		   "total number of JR's seen",
		   &pred->jr_seen, 0, NULL);
  sprintf(buf, "%s.jr_non_ras_hits.PP", name);
  stat_reg_counter(sdb, buf,
		   "total number of address-predicted hits for non-RAS JR's",
		   &pred->jr_non_ras_hits, 0, NULL);
  sprintf(buf, "%s.jr_non_ras_seen.PP", name);
  stat_reg_counter(sdb, buf,
		   "total number of non-RAS JR's seen",
		   &pred->jr_non_ras_seen, 0, NULL);
  sprintf(buf, "%s.bpred_addr_rate", name);
  sprintf(buf1, "%s.addr_hits / %s.updates", name, name);
  stat_reg_formula(sdb, buf,
		   "branch address-prediction rate (i.e., addr-hits/updates)",
		   buf1, "%9.4f");
  sprintf(buf, "%s.bpred_dir_rate", name);
  sprintf(buf1, "%s.dir_hits / %s.updates", name, name);
  stat_reg_formula(sdb, buf,
		  "branch direction-prediction rate (i.e., all-hits/updates)",
		  buf1, "%9.4f");
  sprintf(buf, "%s.bpred_jr_rate", name);
  sprintf(buf1, "%s.jr_hits / %s.jr_seen", name, name);
  stat_reg_formula(sdb, buf,
		  "JR address-prediction rate (i.e., JR addr-hits/JRs seen)",
		  buf1, "%9.4f");
  sprintf(buf, "%s.bpred_jr_non_ras_rate.PP", name);
  sprintf(buf1, "%s.jr_non_ras_hits.PP / %s.jr_non_ras_seen.PP", name, name);
  stat_reg_formula(sdb, buf,
		   "non-RAS JR addr-pred rate (ie, non-RAS JR hits/JRs seen)",
		   buf1, "%9.4f");
  sprintf(buf, "%s.retstack_pushes", name);
  stat_reg_counter(sdb, buf,
		   "total number of address pushed onto ret-addr stack",
		   &pred->retstack_pushes, 0, NULL);
  sprintf(buf, "%s.retstack_pops", name);
  stat_reg_counter(sdb, buf,
		   "total number of address popped off of ret-addr stack",
		   &pred->retstack_pops, 0, NULL);
  sprintf(buf, "%s.used_ras.PP", name);
  stat_reg_counter(sdb, buf,
		   "total number of RAS predictions used",
		   &pred->used_ras, 0, NULL);
  sprintf(buf, "%s.ras_hits.PP", name);
  stat_reg_counter(sdb, buf,
		   "total number of RAS hits",
		   &pred->ras_hits, 0, NULL);
  sprintf(buf, "%s.ras_rate.PP", name);
  sprintf(buf1, "%s.ras_hits.PP / %s.used_ras.PP", name, name);
  stat_reg_formula(sdb, buf,
		   "RAS prediction rate (i.e., RAS hits/used RAS)",
		   buf1, "%9.4f");
  /*(AHEAD) Add information here to cover changes with BHTP?*/

  //(adaptive-ahead) Add stats for confidence levels and window sizes
  sprintf(buf, "%s.ahead_conf_low", name);
	stat_reg_counter(sdb, buf, "low-confidence AHEAD lookups",
					&pred->ahead_conf_low, 0, NULL);

	sprintf(buf, "%s.ahead_conf_med", name);
	stat_reg_counter(sdb, buf, "medium-confidence AHEAD lookups",
					&pred->ahead_conf_med, 0, NULL);

	sprintf(buf, "%s.ahead_conf_high", name);
	stat_reg_counter(sdb, buf, "high-confidence AHEAD lookups",
					&pred->ahead_conf_high, 0, NULL);
	
	sprintf(buf, "%s.ahead_window_sum", name);
	stat_reg_counter(sdb, buf, "sum of chosen AHEAD windows",
					&pred->ahead_window_sum, 0, NULL);

	sprintf(buf, "%s.ahead_window_samples", name);
	stat_reg_counter(sdb, buf, "number of AHEAD window samples",
					&pred->ahead_window_samples, 0, NULL);

	sprintf(buf, "%s.ahead_avg_window", name);
	sprintf(buf1, "%s.ahead_window_sum / %s.ahead_window_samples", name, name);
	stat_reg_formula(sdb, buf, "average chosen AHEAD window", buf1, "%9.4f");

	sprintf(buf, "%s.ahead_win2_uses", name);
	stat_reg_counter(sdb, buf, "number of times adaptive window 2 was chosen",
					&pred->ahead_win2_uses, 0, NULL);

	sprintf(buf, "%s.ahead_win4_uses", name);
	stat_reg_counter(sdb, buf, "number of times adaptive window 4 was chosen",
					&pred->ahead_win4_uses, 0, NULL);

	sprintf(buf, "%s.ahead_win8_uses", name);
	stat_reg_counter(sdb, buf, "number of times adaptive window 8 was chosen",
					&pred->ahead_win8_uses, 0, NULL);

	sprintf(buf, "%s.ahead_win2_hits", name);
	stat_reg_counter(sdb, buf, "correct predictions when window 2 was used",
					&pred->ahead_win2_hits, 0, NULL);

	sprintf(buf, "%s.ahead_win4_hits", name);
	stat_reg_counter(sdb, buf, "correct predictions when window 4 was used",
					&pred->ahead_win4_hits, 0, NULL);

	sprintf(buf, "%s.ahead_win8_hits", name);
	stat_reg_counter(sdb, buf, "correct predictions when window 8 was used",
					&pred->ahead_win8_hits, 0, NULL);

	sprintf(buf, "%s.ahead_win2_misses", name);
	stat_reg_counter(sdb, buf, "incorrect predictions when window 2 was used",
					&pred->ahead_win2_misses, 0, NULL);

	sprintf(buf, "%s.ahead_win4_misses", name);
	stat_reg_counter(sdb, buf, "incorrect predictions when window 4 was used",
					&pred->ahead_win4_misses, 0, NULL);

	sprintf(buf, "%s.ahead_win8_misses", name);
	stat_reg_counter(sdb, buf, "incorrect predictions when window 8 was used",
					&pred->ahead_win8_misses, 0, NULL);
}

void
bpred_after_priming(struct bpred_t *bpred)
{
  if (bpred == NULL)
    return;

  bpred->lookups = 0;
  bpred->addr_hits = 0;
  bpred->dir_hits = 0;
  bpred->used_ras = 0;
  bpred->used_bimod = 0;
  bpred->used_2lev = 0;
  bpred->jr_hits = 0;
  bpred->jr_seen = 0;
  bpred->misses = 0;
  bpred->retstack_pops = 0;
  bpred->retstack_pushes = 0;
  bpred->ras_hits = 0;
  bpred->ahead_conf_low = 0;
	bpred->ahead_conf_med = 0;
	bpred->ahead_conf_high = 0;

	bpred->ahead_win2_uses = 0;
	bpred->ahead_win4_uses = 0;
	bpred->ahead_win8_uses = 0;

	bpred->ahead_win2_hits = 0;
	bpred->ahead_win4_hits = 0;
	bpred->ahead_win8_hits = 0;

	bpred->ahead_win2_misses = 0;
	bpred->ahead_win4_misses = 0;
	bpred->ahead_win8_misses = 0;

	bpred->ahead_window_sum = 0;
	bpred->ahead_window_samples = 0;
}

#define BIMOD_HASH(PRED, ADDR)						\
  ((((ADDR) >> 19) ^ ((ADDR) >> MD_BR_SHIFT)) & ((PRED)->config.bimod.size-1))
    /* was: ((baddr >> 16) ^ baddr) & (pred->dirpred.bimod.size-1) */

/* predicts a branch direction */
char *						/* pointer to counter */
bpred_dir_lookup(struct bpred_dir_t *pred_dir,	/* branch dir predictor inst */
		 md_addr_t baddr)		/* branch address */
{
  unsigned char *p = NULL;

  /* Except for jumps, get a pointer to direction-prediction bits */
  switch (pred_dir->class) {
    case BPred2Level:
      {
	int l1index, l2index;

        /* traverse 2-level tables */
        l1index = (baddr >> MD_BR_SHIFT) & (pred_dir->config.two.l1size - 1);
        l2index = pred_dir->config.two.shiftregs[l1index];
        if (pred_dir->config.two.xor)
	  {
#if 1
	    /* this L2 index computation is more "compatible" to McFarling's
	       verison of it, i.e., if the PC xor address component is only
	       part of the index, take the lower order address bits for the
	       other part of the index, rather than the higher order ones */
	    l2index = (((l2index ^ (baddr >> MD_BR_SHIFT))
			& ((1 << pred_dir->config.two.shift_width) - 1))
		       | ((baddr >> MD_BR_SHIFT)
			  << pred_dir->config.two.shift_width));
#else
	    l2index = l2index ^ (baddr >> MD_BR_SHIFT);
#endif
	  }
	else
	  {
	    l2index =
	      l2index
		| ((baddr >> MD_BR_SHIFT) << pred_dir->config.two.shift_width);
	  }
        l2index = l2index & (pred_dir->config.two.l2size - 1);

        /* get a pointer to prediction state information */
        p = &pred_dir->config.two.l2table[l2index];
      }
      break;
    case BPred2bit:
      p = &pred_dir->config.bimod.table[BIMOD_HASH(pred_dir, baddr)];
      break;
    case BPredTaken:
    case BPredNotTaken:
      break;
	case BPredAhead:
	  /*(AHEAD) add stuff here as needed*/
		panic("ahead prediction not yet implemented, bpred_dir_lookup");
	  break;
    default:
      panic("bogus branch direction predictor class");
    }

  return (char *)p;
}

/* (Ahead) Subroutine to help XOR an address and register and lookup
   the result in a table */
md_addr_t
tprt_lookup(struct bpred_t *pred, md_addr_t indir_br_addr)
{
	if (!indir_br_addr)
		panic("No address given");

	md_addr_t lookup_addr = indir_br_addr % pred->tprt.size;

	struct tprt_ent_t *entry = pred->tprt.tprt_data + lookup_addr;

	return entry->target;
}

/* (Ahead) Subroutine to update a tprt entry given a new target */
void
tprt_write(struct bpred_t *pred, md_addr_t indir_br_addr, md_addr_t new_target)
{
	if (!indir_br_addr)
		panic("No address given");

	md_addr_t lookup_addr = indir_br_addr % pred->tprt.size;

	struct tprt_ent_t *entry = pred->tprt.tprt_data + lookup_addr;

	entry->target = new_target;

}

/* (Ahead) Subroutine to help XOR an address and register and lookup
   the result in a table */
md_addr_t
tpht_lookup(struct bpred_t *pred, md_addr_t indir_br_addr, md_addr_t target)
{
	if (!indir_br_addr)
		panic("No branch address given");
/*
	if (!target)
		panic("No target given");
*/

	md_addr_t lookup_addr = (target ^ indir_br_addr) % pred->tpht.size;

	struct tpht_ent_t *entry = pred->tpht.tpht_data + lookup_addr;

	return entry->next_targ_number;
}

/* (Ahead) update a given TPHT entry with a new target value */
void
tpht_write(struct bpred_t *pred, md_addr_t indir_br_addr, md_addr_t target, md_addr_t new_targ_number)
{
	if (!indir_br_addr)
		panic("No branch address given");

	md_addr_t lookup_addr = (target ^ indir_br_addr) % pred->tpht.size;

	struct tpht_ent_t *entry = pred->tpht.tpht_data + lookup_addr;

	entry->next_targ_number = new_targ_number;
}

/* (Ahead) Search through the associativity tables */
struct sbpb_ent_t*
sbpb_search(struct bpred_t *pred, md_addr_t indir_br_addr)
{
	if (!indir_br_addr)
		panic("No address given");

	unsigned int index = 0;
	while (index < pred->sbpb.assoc && pred->sbpb.sbpb_data[index].addr != indir_br_addr)
	{
		index++;
	}

	// We're out of bounds and didn't find a match
	if (index >= pred->sbpb.assoc)
		return NULL;

	// if not already the most recently used, update the PLRU info

	//fixed bug in their code because this is managing SBPB, not DBPB, so we don't need to worry about block addresses
	//code was if (pred->sbpb.sbpb_data[index].plru < pred->dbpb.assoc - 1)
	if (pred->sbpb.sbpb_data[index].plru < pred->sbpb.assoc - 1)	{
		unsigned int j;
		for (j=0; j<pred->sbpb.assoc; j++)
		{
			if (pred->sbpb.sbpb_data[j].plru == pred->sbpb.sbpb_data[index].plru + 1)
				pred->sbpb.sbpb_data[j].plru--;
		}
		pred->sbpb.sbpb_data[index].plru++;
	}

	return pred->sbpb.sbpb_data + index;
}

/* (Ahead) Return the address of the reference designated by next target */
struct targ_count_pair*
sbpb_lookup(struct bpred_t *pred, struct sbpb_ent_t *table, md_addr_t next_target)
{
	if (!table)
		panic("SBPB table invalid");
/*
	if (!next_target)
		panic("No target address given");
*/

  md_addr_t index = next_target % pred->sbpb.sets;
	unsigned int i, old_mru = table->target_pairs[index].pmru;

	if (old_mru == pred->sbpb.sets - 1)
	{
		for (i=0; i<pred->sbpb.sets; i++)
		{
			if (table->target_pairs[i].pmru == old_mru + 1)
				table->target_pairs[i].pmru--;
		}

		table->target_pairs[index].pmru++;
	}

	return table->target_pairs + index;
}

/* (Ahead) Write/Overwrite a new value in table's targ_pair list */
void
sbpb_write_target(struct bpred_t *pred, struct sbpb_ent_t *table, md_addr_t next_target, md_addr_t new_address)
{
	if (!table)
		panic("SBPB table invalid");
/*
	if (!next_target)
		panic("No target address given");
*/

  md_addr_t index = next_target % pred->sbpb.sets;
	unsigned int i, old_mru = table->target_pairs[index].pmru;

	for (i=0; i<pred->sbpb.sets; i++)
	{
		if (table->target_pairs[i].pmru < old_mru)
			table->target_pairs[i].pmru++;
	}

	table->target_pairs[index].pmru = 0;
	table->target_pairs[index].address = new_address;
}

/* (Ahead) Return whether or not a target address is in the given sbpb entry */
struct targ_count_pair*
search_sbpb_pairs(struct bpred_t *pred, struct sbpb_ent_t *table, md_addr_t search_target)
{
	if (!table)
		panic("SBPB table invalid");
/*
	if (!search_target)
		panic("No target address given");
*/
	int i;
	for (i = 0; i < pred->sbpb.sets; i++){
		if (table->target_pairs[i].address == search_target)
			return table->target_pairs + i;
	}
	return NULL;
}

/* (Ahead) Search the DBPB associativity tables to find a branch that matches */
struct dbpb_ent_t*
dbpb_lookup(struct bpred_t *pred, md_addr_t indir_br_addr)
{
	// get the address of the block of associated entries
	md_addr_t block_addr = ((pred->gbhsr ^ indir_br_addr) % pred->dbpb.sets) * pred->dbpb.assoc;

	// look for matching entry
	unsigned int j = 0;
	while (j < pred->dbpb.assoc && pred->dbpb.dbpb_data[block_addr + j].addr != indir_br_addr)
	{
		j++;
	}

	// We're out of bounds and didn't find a match
	if (j >= pred->dbpb.assoc)
		return NULL;

	unsigned int index = block_addr + j;

	// if not already the most recently used, update the PLRU info
	if (pred->dbpb.dbpb_data[index].plru < pred->dbpb.assoc - 1)
	{
		for (j=0; j<pred->dbpb.assoc; j++)
		{
			if (pred->dbpb.dbpb_data[block_addr + j].plru == pred->dbpb.dbpb_data[index].plru + 1)
				pred->dbpb.dbpb_data[block_addr + j].plru--;
		}
		pred->dbpb.dbpb_data[index].plru++;
	}

	return pred->dbpb.dbpb_data + index;
}

/* (Ahead) Write/Overwrite an entry in the DBPB associativity table */
void
dbpb_write(struct bpred_t *pred, md_addr_t indir_br_addr, md_addr_t new_target)
{
	//find appropriate dbpb index where we might write a result
	md_addr_t block_addr = ((pred->gbhsr ^ indir_br_addr) % pred->dbpb.sets) * pred->dbpb.assoc;

	unsigned int j, index = block_addr;
	for (j=0; j<pred->dbpb.assoc; j++)
	{
		if (pred->dbpb.dbpb_data[block_addr + j].plru == 0)
			index = block_addr + j;
		else
			pred->dbpb.dbpb_data[block_addr + j].plru--;
	}

	pred->dbpb.dbpb_data[index].addr = indir_br_addr;
	pred->dbpb.dbpb_data[index].target = new_target;
	pred->dbpb.dbpb_data[index].branch_update_count = 1;   /* add this */
	pred->dbpb.dbpb_data[index].plru = pred->dbpb.assoc-1;
}

/* (Ahead) Migrate branch value from dbpb to sbpb */
void
dbpb_migrate(struct bpred_t *pred, md_addr_t indir_br_addr, md_addr_t target, md_addr_t next_target)
{
	unsigned int i = next_target % pred->sbpb.sets;
	struct sbpb_ent_t *blk;

	unsigned int j;
	for (j=0; j<pred->sbpb.assoc; j++)
	{
		if (pred->sbpb.sbpb_data[j].plru == 0)
			blk = pred->sbpb.sbpb_data + j;
		else
			pred->sbpb.sbpb_data[j].plru--;
	}

	// blk is now the least recently used entry
	blk->addr = indir_br_addr;
	blk->pred_flag = 1;
	blk->branch_update_count = 1;
	blk->plru = pred->sbpb.assoc - 1;

	// take care of the target pair entries
	for (j=0; j<i; j++)
	{
		blk->target_pairs[j].pmru = j;
		blk->target_pairs[j].address = 0;
	}

	blk->target_pairs[i].pmru = pred->sbpb.sets-1;
	blk->target_pairs[i].address = target;

	for (j=i+1; j<pred->sbpb.sets; j++)
	{
		blk->target_pairs[j].pmru = j-1;
		blk->target_pairs[j].address = 0;
	}
}

/* (Ahead) Maximum Likelihood function as we can best tell from the paper.
   Chooses from the list of options, the option that is both most recently
	 used and frequently used, using an aging scheme. */
md_addr_t
maximum_likelihood(struct bpred_t *pred, struct sbpb_ent_t *entry)
{
	struct targ_count_pair* candidate = entry->target_pairs;

	unsigned int i;
	for (i=1; i<pred->sbpb.sets; i++)
	{
		if (entry->target_pairs[i].address)
		{
			if (entry->target_pairs[i].pmru > candidate->pmru || candidate->address == 0)
			{
				candidate = entry->target_pairs + i;
			}
		}
	}

	return candidate->address;
}

/* (Adaptive-Ahead) confidence-table index for this branch */
static unsigned int
ahead_conf_index(struct bpred_t *pred, md_addr_t baddr)
{
  return (((baddr >> MD_BR_SHIFT) ^ (baddr >> 4))
          & (pred->ahead_conf_size - 1));
}

/* (Adaptive-Ahead) get persistent adaptive confidence value */
static unsigned int
ahead_get_conf(struct bpred_t *pred, md_addr_t baddr)
{
  return (unsigned int)pred->ahead_conf_table[ahead_conf_index(pred, baddr)];
}

/* (Adaptive-Ahead) map confidence value to low/med/high bucket */
static unsigned int
ahead_conf_bucket(unsigned int conf)
{
  if (conf <= 2)
    return AHEAD_CONF_LOW;
  else if (conf <= 5)
    return AHEAD_CONF_MED;
  else
    return AHEAD_CONF_HIGH;
}

/* (Adaptive-Ahead) update persistent confidence after branch resolves */
static void
ahead_update_conf(struct bpred_t *pred, md_addr_t baddr,
                  int correct, unsigned int window_used)
{
  unsigned int idx = ahead_conf_index(pred, baddr);
  unsigned char conf = pred->ahead_conf_table[idx];

  if (correct)
    {
      if (conf < AHEAD_CONF_MAX)
        conf += 1;
    }
  else
    {
      unsigned int penalty;

      if (window_used == AHEAD_WIN_HIGH)
        penalty = 3;
      else if (window_used == AHEAD_WIN_MED)
        penalty = 2;
      else
        penalty = 1;

      if (conf > penalty)
        conf -= penalty;
      else
        conf = 0;
    }

  pred->ahead_conf_table[idx] = conf;
}

// (Adaptive-Ahead) Subroutine to get the window size for a given confidence bucket
static unsigned int
ahead_window_from_bucket(unsigned int bucket)
{
  switch (bucket) {
    case AHEAD_CONF_LOW:  return AHEAD_WIN_LOW;
    case AHEAD_CONF_MED:  return AHEAD_WIN_MED;
    case AHEAD_CONF_HIGH: return AHEAD_WIN_HIGH;
    default:              return AHEAD_WIN_MED;
  }
}


/* (Adaptive-Ahead) return raw AHEAD target prediction without touching adaptive stats */
static md_addr_t
ahead_predict_target_raw(struct bpred_t *pred, md_addr_t baddr)
{
  struct sbpb_ent_t *sbpb_entry;
  struct dbpb_ent_t *dbpb_entry;

  if (!baddr)
    return 0;

  /* first try SBPB */
  sbpb_entry = sbpb_search(pred, baddr);
  if (sbpb_entry)
    {
      if (sbpb_entry->pred_flag)
        {
          md_addr_t target_path_reg = tprt_lookup(pred, baddr);
          md_addr_t next_targ_number = tpht_lookup(pred, baddr, target_path_reg);
          struct targ_count_pair *prediction =
            sbpb_lookup(pred, sbpb_entry, next_targ_number);

          return prediction ? prediction->address : 0;
        }
      else
        {
          return maximum_likelihood(pred, sbpb_entry);
        }
    }

  /* then DBPB */
  dbpb_entry = dbpb_lookup(pred, baddr);
  if (dbpb_entry)
    return dbpb_entry->target;

  return 0;
}

/* (Adaptive-Ahead) fully-associative probe of the small front-end table */
static struct bpred_btb_ent_t *
ahead_pred_table_probe(struct bpred_t *pred, md_addr_t baddr)
{
  int i;

  for (i = 0; i < pred->pred_table.assoc * pred->pred_table.sets; i++)
    {
      if (pred->pred_table.btb_data[i].addr == baddr)
        return &pred->pred_table.btb_data[i];
    }

  return NULL;
}

/* (Adaptive-Ahead) install/update one entry in the small front-end table */
static void
ahead_pred_table_install(struct bpred_t *pred, md_addr_t baddr, md_addr_t target)
{
  struct bpred_btb_ent_t *entry = NULL;
  int i;

  if (!baddr || !target)
    return;

  /* overwrite existing entry if present */
  entry = ahead_pred_table_probe(pred, baddr);
  if (entry)
    {
      entry->target = target;
      return;
    }

  /* otherwise choose an empty slot first */
  for (i = 0; i < pred->pred_table.assoc * pred->pred_table.sets; i++)
    {
      if (pred->pred_table.btb_data[i].addr == 0)
        {
          entry = &pred->pred_table.btb_data[i];
          break;
        }
    }

  /* if no empty slot, evict slot 0 for now */
  if (!entry)
    entry = &pred->pred_table.btb_data[0];

  entry->addr = baddr;
  entry->target = target;
}

/* (Adaptive-Ahead) fill the small table up to the chosen adaptive window */
static void
ahead_prefetch_window(struct bpred_t *pred, md_addr_t first_baddr, unsigned int window)
{
  md_addr_t cur_baddr = first_baddr;
  unsigned int step;

  for (step = 0; step < window; step++)
    {
      md_addr_t next_target;

      if (!cur_baddr)
        break;

      next_target = ahead_predict_target_raw(pred, cur_baddr);
      if (!next_target)
        break;

      ahead_pred_table_install(pred, cur_baddr, next_target);

      /* stop trivial self-loops */
      if (next_target == cur_baddr)
        break;

      cur_baddr = next_target;
    }
}
/* probe a predictor for a next fetch address, the predictor is probed
   with branch address BADDR, the branch target is BTARGET (used for
   static predictors), and OP is the instruction opcode (used to simulate
   predecode bits; a pointer to the predictor state entry (or null for jumps)
   is returned in *DIR_UPDATE_PTR (used for updating predictor state),
   and the non-speculative top-of-stack is returned in stack_recover_idx
   (used for recovering ret-addr stack after mis-predict).  */
md_addr_t				/* predicted branch target addr */
bpred_lookup(struct bpred_t *pred,	/* branch predictor instance */
	     md_addr_t baddr,		/* branch address */
	     md_addr_t btarget,		/* branch target if taken */
	     enum md_opcode op,		/* opcode of instruction */
	     int is_call,		/* non-zero if inst is fn call */
	     int is_return,		/* non-zero if inst is fn return */
	     struct bpred_update_t *dir_update_ptr, /* pred state pointer */
	     int *stack_recover_idx)	/* Non-speculative top-of-stack;
					 * used on mispredict recovery */
{
  struct bpred_btb_ent_t *pbtb = NULL;
  int index, i;

  if (!dir_update_ptr)
    panic("no bpred update record");

  /* if this is not a branch, return not-taken */
  if (!(MD_OP_FLAGS(op) & F_CTRL))
    return 0;

  pred->lookups++;

  dir_update_ptr->dir.ras = FALSE;
  dir_update_ptr->pdir1 = NULL;
  dir_update_ptr->pdir2 = NULL;
  dir_update_ptr->pmeta = NULL;
  
  //Adaptive-Ahead) initialize the fields for adaptive-ahead prediction
  dir_update_ptr->ahead_window_used = 0;
  dir_update_ptr->ahead_conf_used = 0;
  /* Except for jumps, get a pointer to direction-prediction bits */

	md_addr_t calculated_target = 0;
  switch (pred->class) {
		//(Adaptive-Ahead) Add new case for Adaptive-AHEAD predictor
		case BPredAhead:
		{
			struct bpred_btb_ent_t *front_ent;
			unsigned int conf_val = ahead_get_conf(pred, baddr);
			unsigned int conf_bucket = ahead_conf_bucket(conf_val);
			unsigned int chosen_window = ahead_window_from_bucket(conf_bucket);

			dir_update_ptr->pdir1 = bpred_dir_lookup(pred->dirpred.twolev, baddr);
			dir_update_ptr->ahead_conf_used = conf_bucket;
			dir_update_ptr->ahead_window_used = chosen_window;

			pred->ahead_last_conf = conf_bucket;
			pred->ahead_last_window = chosen_window;
			pred->ahead_window_sum += chosen_window;
			pred->ahead_window_samples++;

			switch (conf_bucket) {
			case AHEAD_CONF_LOW:  pred->ahead_conf_low++; break;
			case AHEAD_CONF_MED:  pred->ahead_conf_med++; break;
			case AHEAD_CONF_HIGH: pred->ahead_conf_high++; break;
			}

			switch (chosen_window) {
			case 2: pred->ahead_win2_uses++; break;
			case 4: pred->ahead_win4_uses++; break;
			case 8: pred->ahead_win8_uses++; break;
			}

			/* 1) fast front-end table hit */
			front_ent = ahead_pred_table_probe(pred, baddr);
			if (front_ent)
			{
				calculated_target = front_ent->target;
			}
			else
			{
				/* 2) fall back to full AHEAD predictor */
				calculated_target = ahead_predict_target_raw(pred, baddr);

				/* 3) cache this branch in the front-end table */
				if (calculated_target)
				ahead_pred_table_install(pred, baddr, calculated_target);
			}

			/* 4) adaptively precompute further ahead */
			if (calculated_target && chosen_window > 1)
			ahead_prefetch_window(pred, calculated_target, chosen_window - 1);
		}
		break;

    case BPredComb:
      if ((MD_OP_FLAGS(op) & (F_CTRL|F_UNCOND)) != (F_CTRL|F_UNCOND))
	{
	  char *bimod, *twolev, *meta;
	  bimod = bpred_dir_lookup (pred->dirpred.bimod, baddr);
	  twolev = bpred_dir_lookup (pred->dirpred.twolev, baddr);
	  meta = bpred_dir_lookup (pred->dirpred.meta, baddr);
	  dir_update_ptr->pmeta = meta;
	  dir_update_ptr->dir.meta  = (*meta >= 2);
	  dir_update_ptr->dir.bimod = (*bimod >= 2);
	  dir_update_ptr->dir.twolev  = (*twolev >= 2);
	  if (*meta >= 2)
	    {
	      dir_update_ptr->pdir1 = twolev;
	      dir_update_ptr->pdir2 = bimod;
	    }
	  else
	    {
	      dir_update_ptr->pdir1 = bimod;
	      dir_update_ptr->pdir2 = twolev;
	    }
	}
      break;
    case BPred2Level:
      if ((MD_OP_FLAGS(op) & (F_CTRL|F_UNCOND)) != (F_CTRL|F_UNCOND))
	{
	  dir_update_ptr->pdir1 =
	    bpred_dir_lookup (pred->dirpred.twolev, baddr);
	}
      break;
    case BPred2bit:
      if ((MD_OP_FLAGS(op) & (F_CTRL|F_UNCOND)) != (F_CTRL|F_UNCOND))
	{
	  dir_update_ptr->pdir1 =
	    bpred_dir_lookup (pred->dirpred.bimod, baddr);
	}
      break;
    case BPredTaken:
      return btarget;
    case BPredNotTaken:
      if ((MD_OP_FLAGS(op) & (F_CTRL|F_UNCOND)) != (F_CTRL|F_UNCOND))
	{
	  return baddr + sizeof(md_inst_t);
	}
      else
	{
	  return btarget;
	}
    default:
      panic("bogus predictor class");
  }

  /*
   * We have a stateful predictor, and have gotten a pointer into the
   * direction predictor (except for jumps, for which the ptr is null)
   */

  /* record pre-pop TOS; if this branch is executed speculatively
   * and is squashed, we'll restore the TOS and hope the data
   * wasn't corrupted in the meantime. */
  if (pred->retstack.size)
    *stack_recover_idx = pred->retstack.tos;
  else
    *stack_recover_idx = 0;

  /* if this is a return, pop return-address stack */
  if (is_return && pred->retstack.size)
    {
      md_addr_t target = pred->retstack.stack[pred->retstack.tos].target;
      pred->retstack.tos = (pred->retstack.tos + pred->retstack.size - 1)
	                   % pred->retstack.size;
      pred->retstack_pops++;
      dir_update_ptr->dir.ras = TRUE; /* using RAS here */
      return target;
    }

#ifndef RAS_BUG_COMPATIBLE
  /* if function call, push return-address onto return-address stack */
  if (is_call && pred->retstack.size)
    {
      pred->retstack.tos = (pred->retstack.tos + 1)% pred->retstack.size;
      pred->retstack.stack[pred->retstack.tos].target =
	baddr + sizeof(md_inst_t);
      pred->retstack_pushes++;
    }
#endif /* !RAS_BUG_COMPATIBLE */

  /* (AHEAD) We're gonna need to look at changing basically all of this below here */

  /* not a return. Get a pointer into the BTB */
  index = (baddr >> MD_BR_SHIFT) & (pred->btb.sets - 1);

  if (pred->btb.assoc > 1)
    {
      index *= pred->btb.assoc;

      /* Now we know the set; look for a PC match */
      for (i = index; i < (index+pred->btb.assoc) ; i++)
	if (pred->btb.btb_data[i].addr == baddr)
	  {
	    /* match */
	    pbtb = &pred->btb.btb_data[i];
	    break;
	  }
    }
  else
    {
      pbtb = &pred->btb.btb_data[index];
      if (pbtb->addr != baddr)
	pbtb = NULL;
    }


	if (pred->class == BPredAhead)
	{
		return calculated_target;
	}
  /*
   * We now also have a pointer into the BTB for a hit, or NULL otherwise
   */

  /* if this is a jump, ignore predicted direction; we know it's taken. */
  if ((MD_OP_FLAGS(op) & (F_CTRL|F_UNCOND)) == (F_CTRL|F_UNCOND))
    {
      return (pbtb ? pbtb->target : 1);
    }

  /* otherwise we have a conditional branch */
  if (pbtb == NULL)
    {
      /* BTB miss -- just return a predicted direction */
      return ((*(dir_update_ptr->pdir1) >= 2)
	      ? /* taken */ 1
	      : /* not taken */ 0);
    }
  else
    {
      /* BTB hit, so return target if it's a predicted-taken branch */
      return ((*(dir_update_ptr->pdir1) >= 2)
	      ? /* taken */ pbtb->target
	      : /* not taken */ 0);
    }
}

/* Speculative execution can corrupt the ret-addr stack.  So for each
 * lookup we return the top-of-stack (TOS) at that point; a mispredicted
 * branch, as part of its recovery, restores the TOS using this value --
 * hopefully this uncorrupts the stack. */
void
bpred_recover(struct bpred_t *pred,	/* branch predictor instance */
	      md_addr_t baddr,		/* branch address */
	      int stack_recover_idx)	/* Non-speculative top-of-stack;
					 * used on mispredict recovery */
{
  if (pred == NULL)
    return;

  pred->retstack.tos = stack_recover_idx;
}

/*(AHEAD) Add functionality to bpred_update to handle ahead branch prediction!, BPredAhead*/

/* update the branch predictor, only useful for stateful predictors; updates
   entry for instruction type OP at address BADDR.  BTB only gets updated
   for branches which are taken.  Inst was determined to jump to
   address BTARGET and was taken if TAKEN is non-zero.  Predictor
   statistics are updated with result of prediction, indicated by CORRECT and
   PRED_TAKEN, predictor state to be updated is indicated by *DIR_UPDATE_PTR
   (may be NULL for jumps, which shouldn't modify state bits).  Note if
   bpred_update is done speculatively, branch-prediction may get polluted. */
void
bpred_update(struct bpred_t *pred,	/* branch predictor instance */
	     md_addr_t baddr,		/* branch address */
	     md_addr_t btarget,		/* resolved branch target */
	     int taken,			/* non-zero if branch was taken */
	     int pred_taken,		/* non-zero if branch was pred taken */
	     int correct,		/* was earlier addr prediction ok? */
	     enum md_opcode op,		/* opcode of instruction */
	     struct bpred_update_t *dir_update_ptr)/* pred state pointer */
{
  struct bpred_btb_ent_t *pbtb = NULL;
  struct bpred_btb_ent_t *lruhead = NULL, *lruitem = NULL;
  int index, i;

  /* don't change bpred state for non-branch instructions or if this
   * is a stateless predictor*/
  if (!(MD_OP_FLAGS(op) & F_CTRL))
    return;

  /*(Adaptive-AHEAD) Put some if in here for ahead branch prediction, and have everything else work on its own (is this needed?)*/

		if (pred->class == BPredAhead)
	{
		// get target path history from TPRT;
		md_addr_t target_path_reg = tprt_lookup(pred, baddr);

		// lookup next target number from TPHT;
		md_addr_t next_targ_number = tpht_lookup(pred, baddr, target_path_reg);

		// if the branch is in SBPB then
		struct sbpb_ent_t *sbpb_entry = sbpb_search(pred, baddr);

		if (sbpb_entry)
		{
			// find target pair in SBPB;
			struct targ_count_pair *targ_pair = search_sbpb_pairs(pred, sbpb_entry, btarget);

			// if the target is not in SBPB then
			if (!targ_pair)
			{
				// add the target to SBPB;
				sbpb_write_target(pred, sbpb_entry, next_targ_number, btarget);
			}
			// update TPHT with target;
			tpht_write(pred, baddr, target_path_reg, btarget);
			// update TPRT with target;
			tprt_write(pred, baddr, btarget);

			sbpb_entry->branch_update_count ++;
			// if update the branch too many times then
			if (sbpb_entry->branch_update_count > BHTP_TOO_MANY)
			{
				// set target path prediction flag disable;
				sbpb_entry->pred_flag = 0;
			}
		}
		else
		{
			// if the branch is in DBPB then
			struct dbpb_ent_t *dbpb_entry = dbpb_lookup(pred, baddr);
			if (dbpb_entry)
			{
				// update DBPB with target;
				if (dbpb_entry->target != btarget)
				{
					dbpb_entry->target = btarget;
					dbpb_entry->branch_update_count++;
				}
				// if update the branch too many times then
				if (dbpb_entry->branch_update_count > BHTP_TOO_MANY)
				{
					// move the branch and its target to SBPB;
					dbpb_migrate(pred, baddr, btarget, next_targ_number);
					// update TPHT and TPRT with target;
					tpht_write(pred, baddr, target_path_reg, btarget);
					tprt_write(pred, baddr, btarget);
				}
			}
			else
			{
				// add the branch and its target to DBPB;
				dbpb_write(pred, baddr, btarget);
			}
		}

		/* refresh the small front-end table with resolved target */
		if (taken && btarget)
		{
			ahead_pred_table_install(pred, baddr, btarget);

			/* on a miss, rebuild the shadow window from the correct path */
			if (!correct && dir_update_ptr && dir_update_ptr->ahead_window_used > 1)
			{
				ahead_prefetch_window(pred, btarget,
				                      dir_update_ptr->ahead_window_used - 1);
			}
		}
		ahead_update_conf(pred, baddr, correct,
		                  dir_update_ptr ? dir_update_ptr->ahead_window_used : AHEAD_WIN_MED);
	}

	// Update the Global Branch History
	if (pred->dirpred.twolev)
	{
	unsigned int hist_mask =
		(1U << pred->dirpred.twolev->config.two.shift_width) - 1;

	pred->gbhsr = ((pred->gbhsr << 1) | (!!taken)) & hist_mask;
	}

  /* Have a branch here */

  if (correct)
    pred->addr_hits++;

  if (!!pred_taken == !!taken)
    pred->dir_hits++;
  else
    pred->misses++;

	// (Adaptive-Ahead) Update the stats for ahead predictor
  	if (pred->class == BPredAhead)
	{
		switch (dir_update_ptr->ahead_window_used)
		{
			case 2:
				if (correct)
					pred->ahead_win2_hits++;
				else
					pred->ahead_win2_misses++;
				break;

			case 4:
				if (correct)
					pred->ahead_win4_hits++;
				else
					pred->ahead_win4_misses++;
				break;

			case 8:
				if (correct)
					pred->ahead_win8_hits++;
				else
					pred->ahead_win8_misses++;
				break;

			default:
				break;
		}
	}

  if (dir_update_ptr->dir.ras)
    {
      pred->used_ras++;
      if (correct)
	pred->ras_hits++;
    }
  else if ((MD_OP_FLAGS(op) & (F_CTRL|F_COND)) == (F_CTRL|F_COND))
    {
      if (dir_update_ptr->dir.meta)
	pred->used_2lev++;
      else
	pred->used_bimod++;
    }

  /* keep stats about JR's; also, but don't change any bpred state for JR's
   * which are returns unless there's no retstack */
  if (MD_IS_INDIR(op))
    {
      pred->jr_seen++;
      if (correct)
	pred->jr_hits++;

      if (!dir_update_ptr->dir.ras)
	{
	  pred->jr_non_ras_seen++;
	  if (correct)
	    pred->jr_non_ras_hits++;
	}
      else
	{
	  /* return that used the ret-addr stack; no further work to do */
	  return;
	}
    }

  /* Can exit now if this is a stateless predictor */
  if (pred->class == BPredNotTaken || pred->class == BPredTaken)
    return;

  /*
   * Now we know the branch didn't use the ret-addr stack, and that this
   * is a stateful predictor
   */

#ifdef RAS_BUG_COMPATIBLE
  /* if function call, push return-address onto return-address stack */
  if (MD_IS_CALL(op) && pred->retstack.size)
    {
      pred->retstack.tos = (pred->retstack.tos + 1)% pred->retstack.size;
      pred->retstack.stack[pred->retstack.tos].target =
	baddr + sizeof(md_inst_t);
      pred->retstack_pushes++;
    }
#endif /* RAS_BUG_COMPATIBLE */

  /* update L1 table if appropriate */
  /* L1 table is updated unconditionally for combining predictor too */
  if ((MD_OP_FLAGS(op) & (F_CTRL|F_UNCOND)) != (F_CTRL|F_UNCOND) &&
    (pred->class == BPred2Level || pred->class == BPredComb || pred->class == BPredAhead))
    {
      int l1index, shift_reg;

      /* also update appropriate L1 history register */
      l1index =
	(baddr >> MD_BR_SHIFT) & (pred->dirpred.twolev->config.two.l1size - 1);
      shift_reg =
	(pred->dirpred.twolev->config.two.shiftregs[l1index] << 1) | (!!taken);
      pred->dirpred.twolev->config.two.shiftregs[l1index] =
	shift_reg & ((1 << pred->dirpred.twolev->config.two.shift_width) - 1);
    }

  /* find BTB entry if it's a taken branch (don't allocate for non-taken) */
  if (taken)
    {
      index = (baddr >> MD_BR_SHIFT) & (pred->btb.sets - 1);

      if (pred->btb.assoc > 1)
	{
	  index *= pred->btb.assoc;

	  /* Now we know the set; look for a PC match; also identify
	   * MRU and LRU items */
	  for (i = index; i < (index+pred->btb.assoc) ; i++)
	    {
	      if (pred->btb.btb_data[i].addr == baddr)
		{
		  /* match */
		  assert(!pbtb);
		  pbtb = &pred->btb.btb_data[i];
		}

	      dassert(pred->btb.btb_data[i].prev
		      != pred->btb.btb_data[i].next);
	      if (pred->btb.btb_data[i].prev == NULL)
		{
		  /* this is the head of the lru list, ie current MRU item */
		  dassert(lruhead == NULL);
		  lruhead = &pred->btb.btb_data[i];
		}
	      if (pred->btb.btb_data[i].next == NULL)
		{
		  /* this is the tail of the lru list, ie the LRU item */
		  dassert(lruitem == NULL);
		  lruitem = &pred->btb.btb_data[i];
		}
	    }
	  dassert(lruhead && lruitem);

	  if (!pbtb)
	    /* missed in BTB; choose the LRU item in this set as the victim */
	    pbtb = lruitem;
	  /* else hit, and pbtb points to matching BTB entry */

	  /* Update LRU state: selected item, whether selected because it
	   * matched or because it was LRU and selected as a victim, becomes
	   * MRU */
	  if (pbtb != lruhead)
	    {
	      /* this splices out the matched entry... */
	      if (pbtb->prev)
		pbtb->prev->next = pbtb->next;
	      if (pbtb->next)
		pbtb->next->prev = pbtb->prev;
	      /* ...and this puts the matched entry at the head of the list */
	      pbtb->next = lruhead;
	      pbtb->prev = NULL;
	      lruhead->prev = pbtb;
	      dassert(pbtb->prev || pbtb->next);
	      dassert(pbtb->prev != pbtb->next);
	    }
	  /* else pbtb is already MRU item; do nothing */
	}
      else
	pbtb = &pred->btb.btb_data[index];
    }

  /*
   * Now 'p' is a possibly null pointer into the direction prediction table,
   * and 'pbtb' is a possibly null pointer into the BTB (either to a
   * matched-on entry or a victim which was LRU in its set)
   */

  /* update state (but not for jumps) */
  if (dir_update_ptr->pdir1)
    {
      if (taken)
	{
	  if (*dir_update_ptr->pdir1 < 3)
	    ++*dir_update_ptr->pdir1;
	}
      else
	{ /* not taken */
	  if (*dir_update_ptr->pdir1 > 0)
	    --*dir_update_ptr->pdir1;
	}
    }

  /* combining predictor also updates second predictor and meta predictor */
  /* second direction predictor */
  if (dir_update_ptr->pdir2)
    {
      if (taken)
	{
	  if (*dir_update_ptr->pdir2 < 3)
	    ++*dir_update_ptr->pdir2;
	}
      else
	{ /* not taken */
	  if (*dir_update_ptr->pdir2 > 0)
	    --*dir_update_ptr->pdir2;
	}
    }

  /* meta predictor */
  if (dir_update_ptr->pmeta)
    {
      if (dir_update_ptr->dir.bimod != dir_update_ptr->dir.twolev)
	{
	  /* we only update meta predictor if directions were different */
	  if (dir_update_ptr->dir.twolev == (unsigned int)taken)
	    {
	      /* 2-level predictor was correct */
	      if (*dir_update_ptr->pmeta < 3)
		++*dir_update_ptr->pmeta;
	    }
	  else
	    {
	      /* bimodal predictor was correct */
	      if (*dir_update_ptr->pmeta > 0)
		--*dir_update_ptr->pmeta;
	    }
	}
    }

  /* update BTB (but only for taken branches) */
  if (pbtb)
    {
      /* update current information */
      dassert(taken);

      if (pbtb->addr == baddr)
	{
	  if (!correct)
	    pbtb->target = btarget;
	}
      else
	{
	  /* enter a new branch in the table */
	  pbtb->addr = baddr;
	  pbtb->op = op;
	  pbtb->target = btarget;
	}
    }
}
