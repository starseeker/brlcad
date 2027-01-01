/*                      B O O L _ F I N A L . I N C
 * BRL-CAD
 *
 * Copyright (c) 2000-2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 *
 * This library is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with this file; see the file named COPYING for more
 * information.
 */
/** @file librt/bool_final.inc
 * Shared implementation for ordinary and measured rays.  Intentionally
 * included twice by bool.c so no observer test enters the ordinary path.
 */

_BU_ATTR_FLATTEN int
#ifdef RT_PROFILE_RAY
rt_profile_boolfinal(struct partition *InputHdp, struct partition *FinalHdp, fastf_t startdist, fastf_t enddist, struct bu_ptbl *regiontable, struct application *ap, const struct bu_bitv *solidbits, struct rt_shot_profile *profile)
#else
rt_boolfinal(struct partition *InputHdp, struct partition *FinalHdp, fastf_t startdist, fastf_t enddist, struct bu_ptbl *regiontable, struct application *ap, const struct bu_bitv *solidbits)
#endif
{
    struct region *lastregion = (struct region *)NULL;
    register struct partition *pp;
    register int claiming_regions;
    int hits_avail = 0;
    int hits_needed;
    int ret = 0;
    int indefinite_outpt = 0;
    const char *reason = NULL;
    fastf_t diff;
    uint64_t solid_filter = 0;

#define HITS_TODO (hits_needed - hits_avail)

    RT_CK_PT_HD(InputHdp);
    RT_CK_PT_HD(FinalHdp);
    BU_CK_PTBL(regiontable);
    RT_CK_RTI(ap->a_rt_i);
    BU_CK_BITV(solidbits);

    if (RT_G_DEBUG&RT_DEBUG_PARTITION) {
	bu_log("\nrt_boolfinal(%g, %g) x%d y%d lvl%d START\n",
	       startdist, enddist,
	       ap->a_x, ap->a_y, ap->a_level);
    }

    if (!ap->a_multioverlap)
	ap->a_multioverlap = rt_default_multioverlap;

    if (!ap->a_logoverlap)
	ap->a_logoverlap = rt_default_logoverlap;

    if (enddist <= 0) {
	reason = "not done, behind start point";
	ret = 0;
	goto out;
    }

    if (ap->a_onehit < 0)
	hits_needed = -ap->a_onehit;
    else
	hits_needed = ap->a_onehit;

    if (ap->a_onehit != 0) {
	register struct partition *npp = FinalHdp->pt_forw;

	for (; npp != FinalHdp; npp = npp->pt_forw) {
	    if (npp->pt_inhit->hit_dist < 0.0)
		continue;
	    if (ap->a_onehit < 0 && npp->pt_regionp->reg_aircode != 0)
		continue;	/* skip air hits */
	    hits_avail += 2;	/* both in and out listed */
	}
	if (hits_avail >= hits_needed) {
	    reason = "a_onehit request satisfied at outset";
	    ret = 1;
	    goto out;
	}
    }

    if (ap->a_no_booleans) {
	while ((pp = InputHdp->pt_forw) != InputHdp) {
	    RT_CK_PT(pp);
	    DEQUEUE_PT(pp);
	    pp->pt_regionp = (struct region *)
		BU_PTBL_GET(&pp->pt_inseg->seg_stp->st_regions, 0);
	    RT_CK_REGION(pp->pt_regionp);
	    if (RT_G_DEBUG&RT_DEBUG_PARTITION) {
		rt_pr_partition(ap->a_rt_i, pp);
	    }
	    INSERT_PT(pp, FinalHdp);
	}
	ret = 0;
	reason = "No a_onehit processing in a_no_booleans mode";
	goto out;
    }

    pp = InputHdp->pt_forw;
    while (pp != InputHdp) {
	RT_CK_PT(pp);
	claiming_regions = 0;
	if (RT_G_DEBUG&RT_DEBUG_PARTITION) {
	    bu_log("\nrt_boolfinal(%g, %g) x%d y%d lvl%d, next input pp\n",
		   startdist, enddist,
		   ap->a_x, ap->a_y, ap->a_level);
	    rt_pr_partition(ap->a_rt_i, pp);
	}
	RT_CHECK_SEG(pp->pt_inseg);
	RT_CHECK_SEG(pp->pt_outseg);

	/* Force "very thin" partitions to have exactly zero thickness. */
	if (NEAR_EQUAL(pp->pt_inhit->hit_dist, pp->pt_outhit->hit_dist, ap->a_rt_i->rti_tol.dist)) {
	    if (RT_G_DEBUG&RT_DEBUG_PARTITION) bu_log(
		"rt_boolfinal:  Zero thickness partition, prims %s %s (%.18e, %.18e) x%d y%d lvl%d\n",
		pp->pt_inseg->seg_stp->st_name,
		pp->pt_outseg->seg_stp->st_name,
		pp->pt_inhit->hit_dist,
		pp->pt_outhit->hit_dist,
		ap->a_x, ap->a_y, ap->a_level);
	    pp->pt_outhit->hit_dist = pp->pt_inhit->hit_dist;
	}


	/* Sanity checks on sorting. */
	if (pp->pt_inhit->hit_dist > pp->pt_outhit->hit_dist) {
	    bu_log("rt_boolfinal: inverted partition %p x%d y%d lvl%d\n",
		   (void *)pp,
		   ap->a_x, ap->a_y, ap->a_level);
	    rt_pr_partitions(ap->a_rt_i, InputHdp, "With problem");
	}
	if (pp->pt_forw != InputHdp) {
	    diff = pp->pt_outhit->hit_dist - pp->pt_forw->pt_inhit->hit_dist;
	    if (!ZERO(diff)) {
		if (NEAR_ZERO(diff, ap->a_rt_i->rti_tol.dist)) {
		    if (RT_G_DEBUG&RT_DEBUG_PARTITION) bu_log("rt_boolfinal:  fusing 2 partitions %p %p\n",
							      (void *)pp, (void *)pp->pt_forw);
		    pp->pt_forw->pt_inhit->hit_dist = pp->pt_outhit->hit_dist;
		} else if (diff > 0) {
		    bu_log("rt_boolfinal:  sorting defect %e > %e! x%d y%d lvl%d, diff = %g\n",
			   pp->pt_outhit->hit_dist,
			   pp->pt_forw->pt_inhit->hit_dist,
			   ap->a_x, ap->a_y, ap->a_level, diff);
		    bu_log("sort defect is between parts %p and %p\n",
			   (void *)pp, (void *)pp->pt_forw);
		    if (!(RT_G_DEBUG & RT_DEBUG_PARTITION))
			rt_pr_partitions(ap->a_rt_i, InputHdp, "With DEFECT");
		    ret = 0;
		    reason = "ERROR, sorting defect, give up";
		    goto out;
		}
	    }
	}

	/* If partition is behind ray start point, discard it.
	 *
	 * Partition may start before current box starts, because it's
	 * still waiting for all its solids to be shot.
	 */
	if (pp->pt_outhit->hit_dist < ap->a_rt_i->rti_tol.dist) {
	    register struct partition *zap_pp;
	    if (RT_G_DEBUG&RT_DEBUG_PARTITION)
		bu_log("discarding partition %p behind ray start, out dist=%g\n",
		       (void *)pp, pp->pt_outhit->hit_dist);
	    zap_pp = pp;
	    pp = pp->pt_forw;
	    DEQUEUE_PT(zap_pp);
	    FREE_PT(zap_pp, ap->a_resource);
	    continue;
	}

	/* If partition begins beyond current box end, the state of
	 * the partition is not fully known yet, and new partitions
	 * might be added in front of this one, so stop now.
	 */
	diff = pp->pt_inhit->hit_dist - enddist;
	if (diff > ap->a_rt_i->rti_tol.dist) {
	    if (RT_G_DEBUG&RT_DEBUG_PARTITION)
		bu_log("partition begins %g beyond current box end, returning\n", diff);
	    reason = "partition begins beyond current box end";
	    ret = 0;
	    goto out;
	}

	/* If partition ends somewhere beyond the end of the current
	 * box, the condition of the outhit information is not fully
	 * known yet.  The partition might be broken or shortened by
	 * subsequent segments, not discovered until entering future
	 * boxes.
	 */
	diff = pp->pt_outhit->hit_dist - enddist;
	if (diff > ap->a_rt_i->rti_tol.dist) {
	    if (RT_G_DEBUG&RT_DEBUG_PARTITION)
		bu_log("partition ends beyond current box end\n");
	    if (ap->a_onehit != 1) {
		ret = 0;
		reason = "a_onehit != 1, trace remaining boxes";
		goto out;
	    }
	    /* pt_outhit may not be correct */
	    indefinite_outpt = 1;
	} else {
	    indefinite_outpt = 0;
	}

	/* XXX a_ray_length checking should be done here, not in
	 * rt_shootray()
	 */

	/* Start with a clean slate when evaluating this partition */
	bu_ptbl_reset(regiontable);
	solid_filter = 0;

	/* For each segment's solid that lies in this partition, add
	 * the list of regions that refer to that solid into the
	 * "regiontable" array.
	 */
	{
	    struct seg **segpp;

	    if (RT_G_DEBUG&RT_DEBUG_PARTITION)
		bu_log("Building region table:\n");
	    for (BU_PTBL_FOR(segpp, (struct seg **), &pp->pt_seglist)) {
		struct soltab *stp = (*segpp)->seg_stp;
		RT_CK_SOLTAB(stp);
		solid_filter |= BOOL_FILTER_BIT(stp->st_bit);
		bu_ptbl_cat_uniq(regiontable, &stp->st_regions);
	    }
	}

	if (RT_G_DEBUG&RT_DEBUG_PARTITION) {
	    struct region **regpp;
	    bu_log("Region table for this partition:\n");
	    for (BU_PTBL_FOR(regpp, (struct region **), regiontable)) {
		register struct region *regp;

		regp = *regpp;
		RT_CK_REGION(regp);
		bu_log("%p %s\n", (void *)regp, regp->reg_name);
	    }
	}

	if (indefinite_outpt) {
	    if (RT_G_DEBUG&RT_DEBUG_PARTITION)
		bu_log("indefinite out point, checking partition eligibility for early evaluation.\n");
	    /* More hits still needed.  HITS_TODO > 0.  If every solid
	     * in every region participating in this partition has
	     * been intersected, then it is OK to evaluate it now.
	     */
	    if (!bool_partition_eligible(regiontable, solidbits, pp)) {
		ret = 0;
		reason = "Partition not yet eligible for evaluation";
		goto out;
	    }
	    if (RT_G_DEBUG&RT_DEBUG_PARTITION)
		bu_log("Partition is eligible for evaluation.\n");
	}

	/* Evaluate the boolean trees of any regions involved */
	{
	    struct region **regpp;
	    for (BU_PTBL_FOR(regpp, (struct region **), regiontable)) {
		register struct region *regp;

		regp = *regpp;
		RT_CK_REGION(regp);
		if (RT_G_DEBUG&RT_DEBUG_PARTITION) {
		    rt_pr_tree_val(regp->reg_treetop, pp, 2, 0);
		    rt_pr_tree_val(regp->reg_treetop, pp, 1, 0);
		    rt_pr_tree_val(regp->reg_treetop, pp, 0, 0);
		    bu_log("%p=bit%d, %s: ", (void *)regp, regp->reg_bit, regp->reg_name);
		}
		if (regp->reg_all_unions) {
#ifdef RT_PROFILE_RAY
		    profile->regions[regp->reg_bit].unions++;
#endif
		    if (RT_G_DEBUG&RT_DEBUG_PARTITION)
			bu_log("BOOL_TRUE (all union)\n");
		    claiming_regions++;
		    lastregion = regp;
		    continue;
		}
#ifdef RT_PROFILE_RAY
		struct rt_work_count *work = &profile->regions[regp->reg_bit].eval;
		uint64_t start = profile->timing ? rt_profile_clock() : 0;
#endif
		int claim = bool_eval(regp->reg_treetop, pp, ap->a_resource, solid_filter);
#ifdef RT_PROFILE_RAY
		if (profile->timing) {
		    work->ns += rt_profile_clock() - start;
		    work->timed++;
		}
		work->calls++;
		work->positive += (claim != BOOL_FALSE);
#endif
		if (claim == BOOL_FALSE) {
		    if (RT_G_DEBUG&RT_DEBUG_PARTITION)
			bu_log("BOOL_FALSE\n");
		    /* Null out non-claiming region's pointer */
		    *regpp = REGION_NULL;
		    continue;
		}
		/* This region claims partition */
		if (RT_G_DEBUG&RT_DEBUG_PARTITION)
		    bu_log("BOOL_TRUE (eval)\n");
		claiming_regions++;
		lastregion = regp;
	    }
	}
	if (RT_G_DEBUG&RT_DEBUG_PARTITION)
	    bu_log("rt_boolfinal:  claiming_regions=%d (%g <-> %g)\n",
		   claiming_regions, pp->pt_inhit->hit_dist, pp->pt_outhit->hit_dist);
	if (claiming_regions == 0) {
	    if (RT_G_DEBUG&RT_DEBUG_PARTITION)
		bu_log("rt_boolfinal moving past partition %p\n", (void *)pp);
	    pp = pp->pt_forw;		/* onwards! */
	    continue;
	}

	if (claiming_regions > 1) {
	    /*
	     * There is an overlap between two or more regions, invoke
	     * multi-overlap handler.
	     */
	    if (RT_G_DEBUG&RT_DEBUG_PARTITION)
		bu_log("rt_boolfinal:  invoking a_multioverlap() pp=%p\n", (void *)pp);
	    bu_ptbl_rm(regiontable, (long *)NULL);
	    ap->a_logoverlap(ap, pp, regiontable, InputHdp);
	    ap->a_multioverlap(ap, pp, regiontable, InputHdp);

	    /* Count number of remaining regions, s/b 0 or 1 */
	    claiming_regions = 0;
	    {
		register struct region **regpp;
		for (BU_PTBL_FOR(regpp, (struct region **), regiontable)) {
		    if (*regpp != REGION_NULL) {
			claiming_regions++;
			lastregion = *regpp;
		    }
		}
	    }

	    /*
	     * If claiming_regions == 0, discard partition.
	     * If claiming_regions > 1, signal error and discard.
	     * There is nothing further we can do to fix it.
	     */
	    if (claiming_regions > 1) {
		bu_log("rt_boolfinal() a_multioverlap() failed to resolve overlap, discarding bad partition:\n");
		rt_pr_partition(ap->a_rt_i, pp);
	    }

	    if (claiming_regions != 1) {
		register struct partition *zap_pp;

		if (RT_G_DEBUG&RT_DEBUG_PARTITION)
		    bu_log("rt_boolfinal discarding overlap partition %p\n", (void *)pp);
		zap_pp = pp;
		pp = pp->pt_forw;		/* onwards! */
		DEQUEUE_PT(zap_pp);
		FREE_PT(zap_pp, ap->a_resource);
		continue;
	    }
	}

	/*
	 * claiming_regions == 1
	 *
	 * Remove this partition from the input queue, and append it
	 * to the result queue.
	 */
	{
	    register struct partition *newpp;
	    register struct partition *lastpp;
	    if (RT_G_DEBUG&RT_DEBUG_PARTITION)
		bu_log("Appending partition to result queue: %g, %g\n",
		       pp->pt_inhit->hit_dist, pp->pt_outhit->hit_dist);
	    newpp = pp;
	    pp=pp->pt_forw;				/* onwards! */
	    DEQUEUE_PT(newpp);
	    RT_CHECK_SEG(newpp->pt_inseg);		/* sanity */
	    RT_CHECK_SEG(newpp->pt_outseg);		/* sanity */
	    /* Record the "owning" region.  pt_regionp = NULL before here. */
	    newpp->pt_regionp = lastregion;

	    /* See if this new partition extends the previous last
	     * partition, "exactly" matching.
	     */
	    lastpp = FinalHdp->pt_back;
	    if (lastpp != FinalHdp &&
		lastregion == lastpp->pt_regionp &&
		NEAR_EQUAL(newpp->pt_inhit->hit_dist,
			   lastpp->pt_outhit->hit_dist,
			   ap->a_rt_i->rti_tol.dist) &&
		(ap->a_rt_i->rti_save_overlaps == 0 ||
		 bool_equal_overlap_tables(lastpp->pt_overlap_reg, newpp->pt_overlap_reg))
		) {
		/* same region, merge by extending last final partition */
		if (RT_G_DEBUG&RT_DEBUG_PARTITION)
		    bu_log("rt_boolfinal 'exact match', extending last partition, discarding %p\n", (void *)newpp);
		RT_CK_PT(lastpp);
		RT_CHECK_SEG(lastpp->pt_inseg);	/* sanity */
		RT_CHECK_SEG(lastpp->pt_outseg);/* sanity */
		if (RT_G_DEBUG&RT_DEBUG_PARTITION)
		    bu_log("rt_boolfinal collapsing %p %p\n", (void *)lastpp, (void *)newpp);
		lastpp->pt_outhit = newpp->pt_outhit;
		lastpp->pt_outflip = newpp->pt_outflip;
		lastpp->pt_outseg = newpp->pt_outseg;

		/* Don't lose the fact that the two solids of this
		 * partition contributed.
		 */
		bu_ptbl_ins_unique(&lastpp->pt_seglist, (long *)newpp->pt_inseg);
		bu_ptbl_ins_unique(&lastpp->pt_seglist, (long *)newpp->pt_outseg);

		FREE_PT(newpp, ap->a_resource);
		newpp = lastpp;
	    } else {
		APPEND_PT(newpp, lastpp);
		if (!(ap->a_onehit < 0 && newpp->pt_regionp->reg_aircode != 0))
		    hits_avail += 2;
	    }

	    RT_CHECK_SEG(newpp->pt_inseg);		/* sanity */
	    RT_CHECK_SEG(newpp->pt_outseg);		/* sanity */
	}

	/* See if it's worthwhile breaking out of partition loop early */
	if (ap->a_onehit != 0 && HITS_TODO <= 0) {
	    ret = 1;
	    if (pp == InputHdp)
		reason = "a_onehit satisfied at bottom";
	    else
		reason = "a_onehit satisfied early";
	    goto out;
	}
    }
    if (ap->a_onehit != 0 && HITS_TODO <= 0) {
	ret = 1;
	reason = "a_onehit satisfied at end";
    } else {
	ret = 0;
	reason = "more partitions needed";
    }
out:
    if (RT_G_DEBUG&RT_DEBUG_PARTITION) {
	bu_log("rt_boolfinal() ret=%d, %s\n", ret, reason);
	rt_pr_partitions(ap->a_rt_i, FinalHdp, "rt_boolfinal: Final partition list at return:");
	rt_pr_partitions(ap->a_rt_i, InputHdp, "rt_boolfinal: Input/pending partition list at return:");
	bu_log("rt_boolfinal() ret=%d, %s\n", ret, reason);
    }
    return ret;
}

#undef HITS_TODO

/*
 * Local Variables:
 * tab-width: 8
 * mode: C
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
