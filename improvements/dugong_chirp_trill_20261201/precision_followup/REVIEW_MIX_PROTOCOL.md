# Fixed acoustic and context review allocation

Evaluate one equal allocation of review slots on the saved April held-date proposals. The existing acoustic and context ranks are the inputs. This is an exploratory reuse of April after its previous results were inspected. The June benchmark remains separate.

At budgets of 2, 10 and 50 reviews per analyzed hour, let the number of available slots be the floor of the budget times the full duration. Fill half the slots, rounded down, with the highest unboosted acoustic scores. Fill the remaining slots in order of contextual score, skipping proposals already selected. Break exact score ties in stored proposal order. Compare with filling the same number of slots from either score alone. The method uses score rankings and proposal identity. Its slot allocation uses no annotations. Evaluation uses temporal IoU 0.30 and reports chirp, trill, isolated, faint, and high-band matches.

Export the mixed selections to Raven with the unboosted acoustic value in the Rank Score column. Save the proposal indices and the source list for each selection separately. This budget rule produces selections for review and has no single detector-confidence cutoff.
