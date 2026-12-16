import sklearn as sk

def GENERATE_KFOLD_IDXS(BLOCKING, OUTER_CV, X, binIDs, CHECK_SORTING_FUN, SEED = None):
    # this function assumes that if BLOCKING = "noblocking", X_train should still at least chromosome sorted
    # This is because the function BLOCK_DATASET should keep this sorting and KFold generates sequential indexes
    if BLOCKING != "noblocking" and not CHECK_SORTING_FUN(binIDs):
        raise ValueError("BLOCKING != 'noblocking' and CHECK_CHR_SORTING = False")

    # NOTE (16/12/2026): with BLOCKING = "noblocking" the rows are now shuffled before the K-fold split.
    # Before, KFold always cut consecutive row indexes: fine in train_models (its X_train comes from
    # train_test_split, already in random order), but in train_cv_plus_models the full dataset is in
    # genomic order, so "noblocking" folds were 5 contiguous stretches of genome, not a random split.
    # Blocked modes are unchanged (contiguous folds, as intended).
    if BLOCKING == "noblocking":
        if SEED is None:
            raise ValueError("GENERATE_KFOLD_IDXS: BLOCKING = 'noblocking' needs a SEED, so that the shuffled folds are reproducible.")
        kf = sk.model_selection.KFold(n_splits=OUTER_CV, shuffle=True, random_state=SEED)
    else:
        kf = sk.model_selection.KFold(n_splits=OUTER_CV)
    idxs = dict() # dictionary over which I can iterate

    for idx, (train_idx, test_idx) in enumerate(kf.split(X)):
        idxs[str(idx)] = (train_idx, test_idx)

    return(idxs)
