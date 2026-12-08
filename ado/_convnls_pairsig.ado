*! Order-independent checksum of the joint residual and fitted level.
program define _convnls_pairsig, rclass
    version 16
    args residual fitted
    tempvar forward reverse
    quietly generate double `forward'=.
    quietly generate double `reverse'=.
    mata: _convnls_hashpairs("`residual' `fitted'", "`forward' `reverse'")
    quietly _datasignature `forward' `reverse', nonames
    return local signature "`r(datasignature)'"
end

version 16
mata:
void _convnls_hashpairs(string scalar vars, string scalar destination)
{
    real matrix pairs, hashes
    real scalar i
    pairs=st_data(.,tokens(vars))
    hashes=J(rows(pairs),2,.)
    for (i=1;i<=rows(pairs);i++) {
        hashes[i,1]=hash1(pairs[i,.],.,2)
        hashes[i,2]=hash1(pairs[i,(2,1)],.,2)
    }
    st_store(.,tokens(destination),hashes)
}
end
