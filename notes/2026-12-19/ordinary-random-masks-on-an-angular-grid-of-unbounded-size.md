# Ordinary random masks on an angular grid of unbounded size

We prove a sharp ordinary collision bound when one angular grid carries the contracting mass. The number of conjugates and the number of grid channels can both grow. The proof conditions on the cells of the random positions. Among the nonzero digits of a returning word a short list of these cells pays for the contributions of all the other active cells.

## The estimate

At the [selected inputs](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform growth use the [lift](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) $\alpha$ with log measure $H\sim M/n\to0$, degree $d$ and $d\ln n=o(M)$. Here $M$ is the log number of ordinary sums at all $n$ sites. Take a conjugation-invariant set of $r$ contracting conjugates of log mass $h=\sum_z-\ln|z|$ with $\liminf h/H>0$. Let $m$ be a positive integer. Assign each selected conjugate to its nearest grid angle $2\pi b/m$, writing $h_b$ for the mass in cell $b$. Assume the [grid parameter](the-critical-pressure-from-a-moving-gaussian-covariance.md#the-grid-test) satisfies

~~~math
       \beta=m\left(\max_z\mathop{\mathrm{dist}}(\arg z,2\pi b(z)/m)
                                 +3\max_b h_b\right)\to0 .
~~~

Write $L=\ln 2$. For the initial sets $J_k$ in a uniform random ordering, let $C(J_k)$ be the probability that two independent fair binary words on those sites have equal sums. Then in probability, simultaneously for all sizes,

~~~math
         \boxed{\displaystyle
              -\ln C(J_k)\ge \min(kL,nh)-o(M).}                      \tag{1}
~~~

Thus if $h\sim H$ we get $\min(kL,M)+o(M)$ for negative log collision probability, Shannon entropy and log support. The same result holds using expanding conjugates by reversing the powers.

## An observation within one cell

Use the [continuous Gram coordinates and identities (3)](the-critical-pressure-from-a-moving-gaussian-covariance.md#coordinates-at-the-grid-spacing). In time $u=j/m$ let $`D(u)=e^{-uA}e^{-uA^*}`$, with $`\|A\|\le\beta`$, and let $v_s$ be the vectors of norm $\sqrt2$ indexed by residues $s$ modulo $m$. Put $w_s(u)=e^{-uA}v_s$ and $\mu=mh$. Equality of signed readings implies equality of the sums of the corresponding $w_s(j/m)$. Also

~~~math
        -D'(u)=\mu\,\mathbb E_s w_s(u)w_s(u)^*,\qquad
                       \ln\det D(u)=-2\mu u .
~~~

The average over $s$ is uniform. Fix $\Delta=\lfloor\beta^{-3/8}\rfloor$ and $K=\beta^{1/4}$. Use the complete time blocks $[t-\Delta,t)$ for $t=\Delta,2\Delta,\ldots,T$ where $T=\Delta\lfloor n/(m\Delta)\rfloor$. A cell consists of the $\Delta$ sites with one residue in one such block. The last incomplete block has $o(n)$ sites since $mh\le r\beta/3$ and $r\le d=o(nh)$. In particular $\mu T=nh+o(M)$.

If $j$ is uniform in the cell $(t,s)$, $V\succeq D(t)$ and $\sigma$ is either sign, set

~~~math
       Y=-\sigma A^{-1}(w_s(j/m)-w_s(t)).
~~~

For Gaussian densities there is a common deterministic update $W=W_{t,s}$ satisfying

~~~math
      \mathbb E_j\varphi_V(z-Y)\le C\varphi_{V+W}(z),\qquad
      W\succeq\Delta^2 w_s(t)w_s(t)^*,\qquad
      \mathrm{tr}\, W\le C\Delta^2 .                                \tag{2}
~~~

This is the [one-exponent comparison](the-critical-pressure-from-a-moving-gaussian-covariance.md#one-random-exponent) with rounding backwards from the right endpoint. To check the change of direction, round a uniform time in $[t-\Delta,t)$ to the unique site of residue $s$ in the same unit subinterval. This generates the required uniform law with rounding error at most one. The signed integral from $t$ to $j/m$ has leading term a uniform scalar on an interval of length $\Delta$ times $\pm w_s(t)$. In the Taylor estimate the higher terms have the same bounds $`(\Delta+1)^{l+1}\sqrt2\,\beta^l/(l+1)!`$ for $l\ge1$, both before and after applying $V^{-1/2}$, by commutation with $e^{-tA}$. Their signs have no effect on the outer product estimates. This proves (2) with the same argument.


## Selecting the cells of a returning word

Take $k=\lfloor nh/L\rfloor$ and first sample $k$ independent positions uniformly with replacement. Call them slots and put an independent fair bit difference at each slot. Expose the cell of every position, using a single extra label for the incomplete block. For any realization of the differences run this procedure, using only the cells and the indicators of nonzero differences.

Move backwards from $T$ to zero with covariance $V=D(u)$ plus all previously selected updates. At each right endpoint $t$ examine in slot order all slots in its block with nonzero difference. Select a slot of residue $s$ if

~~~math
                         \|V^{-1/2}w_s(t)\|\ge K
~~~

at its examination, adding $W_{t,s}$ immediately. After all these examinations declare a cell of that block active if its norm with the updated covariance is at most $K$. Every nonzero slot of the block lies in an active cell. Indeed a skipped slot already has small norm, and on selection the updated norm is at most $1/\Delta<K$ by (2).

Let $F$ be the set of selected slot indices and $l=|F|$. Each selection increases the log determinant by at least $\ln(1+\Delta^2 K^2)\gg\ln(1/\beta)$, by the determinant lemma. Between selections the log determinant is nondecreasing in this direction of time. At zero the covariance is $I$ plus the updates, so

~~~math
     l\ln(1+\Delta^2 K^2)
                \le 2\mu T+r\ln(1+C l\Delta^2/r)=O(M).              \tag{3}
~~~

Indeed $l\le k\le n$, $\Delta\le n$ eventually and $r\ln n=o(M)$. Thus $l\le l_0=o(M)$ with a deterministic bound. The set $U$ of all sites in active cells is recovered just from $F$ and the cells at those slots by replaying their updates. No other cells or digit values are needed to reconstruct $U$.

For any fixed slot cells and differences giving this selection, even fixing all the positions outside $F$, the probability of a return satisfies

~~~math
                      \Pr(\text{return})\le e^{-h|U|+o(M)} .         \tag{4}
~~~

Indeed the positions at $F$ are still independent uniform within their cells. The return prescribes a target for the sum of the $Y$ in (2), since the signs and the translations are fixed. We mean a return at the unit here, and this event agrees with the prime-cycle event when the sampled sites are distinct.

To bound the atom start with an independent Gaussian of covariance $D(T)$. Apply (2) in the selected order to bound the density after convolution. Each selection costs a factor $C$. On continuous segments, replacing a covariance by a larger one costs at most the square root of the determinant ratio pointwise. The log determinant increase per unit of backward time is

~~~math
                \mu\,\mathbb E_s\|V^{-1/2}w_s(u)\|^2.
~~~

In a cell active at time $t$ this squared norm is at most $(K+O(\beta\Delta))^2$ throughout the block. Indeed $V(u)\succeq V(t)$ with $V(t)$ taken after the updates, and
$`\|V(t)^{-1/2}(w_s(u)-w_s(t))\|\le\sqrt2(e^{\beta\Delta}-1)`$.
For every residue the squared norm is at most two by $V(u)\succeq D(u)$. The total continuous log determinant increase is thus at most

~~~math
                  2\mu T-2h|U|+o(M)
~~~

because each active cell accounts for exactly $\Delta$ sites. An atom of probability $b$ gives density at its center at least $b\varphi_{D(T)}(0)=b e^{\mu T}\varphi_I(0)$, and the comparison covariance at zero dominates $I$. Using $l\ln C=o(M)$ proves (4).

## Sampling the unrecorded slots

With probability tending to one over the slot cells we have, simultaneously for **all** possible $F$ of size at most $l_0$,

~~~math
             \#\{\text{slots in }U\}=k |U|/n+o(M),\qquad
             \#\{\text{slots in the incomplete block}\}=o(M).      \tag{5}
~~~

For each proposed $F$ condition just on its own cells. Replay the updates there, ignoring invalid choices, so $U$ is fixed and the other slots are independent uniform samples. A deviation of any fixed fraction of $M$ has exponentially small probability on scale $M$ by the binomial bound. The number of possible $F$ is at most $\sum_{l\le l_0}\binom kl=\exp(o(M))$, and the recorded slots themselves number $o(M)$. This proves (5) by a union bound and a diagonal choice of tolerance. For each fixed positive tolerance the failure probability is exponentially small on scale $M$.

On these cell lists sum over possible $F$. For a given $F$ every slot outside $U$ and the incomplete block must have zero difference. This costs at most $\exp(-Lk(1-|U|/n)+o(M))$ in probability since each such digit is zero with probability $1/2$. Sum over the allowed differences, using (4) for every choice giving that $F$. Since $kL=nh+O(1)$, the resulting return probability conditional on the cells is at most

~~~math
   \sum_F\exp(-h|U|-Lk(1-|U|/n)+o(M))=\exp(-nh+o(M)).
~~~

Markov's inequality now gives $-\ln C(J_k)\ge nh-o(M)$ in probability. To justify the change of sampling law, first use any fixed positive tolerance, choosing the tolerance in (5) sufficiently small. Both the exceptional cell probability and the Markov error are exponentially small on scale $M$. Conditioning the original positions on being distinct costs $\exp(O(k^2/n))=\exp(o(M))$, so both errors still tend to zero. On this event the support of a signed difference lies within the ordinary width and hence all returns lift. The monotonicity and one-bit bound on the negative log collision probability prove (1) at the other sizes.

This treats a single grid of arbitrary size. If a positive fraction of the mass lies off that grid, (1) uses only the portion on it. Combining the information from unrelated grids and from the spread projection remains necessary for a general threshold.
