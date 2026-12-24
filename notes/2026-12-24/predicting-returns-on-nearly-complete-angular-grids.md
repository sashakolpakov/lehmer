# Predicting returns on nearly complete angular grids

## A scalar progression in squared mean

Let $\beta$ be a nontorsion algebraic unit and $H=\ln M(\beta)\to0$. Take fixed $\eta,\gamma>0$, an arbitrary positive integer $q$, a complex number $a$ with $`h=-\ln|a|\in[\eta H,H/\eta]`$, and a complex additive functional $f$ on $\mathbb Z[\beta]$. Define $`b_{qj}=a^j`$ for $j\ge0$ and $`b_i=0`$ at nonmultiples of $q$. Assume

~~~math
       H\sum_{i\ge0}|f(\beta^i)-b_i|^2\le C H^{2\gamma}.               \tag{1}
~~~

In particular $q$ can grow arbitrarily quickly. Reversal of the order of the powers permits using the same condition at $\beta^{-1}$.

Use the [exponential pressure and signed return series](a-power-saving-below-the-transition-from-random-blocks.md#one-expanding-root-carrying-a-positive-share), with $`P(t)=\lim_{n\to\infty}n^{-1}\ln F_{[0,n)}(t)`$. For every fixed $`0<\lambda<1`$ there exists $\delta>0$ depending only on $\lambda,\eta,\gamma,C$ such that for every finite mask $I$,

~~~math
      \boxed{\displaystyle
           \ln Z_I(\lambda H/2)\le\ln F_I(\lambda H)
                       \ll |I| H^{1+\delta}.}                         \tag{2}
~~~

Thus the [power saving from one root](a-power-saving-below-the-transition-from-random-blocks.md) also holds on grids where each root may carry arbitrarily little of the total log measure.

For example choose a $q$-th root $u$ of $a$. Suppose that for all but $O(qH^{2\gamma})$ indices $b$ modulo $q$ there is a conjugate

~~~math
       z_b=u\exp(2\pi\mathrm i b/q)\exp(\Delta_b/q),
                   \qquad |\Delta_b|\ll H^{1+\gamma}.                 \tag{3}
~~~

Take $f$ to be the sum of these embeddings divided by $q$. To verify (1), write $i=qj+r$, $`0\le r<q`$. Divide by $u^i$ and expand the factors $`\exp((j+r/q)\Delta_b)`$. The missing indices contribute $O(H^\gamma)$ to the Euclidean norm over $r$, by discrete Parseval. For order $l\ge1$, applying Parseval to the coefficients $`\Delta_b^l`$ on the available indices and multiplying by the largest $(j+r/q)^l/l!$ costs at most $`((j+1)\max_b|\Delta_b|)^l/l!`$. Therefore

~~~math
     \left(\sum_{0\le r\lt q}|f(\beta^{qj+r})-b_{qj+r}|^2\right)^{1/2}
       \ll e^{-hj}\left(H^\gamma+
                         \exp(O((j+1)H^{1+\gamma}))-1\right).
~~~

Squaring and summing gives (1) by $h\ge\eta H$.

## A prediction for each block

For $t=\lambda H$ use the [law of a returning table](a-power-saving-below-the-transition-from-random-blocks.md#a-word-sampled-with-its-exponential-weight) on $[0,n)$. Thus $`m_i^+,m_i^-`$ are multiplicities with signs, $`e_i=m_i^+-m_i^-`$, $`k_i=m_i^++m_i^-`$ and $`k=\sum k_i`$. Only tables with $`\sum e_i\beta^i=0`$ are allowed, and the weights before normalization are

~~~math
               W_t=\prod_i\frac{(t/2)^{k_i}}{m_i^+!m_i^-!}.
~~~

Write $`\mathbb E_t`$ for this law. For all complex coefficients $`v_i`$,

~~~math
         \mathbb E_t\left|\sum_i e_i v_i\right|^2
                       \le \sum_i |v_i|^2\mathbb E_t k_i .             \tag{4}
~~~

For real coefficients the characteristic function at $s$ of this linear form is the ratio of the exponential integral with the $i$-th angle shifted by $`s v_i`$ to the original integral. Its second derivative at zero is the tilted mean of

~~~math
      t^2\left(\sum_i v_i\sin\theta_i\right)^2
                               -t\sum_i v_i^2\cos\theta_i .
~~~

The tilted mean of $`t\cos\theta_i`$ equals $`\mathbb E_t k_i`$ by varying that coefficient. This gives (4), then apply it to the real and imaginary parts separately.

Put $L=\ln(1/H)$. Take a scale $1\ll R\le L$ and width $B=\lceil R/H\rceil$. In each residue class modulo $q$ partition the integer line into blocks of $B$ successive sites of that class, with uniform offset modulo $B$. Use only blocks meeting $[0,n)$, extending the table by zeros for partial blocks. Expectations including these offsets will be denoted by $\mathbb E$. At the first site $i$ of a block define the predictor

~~~math
       Y_i=-\sum_{j\lt i}e_j f(\beta^{j-i}),\qquad
       X_i=\sum_{l=0}^{B-1}e_{i+ql}a^l .
~~~

The predictor uses only sites strictly earlier than $i$ in the original ordering. Since the whole word returns and $\beta$ is a unit, $`Y_i=\sum_{j\ge i}e_j f(\beta^{j-i})`$. Hence (4) and (1) give

~~~math
       \mathbb E\sum_{\text{starts }i}|X_i-Y_i|^2
          \ll \frac{\mathbb E_t k}{BH}
                       (H^{2\gamma}+e^{-2hB})
          \ll \frac{\mathbb E_t k}{R}e^{-2a_0 R},\qquad
                 a_0=\min(\gamma,\eta,1).                            \tag{5}
~~~

Indeed each potential start has probability $1/B$ and for a given occupied site one sums the squared errors over all nonnegative offsets, with tail $`\sum_{l\ge B}|a|^{2l}`$ for the truncation.

## The entropy cost of an occupied block

Write $N$ for the number of occupied blocks. We show for constants $`c,C_1>0`$ independent of $R,\lambda$ that

~~~math
       R\,\mathbb E N\le C_1\mathbb E_t k+
                       C_1(n/B+2q)e^{-cR}.                           \tag{6}
~~~

Fix a small $\theta>0$ with $`\theta/\eta<a_0/8`$. Call a block early if there is an occurrence in its first $\lfloor\theta B\rfloor$ sites. Averaging over offsets, the expected number of early blocks is at least $(\theta/2)\mathbb E N$ for $H$ small. Indeed along each residue, a site carrying an occurrence is the first occupied site of its block for $\min(B,d)$ offsets, where $d$ is the distance to the preceding occupied site measured in steps in the residue, infinite for the first site. Early first occurrences count for $\min(\lfloor\theta B\rfloor,d)$ offsets.

Call a block dense if it contains more than $\sigma R$ occurrences, for a small fixed $\sigma>0$. Otherwise call it sparse. A good block is sparse and early with $`|X_i-Y_i|\le e^{-a_0 R/2}`$. Write $`N_G,N_D`$ for the good and dense counts. By (5),

~~~math
      \mathbb E N_G\ge(\theta/2)\mathbb E N
            -\mathbb E_t k/(\sigma R)-O(e^{-a_0 R}\mathbb E_t k/R),
            \qquad N_D\le k/(\sigma R).                              \tag{7}
~~~

Fix all positions strictly before $i$, hence $`Y_i`$. Count tables inside the block with their local factorial weights. All configurations of this block together have total weight at most $\exp(tB)\le e^{2R}$. The sparse part has weight at most $`e^{b_\sigma R}`$ where $`b_\sigma\to0`$ as $\sigma\downarrow0$. This follows by summing $(2R)^s/s!$ up to $\sigma R$, for instance by inserting a factor $(\sigma/2)^{s-\sigma R}\ge1$.

On a good block distinguish an early occurrence. The sum with that occurrence removed is fixed when all the other occurrences are given. Whichever sign is chosen, the possible $a^l$ for the distinguished term lie in a disk of radius $`e^{-a_0R/2}`$ and have modulus at least $`e^{-a_0R/4}`$ by $h\le H/\eta$. Comparing the log moduli shows that there are at most $`1+C_2 e^{-a_0R/4}/H`$ choices of $l$. The resulting upper bound on the total good weight is

~~~math
              t(1+C_2 e^{-a_0R/4}/H)e^{b_\sigma R}
                       \le \exp((b_\sigma-c_2)R)                      \tag{8}
~~~

for some $`c_2>0`$ and large $R$, using $R\le L$. Distinguishing the occurrence is valid even if several terms cancel at the same site. In an ordered list of length $s$ the $s$ choices replace $1/s!$ by $1/(s-1)!$.

Let $\mathsf H$ denote entropy in nats. For fixed offsets the table entropy is at most the sum over blocks of their conditional entropies given all sites before the block start. Indeed expand both sides in increasing site order. Within each block one retains the conditioning on preceding sites in the same block and forgets the intervening sites from other residues. This proves the comparison even when the blocks are interleaved. The finite table has finite entropy since the factorial weights give finite moments of every order.

Add to this comparison the mean log weight. On the left this gives $`\ln F_{[0,n)}(t)\ge0`$. On each block record one of four possibilities, empty, dense, good or remaining occupied sparse. The conditional entropy of this record is at most $bR$ times the conditional probability of occupancy plus $O(e^{-bR})$, for any small fixed $b>0$. Use the cross entropy with probabilities $e^{-bR}$ on each occupied possibility and the remaining mass on the empty one. Given the record, conditional entropy plus mean log local weight is at most the log sum of the possible local weights by Jensen. Thus averaging the comparison gives

~~~math
    0\le (b+b_\sigma)R\mathbb E N-c_2 R\mathbb E N_G
                +2R\mathbb E N_D+O((n/B+2q)e^{-bR}).
~~~

Take $`b+b_\sigma<c_2\theta/4`$ and apply (7) to prove (6).

## Passing to pressure

Write $x(\lambda)=P(\lambda H)/H$. Fix $`\lambda_*<1`$. We have $`x(\lambda_*)=o(1)`$ by the [full pressure theorem](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md). For $`0<\lambda\le\lambda_*`$ choose

~~~math
             R=\min(L,1/(2x(\lambda))).
~~~

This tends to infinity uniformly, and $B P(\lambda H)\le1$. Keep each block independently with probability one half. The [block deletion proof](a-power-saving-below-the-transition-from-random-blocks.md#the-cost-of-omitting-a-random-half-of-the-blocks) works at every choice of the offsets because the bound on the integral on a mask uses only its number of sites. Therefore

~~~math
          \ln F_{[0,n)}(t)-(\ln2)\mathbb E N
                                 \le \tfrac34 n P(t).
~~~

At each differentiability point divide by $nH$ and let $n$ tend to infinity at the given unit, so $q$ stays fixed and $`\mathbb E_t k/(nH)\to\lambda x'(\lambda)`$. By (6),

~~~math
       x(\lambda)\ll (1/L+x(\lambda))\lambda x'(\lambda)
                                          + e^{-cR}.
~~~

Where $`R<L`$ the last term is $o(x(\lambda))$ uniformly. Where $R=L$ it is $H^c$. Consequently, if $`0<\lambda<\lambda_*`$ is fixed and $`x(\lambda)>C_3 H^c`$ with $`C_3`$ sufficiently large, monotonicity and integration on $`[\lambda,\lambda_*]`$ give

~~~math
      \ln(\lambda_*/\lambda)\ll
                L^{-1}\ln\frac{x(\lambda_*)}{x(\lambda)}
                                        +x(\lambda_*) .
~~~

This proves $x(\lambda)\ll H^\delta$ for some $\delta>0$. Take $`\lambda_*=(1+\lambda)/2`$. The single-site insertion bound and $1+t\cos u\le e^{t\cos u}$ now give (2).

## Higher accuracy in the scalar prediction

For every fixed $`0<\lambda<1`$ and $\eta>0$, there is a finite $\Gamma=\Gamma(\lambda,\eta)$ such that (1) with $\gamma\ge\Gamma$ implies

~~~math
  \boxed{\begin{aligned}
     0\le\ln F_I(\lambda H)-|I|\ln D_0(\lambda H)
                                &\ll |I| H^{2+1/40},
     \\ 0\le\ln Z_I(\lambda H/2)&\ll |I| H^{2+1/40}.
  \end{aligned}}                                                       \tag{9}
~~~

Here $`D_0`$ is the one-circle mean of the cosine exponential. We can increase $\Gamma$ to accommodate applying the first estimate at a slightly larger fixed coupling for the second one. Thus superpolynomial accuracy in (1) suffices simultaneously for every fixed subcritical coupling. We keep $\gamma$ fixed throughout each proof.

### A small target for a short list

Let $L=\ln(1/H)$ and $`B_0=\lceil12 L/h\rceil`$. For any fixed integer $s\ge1$, take consistent signs $`\sigma_j=\pm1`$ at $s$ positions $`0=i_1,i_2,\ldots,i_s<B_0`$, allowing repetitions. Consistency means that terms at identical positions have the same sign. The number of these lists satisfying

~~~math
                   \left|\sum_{j=1}^s \sigma_j a^{i_j}\right|
                                      \le 2H^5
~~~

is zero for $s\le2$ and is $`O_{s,\eta}(B_0^{s-2}H^{1/10})`$ otherwise.

Indeed two signed terms including the first have sum of modulus at least $`1-|a|\gg_\eta H`$, proving the first assertion. For $s\ge3$ we can select two terms other than the first whose values $u,v$ satisfy

~~~math
                    |u|\gg H,\quad |v|\gg1,\quad |u+v|\gg1.           \tag{10}
~~~

All constants in this argument may depend on $s,\eta$. Start with a largest term in modulus among those other than the first, of size at least $1/(2s)$. At least one other term apart from the first has modulus at least $cH$ for sufficiently small $c$, by the two-term bound. If none of the latter terms of modulus at least $cH$ gives a sum with the largest term of modulus at least $1/(10s)$, each lies within $1/(10s)$ of its negative. Two such terms then give the desired pair. If only one exists, the sum apart from the first has modulus at most $`1/(10s)+O_s(H)`$, a contradiction.

Fix the remaining positions and signs. We have to count the pairs satisfying (10) and
$`|\sigma a^i+\tau a^j-y|\le 2H^5`$ for fixed signs and fixed $`|y|\gg1`$, with $u=\sigma a^i$, $v=\tau a^j$. There is at most one $j$ for each $i$ by the modulus spacing at $`|v|\gg1`$. We use the complex logarithm locally. In the planar lattice

~~~math
             \Lambda=\mathbb Z\log a+2\pi\mathrm i\mathbb Z
~~~

choose a shortest nonzero vector $\Delta=p\log a+2\pi\mathrm i l$ with $p>0$. We have $`h\le|\Delta|\ll\sqrt h`$ and $p\ll h^{-1/2}$ by pigeonholing the first $1+\lceil h^{-1/2}\rceil$ multiples of $\arg a$ modulo $2\pi$. This gives a nonzero lattice vector of length $O(\sqrt h)$, so the shortest one has $p\ne0$ and its real part $-ph$ gives the lower bound and the bound on $p$.

Set $N=\lfloor H^{-1/10}\rfloor$. Partition the $i$ into progressions of stride $p$ with at most $N$ indices each. There are $`O(B_0/N)`$ progressions. Suppose three pairs occur on one such progression, with $`i=i_*+p r`$ at $`r=0,r_1,r_2`$, $`0<r_1<r_2<N`$. Write $`u_*=\sigma a^{i_*}`$ and

~~~math
           F(w)=\log\big((y-u_*e^w)/\tau\big).
~~~

There is a branch on a disk of fixed radius about zero since $`|y-u_*|\gg1`$. Its second derivative at zero is $`-u_*y/(y-u_*)^2`$, of modulus comparable to $`|u_*|`$, and the third derivative is $`O(|u_*|)`$ on a smaller fixed disk. Therefore the quantity

~~~math
       r_2(F(r_1\Delta)-F(0))-r_1(F(r_2\Delta)-F(0))
~~~

has modulus comparable to $`r_1 r_2(r_2-r_1)|u_*||\Delta|^2`$. For example divide by $`r_1r_2\Delta`$ and write each first divided difference as the integral of $F'$ on the segment, then subtract and integrate $F''$. The relative error compared to the quadratic term is $`O(N|\Delta|)=o(1)`$.

Each of the three log values is within $O(H^5)$ of $\Lambda$ by the assumed approximation and the lower bound on $`|v|`$. Hence the displayed quantity is within $O(NH^5)$ of $\Lambda$. But its modulus is $\gg H^3$ by (10) and at most $`O(N^3|\Delta|^2)=o(|\Delta|)`$. These inequalities contradict minimality of $`|\Delta|`$. Thus each progression supplies at most two pairs. Summing and choosing the other $s-3$ noninitial positions gives the claim.

### Reading consecutive segments of variable length

Use the [normalized expansion (2)](sharp-subcritical-pressure-with-one-root-of-positive-share.md#words-after-cancelling-opposite-signs) at $t=\lambda H$, with weights $`\prod_i d_{e_i}(t)`$ and normalizer $`G(t)=F_{[0,n)}(t)/D_0(t)^n`$. Here the $`e_i`$ are signed integers returning to zero. In this section $`k=\sum_i|e_i|`$ and $`\mathbb E_t`$ refers to this law. It is exactly the law of the differences from (4). Given a difference $`e_i`$, the mean number of opposite pairs at that site in the earlier expansion is $O(t^2)$ uniformly. Indeed the successive terms for pair count $l$ have ratio $`(t/2)^2/((l+1)(l+1+|e_i|))`$, and conditioning on the differences leaves these local laws unchanged. Thus (4) applies with $`\mathbb E_t |e_i|+O(H^2)`$ on the right in place of $`\mathbb E_t k_i`$.

For every $`0\le i<n`$ use the same predictor $`Y_i`$ as before and put $`X_{i,b}=\sum_{0\le l<b}e_{i+ql}a^l`$, allowing $b=\infty$. Then

~~~math
          \mathbb E_t\sum_{0\le i\lt n}|Y_i-X_{i,b}|^2
             \ll(\mathbb E_t k+nH^2)H^{-1}(H^{2\gamma}+e^{-2hb})       \tag{11}
~~~

by the proof of (5) without averaging offsets.

Fix a large integer $K$, take $d=K^2$, $M=d(d+1)+1$, $B=\lceil(3d+30)L/h\rceil$ and assume $\gamma\ge 3d+30$. Read the word in increasing site order. At a site $i$ not already read, proceed as follows.

* For $`e_i=0`$ read just that site.
* Otherwise, if the next $`B_0`$ positions along the residue starting at $i$ contain fewer than $M$ occurrences, read that segment of length $`B_0`$.
* Otherwise read the segment of length $B$ in that residue starting at $i$.

As before the word is extended by zero past its end. Call the nonempty segments short or long according to this rule. Each step reveals all sites of its segment, including the data used to choose the length. In particular the sequence of revelations determines the table and is determined by it. Before the step at $i$, the predictor $`Y_i`$ is known even if the segments on different residues interleave.

Call a step bad if it reads a short segment with $`|X_{i,B_0}-Y_i|>H^6`$ or a long one with $`|X_{i,B}-Y_i|>H^{2d+16}`$. By (11) the expected number of bad steps is $`O((\mathbb E_t k+nH^2)H^{11})`$. Two further counts for the predictors will be useful. Let $`N_1`$ count all $i$ with $`Y_i`$ within $H^2$ of $1$ or $-1$, and $`N_2`$ count those with $`|Y_i|\ge H^5`$. Then

~~~math
 \begin{aligned}
       \mathbb E_t N_1&\ll \mathbb E_t k+q+nH^4,
       \\ \mathbb E_t N_2&\ll_\eta (L/H)(\mathbb E_t k+q)+nH^4.
 \end{aligned}                                                       \tag{12}
~~~

For the first inequality remove the sites where $`|X_{i,\infty}-Y_i|>H^6`$ by (11). In each residue, from just after one occupied position up to and including the next, the modulus of $`X_{i,\infty}`$ grows geometrically by factor $e^h$ or is identically zero. Hence at most one such site per interval can have modulus within $2H^2$ of one. For the second remove sites where $`|X_{i,B_0}-Y_i|>H^6`$ using (11). Then some occurrence lies in that segment, and each occurrence can be counted in at most $`B_0`$ segments.

### Bounds for the steps

Let $`N_S,N_M,N_D`$ count good (meaning nonbad) short, good long with at most $K L$ occurrences, and good long with more than $K L$ occurrences respectively. We claim

~~~math
        L\,\mathbb E_t N_S+d L\,\mathbb E_t N_M
           \ll_\eta (\ln d)\mathbb E_t k+nH^{2+1/20}+q,              \tag{13}
~~~

with a constant independent of $K$, for sufficiently large fixed $K$ and sufficiently small $H$ depending on the fixed parameters.

Use the entropy chain rule on the sequence of revelations. At each site where a step starts, compare the conditional entropy plus expected log local weight to a sum over possible local tables, as for (6). Before doing so, encode the type of step. Use the following upper bounds on code lengths, obtained by using cross entropy with the indicated probabilities on each nonempty type. The empty step gets all remaining probability.

| Type | Comparison probability |
| --- | --- |
| Bad, good long with at most $KL$ occurrences, good long with more than $KL$ occurrences | $H^4$ each |
| Good short with $`Y_i`$ within $H^2$ of either sign | $H^{1/2}$ when this predictor condition holds, zero otherwise |
| Other good short with $`\lvert Y_i\rvert\ge H^5`$ | $H^{3/2}$ if $`\lvert Y_i\rvert\ge H^5`$, zero otherwise |
| Good short with at least two occurrences and $`\lvert Y_i\rvert<H^5`$ | $H^{2+1/20}$ |

These comparison probabilities are available before the step. By (12), the total expected contribution of empty steps is

~~~math
       O\big(nH^{2+1/20}+H^{1/2}\mathbb E_t N_1
                                   +H^{3/2}\mathbb E_t N_2\big)
                   \ll_\eta nH^{2+1/20}+\mathbb E_t k+q .             \tag{14}
~~~

We give the log weight estimates after adding the indicated type costs. In all upper bounds the coefficients are dominated by factorial weights as in (2) of the normalized expansion.

* A bad step costs $`O_\eta(d L)`$ by summing all local weights on either segment length, so its total expected contribution is negligible by (11).
* If a good short step has predictor within $H^2$ of either sign, its total weight before the type cost is at most $H^{1-o(1)}$. Indeed for fixed size $`s<M`$ the first position is fixed and the others have at most $`B_0^{s-1}`$ choices, up to signs and ordering. This gives net log cost at most $-L/3$.
* For another good short step with $`|Y_i|\ge H^5`$, at least one of the occurrences besides the first has modulus $`|a|^j\ge H^2/(2M)`$, since the predicted value is farther than $H^2$ from the first sign. Given all other positions and signs, the modulus spacing for this term exceeds $2H^6$. At most one position works. Hence the sum at fixed size $s$ costs $`O_M(H^s B_0^{s-2})`$, giving net log cost at most $-L/3$ eventually.
* If $`|Y_i|<H^5`$, a good short step satisfies the small-target condition preceding (10). This saves a further $H^{1/10}$ over the last estimate, so the net log cost is at most $-L/40$.
* For a good long step with at most $K L$ terms, select $M-1=d(d+1)$ occurrences from its first $`B_0`$ positions. Given all the other terms, the selected ones must hit a disk of radius $H^{2d+16}$. Multiply by $`a^{-(B_0-1)}`$ and reverse the exponents of these terms, obtaining powers of $1/a$ with a target radius at most $H^{2d+4}\le h^{2d+1}$ eventually. The [Vinogradov estimate (2)](large-drops-between-blocks-and-the-vinogradov-mean-value-theorem.md#concentration-in-a-very-small-disk) bounds their total factorial weight by $`O_d((H B_0)^{M-1}h^{d/10})`$, including all signs. The other terms cost at most
  $`\sum_{j\le KL}(tB)^j/j!\le \exp(O_\eta(K L\ln d))`$ by inserting $(K/d)^{j-KL}\ge1$. Splitting the factorials gives an upper bound because of the sitewise binomial factors. As $d=K^2$, the resulting net log cost is at most $-d L/20$ for sufficiently large $K$ and then small $H$.
* Finally, on the remaining good long steps use the factorial weights multiplied by $d^{-2s}$ for size $s$ and add back $2\ln d$ per occurrence. The sum of these modified weights is at most $\exp(tB/d^2)$, with $`tB/d^2=O_\eta(L/d)`$. Including the type cost of $4L$ per such step gives total expected cost $`O_\eta((\ln d)\mathbb E_t k)`$ since $`N_D\le k/(KL)`$.

Adding all estimates gives (13) because entropy plus mean log weight of the whole table equals $\ln G(t)\ge0$.

### Random couplings

Use fixed blocks of length $B$ in each residue, now without random offsets. Specify all such blocks meeting long segments, good or bad. Write $N$ for their number and $`k_0`$ for the occurrences outside the specified blocks. Each long segment meets at most two blocks. For each prescribed $\epsilon>0$ one can choose $K$ sufficiently large depending on $\epsilon,\eta$ and then $H$ small enough that

~~~math
     L\,\mathbb E_t N\le\epsilon\mathbb E_t k+
                     O_{\epsilon,\eta}(nH^{2+1/20}+q),\qquad
     \mathbb E_t k_0\ll_{\epsilon,\eta}
              L^{-1}\mathbb E_t k+nH^{2+1/20}+q.                     \tag{15}
~~~

Indeed (13) costs $`O_\eta((\ln d)/d)`$ times $`\mathbb E_t k`$ for the first bound, and $`N_D`$ costs $2/K$ times $`\mathbb E_t k`$. Each short segment contributes fewer than $M$ occurrences. The bad steps in both estimates are controlled by (11).

Choose $`\lambda<\lambda_1<\lambda_2<1`$ and a small absolute $`\lambda_0`$ with $`0<\lambda_0<\lambda`$. The [quadratic moment estimate with cubic error](quadratic-exponential-moments-by-reinserting-pairs.md#the-leading-coefficient-on-a-fixed-fraction-of-the-interval) yields $`\ln G(\lambda_0 H)\ll nH^3`$. Give each block coupling $`\lambda_1 H`$ with probability $H^4$, otherwise $`\lambda_0 H`$, independently, and write $G(T)$ for the normalized exponential integral. By (2) at $`\lambda_2`$, the pressure derivative at $`\lambda_1 H`$ is $O(H^\delta)$ by convexity. Hence the [two-coupling comparison (5)–(7)](sharp-subcritical-pressure-with-one-root-of-positive-share.md#two-positive-couplings-on-the-same-set-of-positions) applies since $B H^{1+\delta}=o(1)$. It uses only the block sizes. With $`\alpha=\ln(\lambda_1/\lambda)>0`$ it gives

~~~math
 \begin{aligned}
     O(nH^3)\ \ge\ \ln\mathbb E_T G(T)
       &\ge\ln G(t)+(\alpha-O(H^2))\mathbb E_t k
       \\ &\quad-\ln(\lambda_1/\lambda_0)\mathbb E_t k_0
                                   -4L\,\mathbb E_t N .
 \end{aligned}
~~~

Choose $`\epsilon<\alpha/16`$ in (15), then $H$ small enough to absorb the other errors multiplying $`\mathbb E_t k`$. This proves $\ln G(t)\ll nH^{2+1/20}+q$. Pass first to the limit $n\to\infty$ at fixed unit. The [insertion and signed coefficient comparisons](sharp-subcritical-pressure-with-one-root-of-positive-share.md#two-positive-couplings-on-the-same-set-of-positions) now give (9), even with $1/20$ in place of $1/40$.

The argument requires the accuracy in (1) at a sufficiently high fixed power. It leaves the general case of diffuse roots open.
