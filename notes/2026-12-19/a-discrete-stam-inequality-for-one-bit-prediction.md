# A discrete Stam inequality for one-bit prediction

Predict a distinguished fair bit from an additive reading with independent noise. The reciprocal mean square of its posterior sign, minus one, is superadditive in the independent summands of the noise. We prove a version for overlapping subsets of noise sites, including a correction for interactions between two or more sites. It gives a lower bound for the entropy of a randomly masked word using just the unmasked entropy increments.

## Adding independent noises

Let $B$ be a fair bit, $X=(-1)^B$ its sign and $v$ a fixed element of an abelian group. For a finitely supported noise $Y$ independent of $B$ define

~~~math
           U_Y=\mathbb E[X\mid vB+Y],\qquad
           r(Y)=\mathbb E U_Y^2,\qquad
           J(Y)=\frac1{r(Y)}-1
~~~

with $J=\infty$ at zero score. For independent $Y_1,\ldots,Y_k$, jointly independent of $B$,

~~~math
                  \boxed{J(Y_1+\cdots+Y_k)\ge\sum_i J(Y_i).}           \tag{1}
~~~

Use the same hidden bit for all scores, writing $U_i,r_i$ for the separate ones and $U,r$ for the sum. Since $\mathbb E U_i=0$ and $\mathbb E XU_i=r_i$, we have $\mathbb E[U_i\mid B]=r_i X$. Hence $U_i-r_iX$ are mutually orthogonal by conditional independence, and their squared norms are $r_i(1-r_i)$. Moreover $\mathbb E U_i U=r$. Indeed, given the $`i`$th reading and all other noises, the posterior is $U_i$ and the full reading is known. Thus

~~~math
       \mathbb E[(U_i-r_i X)(U-rX)]=r(1-r_i).
~~~

If $r=0$ the result holds at once. Otherwise $r_i\ge r$ by data processing. Apply Bessel's inequality to $U-rX$ against the nonzero orthogonal vectors to get

~~~math
              r^2\sum_{i:r_i<1}\frac{1-r_i}{r_i}\le r(1-r).
~~~

This proves (1). Equality holds when $Y_i$ consists of $k_i$ other independent fair bits all with the same nonzero step $v$ in a torsion-free group. In that case the count of ones is known and exchangeability gives $r_i=1/(k_i+1)$.

## A mask and the contribution of interactions

For any subset $S$ of the noise sites write $Y_S=\sum_{i\in S}Y_i$ and $r_S=r(Y_S)$. Keep $r,U$ for the full set. Expand $U$ in the orthogonal decomposition over the independent noises, leaving the hidden bit as a separate argument,

~~~math
                  U=rX+\sum_{T\ne\varnothing}U_T(B,(Y_i)_{i\in T}).
~~~

Each $U_T$ has mean zero in each indicated noise separately, with the other arguments held fixed. This follows by multiplying out the identity as the product of the noise averaging operators plus their complementary projections. In particular $`\sum_{T\ne\varnothing}\|U_T\|_2^2=r(1-r)`$.

Let $S$ now be any random subset independent of all bits and noises. With $\bar r=\mathbb E_S r_S$ and $r>0$ we have

~~~math
  \boxed{\displaystyle
        \frac1{\bar r}-1
             \le \frac1{r^2}\sum_{T\ne\varnothing}
                             \Pr(T\subseteq S)\,\|U_T\|_2^2.}           \tag{2}
~~~

In fact the argument of (1) gives $r(1-r_S)$ for the inner product of $U_{Y_S}-r_S X$ with $U-rX$. Only the components indexed by nonempty subsets of $S$ enter this inner product. Apply Cauchy–Schwarz jointly in $S$ and the original variables. This gives

~~~math
  r^2(1-\bar r)^2
     \le \mathbb E_S[r_S(1-r_S)]
             \sum_{T\ne\varnothing}\Pr(T\subseteq S)\,\|U_T\|_2^2 .
~~~

Use $\mathbb E_S[r_S(1-r_S)]\le\bar r(1-\bar r)$ and treat $\bar r=1$ directly.

In particular, if each site has retention probability at most $u$, then

~~~math
              \bar r\ \ge\ \frac{r}{u+(1-u)r}.                        \tag{3}
~~~

This holds for $u>0$ including $r=0$. For independent retention with parameter $u$ the upper bound on $1/\bar r-1$ improves from $u(1/r-1)$ to

~~~math
             u(1/r-1)
                 -\frac{u(1-u)}{r^2}\sum_{|T|\ge2}\|U_T\|_2^2 .         \tag{4}
~~~

No characteristic or order restriction was used.

### Two retention levels

For a binary sum on fixed steps let $r_i(u)$ be the score of bit $i$ when this bit is always present and all other sites are retained independently with probability $u$. The observer knows the mask and the sum of the retained bits. Equivalently one can supply the full sum and reveal every missing bit.

For $0<u\le v_0\le1$,

~~~math
 \boxed{\displaystyle
       r_i(u)\ \ge
         \ \frac{v_0 r_i(v_0)}{u+(v_0-u)r_i(v_0)} .}                     \tag{5}
~~~

Indeed encode the initial mask in the group itself. Use the product of the reading group with one binary coordinate per noise site. At noise site $k$ put $Y_k=(M_k a_k B_k,M_k e_k)$ with independent initial indicators of mean $v_0$ and steps $a_k$. Here $e_k$ is the corresponding coordinate vector, and the tested bit has step $(a_i,0)$. Apply (3) to these independent variables with retention $u/v_0$. The resulting product mask has density $u$. Knowing the second mask separately supplies no additional information about the tested sign given the product mask and reading.

Thus $u r_i(u)/(1-r_i(u))$ is nonincreasing in $u$, with value infinity allowed. Each $r_i(u)$ is a polynomial by conditioning on the mask. At every $0<u\le1$,

~~~math
         -u r_i'(u)\ge r_i(u)(1-r_i(u)).
~~~

More precisely the right side may be replaced by $`\sum_{T\ne\varnothing}|T|\,\|U_T\|_2^2`$ for the product-group experiment with initial retention $u$. To see this, use (2) to bound $1/r_i(s)-1$ for $s\le u$ by the polynomial with coefficients $`\|U_T\|_2^2/r_i(u)^2`$ and powers $(s/u)^{|T|}$. There is equality at $s=u$, so the left derivative of the bounded function is at least that of the upper bound. If $r_i(u)=0$ all components vanish and the claim follows from monotonicity.

### A formula in terms of ordinary posterior correlations

At initial retention one use the original bits as inputs, keeping the same independent bits even for zero steps. For all signs $X_i=(-1)^{B_i}$ denote the total by $Z$ and put

~~~math
       U_i=\mathbb E[X_i\mid Z],\qquad C_{ik}=\mathbb E U_i U_k,
                  \qquad r_i=r_i(1)=C_{ii}.
~~~

For the test of bit $i$, the total squared norm on singleton noise sets in (2) is

~~~math
          \sum_{k\ne i} C_{ik}^2=(C^2)_{ii}-r_i^2 .
~~~

Indeed the singleton component at $k$ can only contain $X_k$ and $X_iX_k$. Complementing all bits sends the total to a fixed constant minus itself and reverses the sign of $U_i$, so the even term is absent. The other coefficient equals $\mathbb E U_i X_k=C_{ik}$. Thus the squared norm on interactions of order at least two equals $r_i-(C^2)_{ii}$. Formula (4) now gives

~~~math
       \boxed{\displaystyle
         r_i(u)\ge
        \frac{r_i^2}{(1-u)r_i^2+u(1-u)(C^2)_{ii}+u^2r_i}.}            \tag{6}
~~~

Use zero for a vanishing numerator. A small singleton contribution forces faster improvement upon thinning.

## Entropy retained by a mask

Fix any order of $N$ steps $a_i$ in the group and let $h_j$ be the entropy in nats of the first $j$ fair binary summands added together, $h_0=0$. Put $I_j=h_j-h_{j-1}$. Write $h_N(u)$ for the expected entropy of the reading on an independent mask of density $u$ given the mask. Then

~~~math
    \boxed{\displaystyle
       h_N(u)\ge\frac u2\sum_{j=1}^N
                   \frac{I_j}{u\ln 2+(1-u) I_j}
                   \ \ge\ \frac14\sum_{j=1}^N\min(u,I_j).}            \tag{7}
~~~

For any observation of a fair sign with mean square posterior $r$, the mutual information lies between $r/2$ and $(\ln2)r$. Indeed at posterior mean $z$ the information integrand is $\sum_{k\ge1} z^{2k}/(2k(2k-1))$, by expansion of the binary entropy. The first coefficient is $1/2$ and their sum is $\ln 2$.

At each prefix the gain $I_j$ is the mutual information of the last bit with that prefix reading. Hence its score is at least $I_j/\ln 2$. Use (3) for the noise from the preceding bits, then use the lower information bound and multiply by the probability $u$ that this last bit is retained. Sum these increments of the masked entropy. The last inequality follows by bounding the denominator by $2\max(u,I_j)$. This argument also works for any random mask of common density $u$ with pairwise nonpositive correlations, since given retention of one site every earlier site then has conditional retention at most $u$.

For a stronger version let $r_j,C^{(j)}$ denote the last score and the entire correlation matrix at prefix $j$ as in (6). Under independent retention one has

~~~math
   h_N(u)\ge\frac u2\sum_{j\le N}
         \frac{r_j^2}{(1-u)r_j^2+u(1-u)((C^{(j)})^2)_{jj}+u^2r_j}.
~~~

All these bounds use only unmasked readings. They also hold with any permutation of the sites used to calculate their right sides.

## Concentration on a range of widths suffices for ordinary powers

Take ordinary powers of a nonzero element in a field, or successive images of one group element under an automorphism. The increments $I_j$ are decreasing since one can always use the first bit and add independent noise at the other end. Put $b=h_N/N>0$ and let $D_N$ be the largest number of positions among the $N$ whose binary subset sums are all distinct. For absolute constants,

~~~math
        \boxed{\displaystyle
                  h_N(b)\gg D_N\gg\max_{1\le w\le N} w I_w .}          \tag{8}
~~~

The first estimate follows from the [translated dissociated bound (4)](../2026-12-18/a-tauberian-test-at-the-information-threshold-of-an-ordinary-random-mask.md#what-fixes-the-scale) at width $N$. Indeed $D_N\ln2\le h_N$ by adding independent terms. Hence $u=(\ln2)D_N/(4N)$ is at most $b$, and

~~~math
              h_N(b)\ge h_N(u)\ge N u\ln2-2N^2u^2/D_N\gg D_N .
~~~

For the second estimate fix $w$ with $I_w>0$ and use density $u=I_w$ at width $w$. By (7), $h_w(u)\ge wu/4$. On the other hand the [binary Sauer upper bound at the same link](../2026-12-18/a-tauberian-test-at-the-information-threshold-of-an-ordinary-random-mask.md#what-fixes-the-scale) gives

~~~math
         h_w(u)\le 2D_w(1+\ln(1+wu/D_w)).
~~~

This forces $wu/D_w$ bounded, so $D_N\ge D_w\gg wI_w$.

In particular for $0\le m<w\le N$,

~~~math
            h_w-h_m\ll h_N(b)\sum_{j=m+1}^w j^{-1}.                  \tag{9}
~~~

Thus a fixed fraction of the full entropy accumulated on **any** interval $[w,2w]$ of widths yields $h_N(b)\gg Nb$, even if the entire interval is far shorter than $N$. More generally, if $h_N(b)\le\epsilon Nb$, then $I_w\ll\epsilon Nb/w$ at every prefix. For each fixed $0<\eta<1$ the entropy accumulated from width $\lceil\eta N\rceil$ to $N$ is then $O_\eta(\epsilon Nb)$. The same conclusion holds from $\lceil\eta Nb\rceil$ to $\lceil Nb\rceil$ for $0<\eta<1$.

When $h_N(b)=o(Nb)$, in fact $h_{\lfloor K N b\rfloor}=o(Nb)$ for every fixed $K>0$ with this width at most $N$. To see this use (9) above $\lfloor\eta Nb\rfloor$ and bound the earlier entropy by $\eta Nb\ln 2$. The hypothesis forces $Nb\to\infty$ since even one nonzero step gives $D_N\ge1$. Now let $\eta$ tend to zero. Thus failure of the constant-fraction lower bound requires the entropy to accumulate over a growing range of multiplicative scales between $Nb$ and $N$. The estimates do not rule out this possibility.

## A simultaneous bound on the factors seen by short relations

There is an additional source of entropy at an algebraic unit. The same masked reading pays for the **sum** of the log measures of the factors common to a certain lattice of relations, including their multiplicities. The factors here can include more than the minimal polynomial.

Let $\alpha$ be an algebraic unit with $N$ sites $1,\alpha,\ldots,\alpha^{N-1}$. Keep $h_N,b,D_N$ as above. Choose any positive integers $w,q$ with $q(w-1)<N$. On the $w$ sites at stride $q$ let $\Lambda$ be the lattice of integer relations at $\beta=\alpha^q$. Set $\tau=\ln\sqrt2$. Take a sublattice $M$ of largest rank among those minimizing

~~~math
                 (w-\mathop{\mathrm{rank}} M)\tau+\ln\det M
                        \qquad (M\subseteq\Lambda),
~~~

where $\det$ denotes Euclidean covolume in the span, including $\det 0=1$. Suppose $M\ne0$. Let $F$ be the primitive positive-leading polynomial gcd of its rows, interpreting the coordinates as polynomial coefficients starting at zero. A lattice basis suffices to compute it. Put $d_F=\deg F$, $H_F=\ln M(F)$, where $M(F)$ denotes Mahler measure.

**Corollary.** Uniformly over these progressions,

~~~math
          \boxed{\displaystyle
             h_N(b)\gg D_N\gg d_F+w H_F .}                            \tag{10}
~~~

In the case $M=0$ one has $D_N\gg w$ directly. The same bounds hold at a prime multiplier when the labeled binary partition on all $N$ sites agrees with the one at $\alpha$, using the indicated lattice at the lift.

### One comparison on every mask

For a subset $S$ of the $w$ sites let $B_\beta(S)$ be the minimum of the same objective on the restricted relation lattice, using $|S|$ in place of $w$. Let $B_F(S)$ denote the corresponding quantity using the class of the reading polynomial in $\mathbb Z[T]/(F)$. We claim

~~~math
                           B_\beta(S)=B_F(S)
~~~

for every $S$. Indeed every row vanishes at $\beta$, so the minimal polynomial divides $F$ and the quotient relations are genuine relations at $\beta$. Conversely, the [isometric inclusion of minimizing lattices](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) says that padding the minimizing lattice at $\beta$ on $S$ with zeros puts it inside $M$. Thus every one of its rows is divisible by $F$ over the integers, by Gauss's lemma. This proves equality.

Write $h_\beta(S)$ and $h_F(S)$ for the entropies of fair sums on the given sites in the two groups. By the [binary atom and support comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md),

~~~math
               h_\beta(S)\ge B_\beta(S)/48=B_F(S)/48
                                           \ge h_F(S)/96 .             \tag{11}
~~~

When $M=0$ that same comparison on the full progression gives $h_\beta\ge w\tau/48$ directly, forcing $D_N\gg w$ by the binary Sauer bound.

### Entropy of the polynomial reading

The [outer factor argument](../../research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md) gives $`\ln\det M\ge H_F\mathop{\mathrm{rank}} M`$. In detail, divide each basis row by $F$ and put the integral cofactors into echelon form by unimodular row operations. Replace each factor $T-z$ of $F$ with $|z|<1$ by $1-\bar z T$, preserving the modulus on the circle and hence the Gram matrix of the products by Parseval. The new factor has constant coefficient of magnitude $M(F)$. The pivot minor of the resulting products therefore has magnitude at least $`M(F)^{\mathop{\mathrm{rank}}M}`$. Comparison with the zero lattice gives $H_F\le\tau$. In particular $F$ is monic, since its leading coefficient is a positive integer at most $e^\tau<2$. Its constant coefficient is nonzero by the end-activity argument below and hence has absolute value one by the same measure bound.

Indeed if all rows had zero initial coefficient, dividing them by $T$ would give another minimizing lattice in the same kernel, by invertibility of $\beta$. By uniqueness of the largest-rank minimizer this would preserve the lattice, contradicting the least active position.

Write $G_j$ for the sum of outer products of the first $j$ power columns in the basis of the quotient by $F$. For $j>d_F$, the last-site leverage is

~~~math
                     1-\det G_{j-1}/\det G_j\ge1-e^{-2H_F}.
~~~

The [Gram calculation](../2026-12-18/a-gram-determinant-upper-bound-on-the-first-bit-loss.md#the-two-gram-matrices) only needs monic division. In fact the square root of the determinant ratio $\det G_j/\det G_{j-1}$ is the minimum coefficient norm of a real monic multiple of $F$ of degree $j-1$, at least $M(F)$ by Jensen and Parseval. For $j\le d_F$ the reading is injective. Hence the [endpoint regression bound (8)](a-finite-gram-lower-bound-for-entropy-gained-at-every-stride.md#application-at-a-stride) gives every entropy increment in the polynomial reading at least $(1-e^{-2H_F})/2\gg H_F$. The first $d_F$ increments are $\ln2$.

Apply (7) at density $u=H_F$ if $H_F>0$. The expected entropy of the quotient reading is $\gg wH_F$ and (11) transfers that lower bound to the progression at $\beta$. The binary Sauer bound used in (8) then forces $D_N\gg wH_F$. Applying (11) to the first $d_F$ positions similarly gives $D_N\gg d_F$, proving (10).

In particular when $w=N$ and the auxiliary log measure is comparable to $b$, the desired constant fraction of the full entropy survives retention $b$. A small log measure for the entire gcd is still possible in these estimates. The argument does not exclude the case where the Gram excess dominates.
