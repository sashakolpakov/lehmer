# From returning lists to the size of a subset fiber

Take a nontorsion algebraic unit $\beta$ with $H=\ln M(\beta)\to0$. Use $n$ positions and $r\sim K nH^2$ with $`K>0`$ fixed and $r\to\infty$. Define

~~~math
      L=\ln(1/H),\qquad
      g=\max_{z\text{ conjugate of }\beta}\ln|z|,
      \qquad \ell=\ln(1/g),\qquad T=2L-\ell=\ln(g/H^2).
~~~

Let $A$ be a uniform $r$-subset of $[0,n)$, let $B(A)$ be the number of $r$-subsets with its sum of powers, and write $`B_j(A)`$ for those obtained by removing and replacing $j$ elements. Under the **pair law** choose an ordered pair $(A,A')$ of equal-sum $r$-subsets uniformly, and put $`J=|A\setminus A'|`$.

**Theorem.** Suppose $\ell/L\to\tau$ with $`1\le\tau<2`$ and put $\rho=(2-\tau)^2/\tau$. Then the following statements hold.

* For every fixed $`1<p<2`$ there is $`\delta>0`$ such that $\ln\mathbb E B(A)^{p-1}\ll rH^\delta$ under the uniform subset law.
* Under the pair law, for every $`\epsilon>0`$,

~~~math
       \boxed{\displaystyle
        \rho J L-\epsilon rL \le \ln B(A)\le J L+\epsilon rL}          \tag{1}
~~~

except on an event of probability $`\exp(-\Omega_\epsilon(rL))`$.

* If $`K>1/4`$ and $D\ln(20n)=o(r)$ for the degree $D$, then for $\mu=1/(4K)$,

~~~math
 \boxed{\displaystyle
       \Pr_{\rm pair}\left(\ln B(A)\le(\rho(1-\mu)-\epsilon)rL\right)
                                  \le \exp(-\Omega_\epsilon(r)).}      \tag{2}
~~~

Constants may also depend on $K,\tau,p$ as appropriate. For $\tau=1$ this identifies the normalized log size with the fraction changed up to a vanishing error in probability, without any tightness condition on the log masses. For $`1<\tau<2`$ the largest expanding log can be smaller than the total by a power of $H$. For instance $g=H^{3/2+o(1)}$ gives $\rho=1/6$.

The [earlier estimate (3)](the-size-of-a-fiber-seen-from-a-collision.md#the-two-laws-on-subsets) for fixed $`p<2`$ here used $\ell\sim L$. We also obtain [a moving range](#a-moving-range-approaching-the-square-of-the-log-measure) where $\ell/L$ can tend to two and [a description of pairwise intersections](#a-common-set-of-positions-in-a-typical-collision-class) when $\ell/L$ tends to one. In the latter case, if $D\ln(20n)\le r$, [almost every class near the square-root rank](#the-majority-sets-at-the-square-root-rank) has a set of $r/2+o(r)$ positions accounting for almost all of the intersection. The results hold for the same subset counts on any prime reduction preserving their equalities, in particular on the [arbitrarily long reductions](where-the-gaussian-moments-must-break-down.md#the-two-parts-of-the-list).

## Removing repeated positions

This step requires **no assumption on $g$**. Let $`M_r`$ count ordered pairs of equal-sum lists of length $r$ with repetitions allowed, and $`C_r`$ count ordered pairs of equal-sum $r$-subsets. Uniformly for $r\asymp nH^2$ with $r\to\infty$,

~~~math
          \boxed{\displaystyle
             0\le\ln\frac{M_r}{(r!)^2 C_r}
                       \le O(rH)+O(e^{-r}).}                          \tag{3}
~~~

Thus the cost of requiring distinct positions on both sides is subexponential at speed $r$, even above the transition.

For a Haar character $\chi$ put $`X_j=\sum_{i<n}\chi(\beta^i)^j`$, and let $`E_s`$ be the elementary symmetric polynomial of degree $s$ in these $n$ values at $j=1$. Thus $`\|E_s\|_2^2=C_s`$ and $`\|X_1^r\|_2^2=M_r`$. By the [quadratic exponential moment estimate (1)](quadratic-exponential-moments-by-reinserting-pairs.md) and four choices of phase,

~~~math
     \Pr(|X_2|>B nH)\le 4\exp(C nH^2-c B nH^2).
~~~

For each phase, expansion of the exponential and taking absolute values of the Fourier coefficients bounds the integral by its value at phase zero. Here $`X_2`$ has the law of $`X_1`$ by injectivity of doubling on the label group. Also $`M_{2r}\le (nH)^{4r}\exp(O(r))`$. Indeed bound the $4r$-th moment of the real parts at the four phases by their exponential moments at $`c_0 H`$ with sufficiently small $`c_0`$ and $`(4r)!/(c_0 H)^{4r}`$. Use $`M_r\ge(n)_r r!\ge (nH)^{2r}\exp(-O(r))`$, with $`(n)_r`$ the falling factorial. Cauchy–Schwarz now gives

~~~math
         \mathbb E\left[|X_1|^{2r}{\bf1}_{|X_2|>B nH}\right]
                           \le e^{-r} M_r
~~~

for a sufficiently large fixed $B$.

Use the formal identity

~~~math
      \exp(uX_1)=\left(\sum_{s=0}^n E_s u^s\right)
                  \exp\left(\sum_{j\ge2}\frac{(-1)^j u^j X_j}{j}\right).
~~~

On $`|X_2|\le B nH`$ the absolute coefficients of the last factor are bounded by those of

~~~math
                 G(u)=\exp\left(B nH u^2/2+n\sum_{j\ge3}u^j/j\right).
~~~

For $0\le k\le r$, adding $k$ fresh common positions to both subsets gives

~~~math
            C_{r-k}\binom{n-2r}{k}\le C_r\binom rk .
~~~

Indeed the common positions to delete can be selected in at most $\binom rk$ ways. Hence $`\sqrt{C_{r-k}}\le v^k\sqrt{C_r}`$ for $v=\sqrt{r/(n-2r)}=O(H)$. Extract coefficient $r$ on the good event and apply the triangle inequality in $L^2$ to obtain

~~~math
        \sqrt{1-e^{-r}}\,\sqrt{M_r}/r!
                    \le \sum_{k=0}^r\sqrt{C_{r-k}}\,[u^k]G(u)
                    \le \sqrt{C_r}\,G(v).
~~~

Since $\ln G(v)=O(nH^3)$ this proves (3). The other inequality follows by ordering both subsets.

If $`K>1/4`$ and $D\ln(20n)=o(r)$, the [matching estimate (5)](where-the-gaussian-moments-must-break-down.md#a-quarter-of-the-positions-at-the-specified-order) therefore gives for $`\mu<b\le1`$,

~~~math
     \Pr_{\rm pair}(J\le (1-b)r)
              \le\exp\{-r[b\ln(b/\mu)-b+\mu+o(1)]\}.                 \tag{4}
~~~

The list proof uses only the unit, the stated width bound and $r\sim K nH^2$ for its ratio estimate. Upon conditioning both lists to have distinct positions the maximum number of disjoint identical matches becomes $r-J$, with a constant $(r!)^2$ choices of orderings. The same conditioning transfers the [estimate for all short primitive pieces (8)](where-the-gaussian-moments-must-break-down.md#even-allowing-many-short-relations) using $H$ in the cutoff.

## Two bounds for the same weighted sum

Write $\mathbb E$ for the original uniform subset law. The [return and prescribed-target estimates (5)–(6)](the-size-of-a-fiber-seen-from-a-collision.md#separating-the-number-of-changed-sites), which follow from the quadratic estimate at an absolute multiple of $H$, imply uniformly for $0\le j\le r$,

~~~math
      \ln\mathbb E B_j\le C j+C r H,\qquad
                \max_A B_j(A)\le\exp(jL+C r).                          \tag{5}
~~~

In the first inequality use $`(r)_j/(n-r)^j\le(C H^2)^j`$ and $nH^3=O(rH)$. We interpret the log of zero as $-\infty$.

For the upper bound in (1) condition under the pair law on $A$. The probability of $J=j$ is $`B_j(A)/B(A)`$. Thus the chance that $`\ln B(A)>J L+\epsilon rL`$ is at most $(r+1)\exp(Cr-\epsilon rL)$, without a condition on $g$.

For the opposite direction use the [chain costs and Hölder bounds (7), (12) and (13)](the-size-of-a-fiber-seen-from-a-collision.md#describing-one-side-of-a-signed-return). We explain why their use here does not require $\ell\sim L$. For $`b>0`$ the cost $`D_b(U)`$ of a set of positions pays $b$ per chain plus a multiple of $g$ times its span, and allows a bounded list of exceptional patterns. Let $`D_j(A)`$ be the minimum cost of a $j$-subset of $A$. For fixed $`\lambda>0`$, $`0<\kappa<1`$ with $\lambda b\le\kappa\ell$, the proof of the chain estimates uses only $g\to0$ and gives

~~~math
   \begin{aligned}
        \ln\mathbb E e^{-D_j}
                 &\le j(\ell-2L+C)+C n g e^{-b},
        \\ \ln\mathbb E B_j e^{\lambda D_j}
                 &\le j(2\ell-2L+C)+C n g^{2+\nu}
   \end{aligned}                                                       \tag{6}
~~~

for some $`\nu>0`$. In particular the factor $-2L+O(1)$ comes just from $\ln(r/n)$. For $`0<q<1`$ and $v=(1-q)/\lambda\le q$,

~~~math
      \mathbb E B_j^q\le
           (\mathbb E B_j)^{q-v}
           (\mathbb E B_j e^{\lambda D_j})^v
           (\mathbb E e^{-D_j})^{1-q}.                                \tag{7}
~~~

We keep the estimate at scale $H$ from (5) in the first factor. Paying for the full first moment at scale $g$ would lose the saving.

Choose $b=T+\epsilon' L$ for small fixed $`\epsilon'>0`$ and $\lambda$ just below $\tau/(2-\tau+\epsilon')$, so that (6) holds for some fixed $`\kappa<1`$ eventually. Then $ng e^{-b}=O(r H^{\epsilon'})$ and $n g^{2+\nu}=O(r H^\nu)$. The coefficient of $jL$ in the upper bound from (5)–(7) tends to

~~~math
      -(1-q)\left(2-\tau-\frac{2(\tau-1)}{\lambda}\right).
~~~

As $\epsilon'\downarrow0$ and $\lambda\to\tau/(2-\tau)$ the bracket tends to $\rho$. Hence for every $`0<\eta<\rho`$, choose the constants and then $`q<1`$ sufficiently close to one. For some $`\delta_0>0`$ we have

~~~math
        \ln\mathbb E B_j^q\le
                  -(1-q)(\rho-\eta) j L+O(r H^{\delta_0}).            \tag{8}
~~~

Summing the geometric bounds and using $`B^q\le\sum_j B_j^q`$ proves the first assertion, decreasing $`\delta_0`$ as needed. Smaller positive exponents also follow by monotonicity. On the event $J=j$ and $\ln B\le (\rho j-\epsilon r)L$, the pair probability is bounded by

~~~math
    \frac{\mathbb E[B_j {\bf1}_{B\le\exp((\rho j-\epsilon r)L)}]}
         {\mathbb E B}
         \le \exp((1-q)(\rho j-\epsilon r)L)\,\mathbb E B_j^q
~~~

since $`B_j\le B`$ and $\mathbb E B\ge1$. Apply (8) with $`\eta<\epsilon/2`$ and sum over $j$. This proves (1). Combining it with (4) proves (2).

## A moving range approaching the square of the log measure

Suppose now that $T=o(L)$ but $T/\sqrt L\to\infty$. In particular $\ell/L\to2$. For every fixed $`1<p<2`$ we still have

~~~math
       \boxed{\displaystyle
            \ln\mathbb E B(A)^{p-1}
                     \ll_{p,K} r\exp(-c_p T^2/L)}                     \tag{9}
~~~

for some $`c_p>0`$. When $`K>1/4`$ and $D\ln(20n)=o(r)$, for some $`c_K>0`$,

~~~math
        \Pr_{\rm pair}\left(\ln B(A)< c_K r T^2/L\right)
                                      \le\exp(-\Omega_K(r)).          \tag{10}
~~~

We check the constants when the chain parameter grows. Put

~~~math
       W=2T/3,\qquad
       b=T-\ln(\ell/T)+T^2/(20L),\qquad
       \lambda=(\ell-W)/b .
~~~

Then $b\sim T$, $\lambda\sim\ell/T\to\infty$. Use just chains, with no exceptional patterns, at cost $b$ per start and $g/(16\lambda)$ per unit span. The first line of (6) is replaced by

~~~math
          \ln\mathbb E e^{-D_j}\le
                j(-T+\ln\lambda+C)+C n(g/\lambda)e^{-b}.              \tag{11}
~~~

Indeed in the [chain sum](the-size-of-a-fiber-seen-from-a-collision.md#describing-one-side-of-a-signed-return) use site weight $c g/\lambda$ for a sufficiently small absolute $c$. The geometric series is bounded uniformly because the sum of $e^{-g d/(16\lambda)}$ over positive integer gaps $d$ is at most $16\lambda/g$. Thus $n(g/\lambda)e^{-b}\ll r\exp(-T^2/(20L))$.

For the other estimate use site weight $c g$ and the [primitive tree bounds (8)–(11)](the-size-of-a-fiber-seen-from-a-collision.md#a-tree-using-one-conjugate). The span cost after multiplication by $\lambda$ uses exactly exponent $1/16$ on the gaps, so all constants there are absolute. For $k$ leaves and $d$ internal vertices the sum over primitive returns up to translation with this site weight and the exponential of $\lambda$ times the cost is at most

~~~math
                         (Cc)^k g e^{-W d} .
~~~

For $d\ge2$ this sums to $O(g e^{-2W})=O(H^2 e^{-T/3})$. When $d=1$ and $`k>\ell`$, take $c$ small enough that the geometric tail is $O(g^2)$. For $d=1$ and $k\le\ell$, use Cauchy–Schwarz between the rank-one count $`(2k)^{C_2 k}`$ and the squared gap weight, at exponent $1/8$. The resulting estimate, including site and start factors, is

~~~math
              (Cc)^k (2k)^{C_2 k/2} g^{k/2}e^{-W}.
~~~

There are no primitive signed returns on fewer than three distinct sites. Since $`(2k)^{C_2 k/2}\le g^{-k/16}`$ in the stated range eventually, this contribution sums to $O(g^{21/16})$. This too is $O(H^2 e^{-T/3})$, since $\ell\sim2L$ and $T=o(L)$. Decomposing into primitive pieces exactly as for (6), we obtain

~~~math
            \ln\mathbb E B_j e^{\lambda D_j}
                       \le j(2\ell-2L+C)+O(r e^{-T/3}).              \tag{12}
~~~

Use (5), (11) and (12) in (7) with $q=p-1$. Apart from $`O_{p,K}(1)`$, the coefficient of $j$ is

~~~math
 \begin{aligned}
 (1-q)\left(-T+\ln\lambda+\frac{\ell-T}{\lambda}\right)
       &=(1-q)\left(-T+\ln\lambda+b
                          -\frac{(T-W)b}{\ell-W}\right)
       \\ &=(1-q)\left(\frac1{20}-\frac16+o(1)\right)\frac{T^2}{L}.
 \end{aligned}
~~~

Here $2\ell-2L=\ell-T$ and $\ln\lambda=\ln(\ell/T)+o(1)$. The assumption $T^2/L\to\infty$ absorbs bounded losses. Thus

~~~math
          \ln\mathbb E B_j^q\le
                 -\frac{1-q}{12}\,j\,T^2/L
                      +O_{p,K}\left(r e^{-T^2/(20L)}\right) .
~~~

Summing the geometric bounds proves (9). For (10) take $q=1/2$ and apply (4) with $b=(1+\mu)/2$ there. Except with exponentially small probability $J\ge (1-\mu)r/2$. On this range use the same change of measure as after (8) with $\ln B\le (1-\mu)r T^2/(48L)$. This proves (10).

The argument still requires a lower bound on the largest expanding log for the fractional moment savings. The unconditional comparison (3) and the common-position bound (4) do not give the missing upper bound on a ranked class size.

## A common set of positions in a typical collision class

Suppose $\ell=L+o(L)$, and set $E=1+\ell-L=1+\ln(H/g)$. We do not require tightness or the degree condition. Choose a class $\mathcal F$ by first sampling a uniform ordered collision. Thus its probability is proportional to $`|\mathcal F|^2`$. Write $`p_i`$ for the fraction of its members containing $i$, and put

~~~math
             C=\{i:p_i>1/2\},\qquad
             j_0=\sum_i p_i(1-p_i).
~~~

With probability at least $1-e^{-r}$ over classes, the following conclusions hold with constants depending only on $K$.

~~~math
 \boxed{\begin{aligned}
     \left|\ln|\mathcal F|-(r-|C|)L\right|&\ll r E,
     \\ \sum_{i\in C}(1-p_i)+\sum_{i\notin C}p_i^2&\ll r E/L,
     \\ \mathbb E\left[|(A\cap A')\mathbin{\triangle} C|
                           \,\middle|\,\mathcal F\right]&\ll r E/L .
 \end{aligned}}                                                       \tag{13}
~~~

In other words, the intersection of two random members differs in $o(r)$ positions on average from a set determined by their sum. When $g\gg H$ the average error is $O(r/L)$. The class can still be exponentially large. No assertion is made that all its members contain the same fixed positions.

To prove this use $b=L$, $\lambda=1/2$, $\kappa=3/4$ in (6) and $q=3/4$ in (7). We have $ng e^{-b}\ll r$ and $2\ell-2L\le2E$, so

~~~math
                   \ln\mathbb E B_j^q\le -(1-q) j L+C_K rE .
~~~

Under the pair law this gives

~~~math
 \begin{aligned}
   \mathbb E_{\rm pair}\exp\big((1-q)(JL-\ln B)\big)
       &=\frac{\sum_j e^{(1-q)jL}\mathbb E[B_j B^{q-1}]}{\mathbb E B}
                            \le e^{C'_K rE},
   \\ \mathbb E_{\rm pair}\exp(\ln B-JL)
       &\le \sum_j e^{-jL}\max_A B_j(A)\le e^{C'_K r}.
 \end{aligned}
~~~

The first line uses $`B_j B^{q-1}\le B_j^q`$. The second follows by conditioning on $A$ and applying (5). Given the class, the two subsets are independent uniform members, so $`\mathbb E[J\mid\mathcal F]=j_0`$. Jensen's inequality and the exponential Markov bound now give, outside class probability at most $e^{-r}$,

~~~math
                   \left|\ln|\mathcal F|-j_0 L\right|\ll r E .         \tag{14}
~~~

Fix such a class. Reveal the membership bits at the positions $`U=\{i:p_i\ge1/L\}`$. Given those bits, the remaining set has prescribed sum and prescribed size $k$. There are at most $`\exp(k(L+C_K)+C_K r)`$ possibilities, by the prescribed-target proof of (6) in [the fiber estimate](the-size-of-a-fiber-seen-from-a-collision.md#separating-the-number-of-changed-sites). This bound also follows directly from the signed return series at $cH$ by retaining just the positive words at the required target. The entropy chain rule applied to a uniform class member gives, with $`h_2`$ the binary entropy in nats,

~~~math
           \ln|\mathcal F|\le \sum_{i\in U} h_2(p_i)
                          +L\sum_{i\notin U}p_i +O_K(r).
~~~

For $p\ge1/L$ we have $`h_2(p)\le (L/2)p(1-p)+O(p)`$ for large $L$. Indeed for $p\le1/2$ use $`h_2(p)\le p\ln(e/p)\le p\ln(eL)`$, and above $1/2$ use the bound $\ln2$. Subtract (14) and use $`\sum_{i\notin U}p_i^2\le r/L`$ to obtain

~~~math
                    \sum_{i\in U} p_i(1-p_i)\ll r E/L .
~~~

On $C$ this bounds half the expected missing positions. On $U\setminus C$ it bounds the sum of $`p_i^2`$. This gives the second line of (13). The first follows from (14) and $`|j_0-(r-|C|)|\le 2\sum_{i\in C}(1-p_i)+\sum_{i\notin C}p_i^2`$. For the third use the conditional probability $`p_i^2`$ of common membership and $`1-p_i^2\le2(1-p_i)`$.

## The majority sets at the square-root rank

Keep $\ell=L+o(L)$ and assume $D\ln(20n)\le r$. Write $N=\binom nr$ and list the classes in decreasing order of size, with arbitrary tie breaking. Let $i$ be any integer with $2i$ at most the number of classes. Consider the $i$ classes of ranks $i$ through $2i-1$.

All but a fraction at most $e^{-r}$ of this band satisfy (13), with adjusted constants. In particular, for these classes,

~~~math
            \boxed{\displaystyle
                    \left||C|-\frac{\ln i}{2L}\right|
                                    \ll_K r E/L .}                    \tag{15}
~~~

Furthermore any one specified set $C$ occurs for at most $`\exp(O_K(rE))`$ of the classes satisfying (13) in the band. Thus there are at least $`i\exp(-O_K(rE))`$ distinct majority sets. At $i=\lceil\sqrt N\rceil$ the band exists for large inputs and the size in (15) is $`r/2+O_K(rE/L)`$. This describes a band of ranks and leaves open the possibility of exceptions at any one prescribed rank.

Indeed the [rank bounds (1)](the-ranked-sizes-of-equal-sum-classes.md#an-inverse-square-root-over-the-full-range-of-ranks) at the matching size give

~~~math
           \ln|\mathcal F|=\tfrac12\ln(N/i)+O_K(r)
                        =rL-\tfrac12\ln i+O_K(r)
~~~

throughout the band, as well as at least $`N e^{-O_K(r)}`$ classes overall. The probability of each such class under the pair law is at least $`e^{-C_K r}/i`$, since the total count of ordered pairs is $`N\mathbb E B\le N e^{O_K(r)}`$ by (5). In the proof of (14) the exceptional probability can be made at most $`e^{-(C_K+2)r}`$ by increasing its constant. This proves the assertion on the exceptional fraction simultaneously for all bands, and comparing the last display with (13) gives (15).

For a fixed $C$ of size $h$, each class satisfying (13) has at least half its ordered pairs with intersection $P$ satisfying $`|P\mathbin{\triangle} C|\le C'_K rE/L`$, by Markov's inequality. There are at most $`\exp(O_K(rE))`$ possible $P$. Indeed for $`s=\lfloor C'_K rE/L\rfloor\ge1`$ the log of the sum of the first $s+1$ binomial coefficients is at most $`s\ln(\mathrm e n/s)=O_K(rE)`$, using $`\ln(n/r)=2L+O_K(1)`$ and $s\ln(r/s)=O(r)$. For $s=0$ there is only one choice.

Given $P$, the two remaining sets are disjoint and have the same sum. The [signed return bound (6)](the-size-of-a-fiber-seen-from-a-collision.md#separating-the-number-of-changed-sites) gives at most

~~~math
           \exp\left(2(r-|P|)L+O_K(r)\right)
                     \le \exp\left(2(r-h)L+O_K(rE)\right)
~~~

such ordered pairs. Each class contributes at least $`\exp(2(r-h)L-O_K(rE))`$ counted pairs by (13), and the pair sets for different classes are disjoint. Division proves the claimed bound on the number of classes per majority set.
