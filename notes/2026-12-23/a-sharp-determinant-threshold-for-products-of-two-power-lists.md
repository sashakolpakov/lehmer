# A sharp determinant threshold for products of two power lists

## The transition

Let $\alpha$ vary through nontorsion algebraic units with degree $d$ and $H=\ln M(\alpha)\to0$. At **any** prime $p$ with a root $x$ of the minimal polynomial, put $P=\ln p$. Assume

~~~math
                   d\ln(2P/H)=o(P),\qquad L=\lfloor P/H\rfloor.
~~~

No prime or root is removed within this range. The theorem characterizes a necessary regime if the ordinary growth bound fails. For instance, given a sequence of units with $H\to0$, one can take arbitrarily large reducing primes for each unit by the [prime realization argument](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#one-prime-for-both-readings).

Take $`I,J\subseteq\{0,\ldots,L-1\}`$. For $\xi\ne0\bmod p$ take **any** real matrix $M$ with rows and columns on these sets satisfying

~~~math
                 M_{ij}\equiv \xi x^{i+j}/p\pmod1 .
~~~

One can independently choose the integer part of each entry. Write

~~~math
    \Phi_\lambda(M)=\tfrac12\ln\det(I_{\rm row}+\lambda H^2MM^{\mathsf T})
            =\tfrac12\sum_l\ln(1+\lambda H^2\sigma_l(M)^2)
~~~

for $\lambda>0$, where $`I_{\rm row}`$ is the identity on the rows and $`\sigma_l`$ are singular values.

**Theorem.** For every fixed $\lambda>0$, uniformly in both sets, $\xi$ and all representatives,

~~~math
    \boxed{\displaystyle
      \Phi_\lambda(M)\ge \big(H(|I|+|J|)-P\big)_+-o(P).}               \tag{1}
~~~

This includes sets selected after the frequency is known. The same bound holds with $x^i y^j$ in place of $x^{i+j}$ for roots $x,y$ of the same polynomial at $p$.

For consecutive sets $I=[m]$, $J=[n]$ with $`[v]=\{0,\ldots,v-1\}`$ and the same root on both sides, we have

~~~math
    \boxed{\displaystyle
     \min_{\xi\ne0,\ M}\Phi_\lambda(M)
                =\big((m+n)H-P\big)_++o(P).}                          \tag{2}
~~~

The upper bound uses a Hankel matrix of rank at most $d$. A single choice works at every fixed $\lambda>0$. If $(m+n)H\le(1-\epsilon)P$ for fixed $\epsilon>0$, that matrix has $`\Phi_\lambda(M)=o(1)`$. All conclusions allow independent translations of the two position intervals, since these change the frequency by an invertible factor.

The earlier [determinant bound at every frequency](a-determinant-bound-for-two-binary-sums-at-every-frequency.md#an-inequality-at-every-prime) uses an absolute constant multiplying $MM^{\mathsf T}$. The coefficient in (1) can be **any fixed positive multiple of $H^2$**. The proof exploits the different roles of the two lists. On the first we can make the mean of a binary digit arbitrarily small compared with $H$ by choosing a small fixed factor. On the second we use a random sample and a nonnegative trigonometric polynomial.

## A finite inequality with arbitrary input covariance

Let $`a_i,b_j`$ be elements of the prime cycle and $`M_{ij}\equiv\xi a_i b_j/p\bmod1`$ for nonzero $\xi$. Let $X$ be any integer vector on the rows with finite second moment and covariance $K$. Write $`U=\sum_i X_i a_i`$. On a subset $T$ of the columns let $`V_T`$ be the sum of the $`b_j`$ with independent fair binary coefficients. Write $`D(V_T)=-\ln\Pr(V_T=V_T')`$ with an independent copy, and $\mathsf H$ for Shannon entropy in nats.

For $`0<\sigma<1/2`$ and $Z$ a centered normal of variance $\sigma^2$ put

~~~math
        e(\sigma)=\ln2-\mathbb E\ln(1+(1-\sigma)\cos(2\pi Z)).
~~~

Then $0\le e(\sigma)=o(1)$ as $\sigma\downarrow0$, by restricting first to $`|Z|\le\sqrt\sigma`$ and using the lower bound $\ln\sigma$ elsewhere with the normal tail. For the submatrix $`M_T`$ on $T$,

~~~math
 \boxed{\displaystyle
   \mathsf H(U)+D(V_T)-P-|T|e(\sigma)
        \le \tfrac12\ln\det(I+\sigma^{-2}M_T^{\mathsf T} K M_T).}      \tag{3}
~~~

Observe $`W=M_T^{\mathsf T}X+Z_T`$ with independent copies of $Z$ independent of $X$. For any observed $w$ the product

~~~math
       f_w(u)=\prod_{j\in T}
           (1+(1-\sigma)\cos(2\pi(\xi u b_j/p-w_j)))
~~~

has average under the uniform law on the prime cycle at most $`2^{|T|}\exp(-D(V_T))`$. Indeed expand. The uniform average keeps only signed relations on the columns. Replacing all phases by one and $1-\sigma$ by one bounds the sum by the average of $`\prod_j(1+\cos(2\pi \xi u b_j/p))`$. Each factor is twice the squared absolute characteristic function of the corresponding fair bit. Orthogonality proves the claimed value.

Compare the law of $U$ given $W=w$ to the probability proportional to $`f_w`$ by nonnegativity of relative entropy, then average over $w$. Since the phases at $(U,W)$ equal the noises up to sign modulo one,

~~~math
        P-\mathsf H(U\mid W)
          \ge \mathbb E\ln f_W(U)-|T|\ln2 +D(V_T)
          = D(V_T)-|T|e(\sigma).
~~~

Finally the mutual information of $U,W$ is bounded by that of $X,W$. The latter is the differential entropy of $W$ minus that of $`Z_T`$. At fixed covariance the centered Gaussian after translation maximizes differential entropy, again by nonnegative relative entropy. This gives (3).

## Choosing the two laws

Two words on $[L]$ that agree upon reduction at $x$ agree at $\alpha$ up to a fiber of size $\exp(o(P))$ on the set of distinct algebraic readings. Indeed all readings are in the embedding box of radii $`L\max(1,|\tau\alpha|)^L`$ at the embeddings $\tau$. Differences of distinct readings with a common reduction have absolute norm at least $p$, since multiplication by the difference maps $\mathbb Z[\alpha]$ into the reduction ideal of index $p$. Divide by the indicated radii. The maximum distance in real coordinates, using both coordinates at each complex pair, is at least

~~~math
               \frac{\exp((P-LH)/d)}{2L}\ge\frac1{2L}.
~~~

Packing in the normalized box gives the bound. Thus reduction costs at most $o(P)$ in either Shannon or collision entropy, by conditioning or Cauchy–Schwarz on each fiber. This is uniform over all subsets and laws of binary words.

It suffices to prove (1) along sequences with $`H|I|/P,H|J|/P`$ tending to strictly positive limits. If one limit is zero the right side is at most $o(P)$. Choose independent binary row digits with mean $\theta H$ for any fixed $\theta>0$. By [sparse Shannon entropy (1)](../2026-12-19/sparse-shannon-entropy-in-every-set-of-prime-cycle-powers.md#statement) at the unit and the preceding packing bound,

~~~math
              \mathsf H(U)\ge |I|H-o(P),\qquad K\preceq\theta H I_{\rm row}.
~~~

Take a uniform $k$-subset $T$ of $J$, with $`k=\lfloor |J|H/\ln2\rfloor`$. By the [largest fiber theorem (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) at the unit, the negative log of the largest atom before reduction is at least $`|J|H-o(P)`$ in probability. This lower bounds collision entropy as well. Hence $`\mathbb E_T D(V_T)\ge |J|H-o(P)`$ after reduction at any root.

In (3) replace $K$ by its scalar upper bound and move the determinant to the row space by the equality of nonzero squared singular values. Since $`\mathbb E_T M_T M_T^{\mathsf T}=(k/|J|)MM^{\mathsf T}`$, concavity of log determinant gives

~~~math
   (|I|+|J|)H-P-k e(\sigma)-o(P)
       \le\tfrac12\ln\det\left(I_{\rm row}+
            \frac{\theta H^2}{\sigma^2\ln2}MM^{\mathsf T}\right).
~~~

Set $\theta=\lambda\sigma^2\ln2$. Take the limit with $\sigma$ fixed first, then let $\sigma$ decrease to zero, using $k\le P/\ln2$. This proves (1), including uniformity by the subsequence argument. There is no assertion for an arbitrary $\lambda$ tending to zero with the input.

## Constructing a lift of small rank

We give the upper bound in a form valid also at a fixed unit as $p\to\infty$. Assume $m,n\ge1$ and $d\ln(2d)+dH=o(P)$. Write $r=m+n$, and $\Delta$ for the absolute discriminant of the power basis of $O=\mathbb Z[\alpha]$. Hadamard on the Vandermonde matrix gives

~~~math
                 \ln\Delta\le d\ln d+2(d-1)H=o(P).
~~~

Use one real coordinate per real embedding and one complex coordinate per conjugate pair. Write $O^\vee$ for the trace dual. The trace map $`v\mapsto(\mathrm{Tr}(v\alpha^i))_{0\le i<d}`$ has absolute real determinant $`2^{r_2}\sqrt\Delta`$, with $`r_2`$ the number of complex pairs, by taking real and imaginary parts in the Vandermonde matrix. Thus $O^\vee$ has covolume $`2^{-r_2}/\sqrt\Delta`$. The kernel ideal $\mathfrak p$ of reduction at $x$ has index $p$, so $\mathfrak p^\vee$ has covolume $`2^{-r_2}/(p\sqrt\Delta)`$.

Put $B=2\exp((rH-P)/d)$ and take the symmetric convex box with radii

~~~math
                    B\max(1,|\tau\alpha|)^{-r},
~~~

using disks at complex embeddings. The box scaled by $1/2$ has volume $`2^{r_1}\pi^{r_2}/p`$ with $`r_1`$ the number of real embeddings. This exceeds the covolume of $\mathfrak p^\vee$. Two points of the smaller box agree modulo that lattice, giving a nonzero $v\in\mathfrak p^\vee$ in the original box. This $v$ cannot lie in $O^\vee$. Otherwise $vO\subseteq O^\vee$ gives $`|N(v)|\ge1/\Delta`$ by covolumes, while the box gives $`|N(v)|\le2^d/p<1/\Delta`$.

Consequently $`\mathrm{Tr}(v\,\cdot)`$ modulo one induces a nonzero character on $O/\mathfrak p$. For the corresponding $\xi$ the matrix

~~~math
              M_{ij}=\mathrm{Tr}(v\alpha^{i+j})
~~~

has the required residues. Its rank is at most $d$ by expansion into embedding products, and every entry has magnitude at most $d B$. For any fixed $u>0$,

~~~math
       \tfrac12\ln\det(I_{\rm row}+u MM^{\mathsf T})
          \le \tfrac d2\ln(1+u m n d^2 B^2).                           \tag{4}
~~~

For $m,n\le L$ the right side is at most $`(rH-P)_++o(P)`$ since $d\ln(2L)=o(P)$. This proves (2) by taking $u=1$ for the upper bound once $\lambda H^2\le1$. For $rH\le(1-\epsilon)P$ the factor $e^{-2\epsilon P/d}$ beats every fixed power of $dL$, giving $o(1)$. Empty sets need no construction.

## Which singular values carry the determinant

Let $`u_l=H\sigma_l(M)`$, and assume $`((|I|+|J|)H-P)/P\to c>0`$. For every choice of matrices in (1),

~~~math
       \boxed{\displaystyle
         \frac1P\sum_l u_l^\nu\longrightarrow\infty
                        \quad(0<\nu\le2).}                            \tag{5}
~~~

Indeed $`\ln(1+y)\le C_\nu y^{\nu/2}`$ gives a limit inferior at least $`2c/(C_\nu\lambda^{\nu/2})`$ at each fixed $\lambda>0$. In particular, taking the centered lifts gives

~~~math
        \frac{H^2}{P}\sum_{i\in I,j\in J}
                   \|\xi x^{i+j}/p\|_{\mathbb R/\mathbb Z}^2
                       \longrightarrow\infty
~~~

uniformly. The bound continues to hold after discarding any $O(P/H^2)$ individual entries, since their total normalized contribution is bounded.

For a sequence attaining $`\Phi_1(M)=(c+o(1))P`$, as available for intervals by (2), one has instead the following restriction on bounded singular values:

~~~math
     \boxed{\displaystyle
        \sum_l\min(1,u_l^2)=o(P),\qquad
        \tfrac12\sum_{u_l>A}\ln(1+u_l^2)=(c+o(1))P}                  \tag{6}
~~~

for every fixed $A\ge1$. Indeed $`\Phi_1-\Phi_{1/2}=o(P)`$ by (1). Each difference of the logarithms is at least a constant times $`\min(1,u_l^2)`$. The total contribution up to $A$ is now $o(P)$. Thus $o(P)$ singular values carry the full leading term, and the rescaled matrix is within squared Frobenius error $o(P)$ of a matrix of rank $o(P)$. The simultaneously growing moments in (5) come from large values.

## A finite comparison still needed

The [integer matrix test](an-integer-matrix-test-for-growth-on-prime-cycles.md#one-threshold-for-integer-matrices) asks about a square of side a **fixed** multiple of $\ln p$ at all sufficiently large eligible inputs. The transition here is at total length $\ln p/H$ with $H$ tending to zero. The construction shows precisely why controlling only the large side of this transition does not yet prove uniform growth.
