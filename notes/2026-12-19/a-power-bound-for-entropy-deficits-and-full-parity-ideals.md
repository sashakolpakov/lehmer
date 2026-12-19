# A power bound for entropy deficits and full parity ideals

Small entropy loss on every linear projection implies a power saving in the entropy deficit after convolution over a binary vector space. The estimate holds for random laws with only **averaged** projection bounds. Iterating gives a bound exponential in a power of the number of rows. At the possible finite positive Abel scale of the [short fiber test](an-abel-test-counting-runs-of-missing-short-fibers.md), this gives simultaneous coverage of an **entire ideal** of parity vectors using actual binary changes. The ideal has relative codimension tending to zero.

## The result at the minimizing multiplier

Let $n=2^j$. Use a prime of bit length $4n^2$ and a multiplier $x$ of order at least $4n^2$ minimizing the entropy of the ordinary binary reading on $2n$ consecutive powers. Let $b$ be this entropy in nats divided by $2n$. Use the [unit lift](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence) with minimal polynomial $P$ of degree $d$. Write

~~~math
         G=\mathbb F_2[T]/(\bar P),\qquad N=2n,\qquad
                     L=\lceil j^{5/2}\rceil .
~~~

Start with independent fair binary words on the intervals $[-N-d,-d)$ and $[2d,2d+N)$. Call a polynomial $z\in\mathbb Z[T]$ available if it has degree below $2d-1$, all its coefficients have absolute value at most $L$, and **both** starting readings can be increased by $z(x)$ by replacing the binary words. Include the zero polynomial. In fact the replacements will use only sites below $-d$ and at or above $4d$.

**Theorem.** Suppose $Lb\to0$ along a sequence of these experiments. There is an ideal $K\le G$ determined before sampling any starting words, with

~~~math
 \boxed{\begin{aligned}
         \mathop{\mathrm{codim}} K &\ll Lbd,
         \\ \Pr\big(\{\bar z\bmod\bar P:z\text{ available}\}
                                      \supseteq K\big)
                      &\ge 1-\exp(-c j^{25/24}).
 \end{aligned}}                                                       \tag{1}
~~~

Thus the **same** pair of starts works for every request. The equalities of readings lift to the unit, so the parities are those of the actual displacements in its power basis. If $\bar P$ is irreducible, $K=G$ eventually. The assumption holds for example when $b=O((\ln j/j)^3)$, the rate forced if uniform growth fails and the limsup of the normalized Abel mean in the short fiber test is finite for any test constant. The theorem leaves open whether that regime occurs and whether growth holds.

The earlier [projection estimate](superlinear-projection-size-for-disjoint-binary-changes.md) gives coverage of projections whose log size is a small power above linear in $L$. Here the permitted log size is exponential in a power of $L$. The proof uses a dual version of the four-sample and variational arguments in [Park, Sections 3–8](https://arxiv.org/pdf/2610.38525#page=5). We use deficiencies of projections in place of conditional entropies inside subspaces. A second application to a single law improves the exponent enough for (1).

## A convolution theorem for random laws

For the vector space arguments use **bits**. Write $V$ for a finite binary vector space and $\delta(X)=\dim V-\mathsf H(X)$ for a variable in $V$. If $`U\le V^*`$, write $X_U$ for its evaluations on $U$, with ambient space $`U^*`$. Use finite weighted families $\mathcal P$ of probability laws, drawing an index $I$ by its weight and then a variable $X$ with that law. Define

~~~math
 \begin{aligned}
      F_{\mathcal P}(U)&=\dim U-\mathsf H(X_U\mid I),
      \\ h(\mathcal P)&=F_{\mathcal P}(V^*),
      \\ e(\mathcal P)&=\dim V-\mathsf H(X+Y\mid I,J).
 \end{aligned}
~~~

Here $(Y,J)$ is an independent copy of $(X,I)$. We include all the indices when conditioning. Thus $e$ measures the average deficit of convolutions of independently chosen component laws. We always have $0\le e\le h$.

**Power estimate.** For each $0<a<\log_2(3/2)$ there is $C_a$ such that, uniformly in the dimension and the family,

~~~math
 \boxed{\displaystyle
       F_{\mathcal P}(U)\le\lambda\dim U\quad(U\le V^*)
         \quad\Longrightarrow\quad
                e(\mathcal P)\le C_a\lambda^a h(\mathcal P).}           \tag{2}
~~~

We call the premise the projection bound at $\lambda$. All deficits are nonnegative. If $\lambda=0$ then $h=0$, so take $\lambda>0$.

## Sampling subspaces determined by two indices

Each $F$ is increasing and supermodular, by the entropy chain rule and submodularity. For example the two evaluations on $U,W$ determine the evaluation on $U+W$ and share the one on $U\cap W$. For two fixed laws $X,Y$ sampled independently and $U\subseteq W$,

~~~math
       F_{X+Y}(W)-F_{X+Y}(U)\le F_X(W)-F_X(U).
~~~

Indeed condition further on $Y$ in the entropy of the larger evaluation given the smaller one. Also $F_{X+Y}(U)\le F_Y(U)$.

Let $P_i$ be the component laws in a family with projection bound at $\rho$. For each ordered pair of indices choose $`W(i,l)\le V^*`$. Put $`A=\mathbb E F_{P_i*P_l}(W(i,l))`$ and $B=\mathbb E\dim W(i,l)$, using independent indices. For every positive integer $M$,

~~~math
                    A\le h/M+\rho B(M-1)/2 .                          \tag{3}
~~~

Indeed keep $i$ fixed while drawing successive independent indices $l$. Let $S$ be the span of the already chosen subspaces, initially zero. For the next $W=W(i,l)$ use the preceding inequality at $S\cap W$ and supermodularity to obtain

~~~math
       F_{P_i*P_l}(W)
            \le F_{P_l}(S)+ F_{P_i}(S+W)-F_{P_i}(S).
~~~

After $s$ choices the first term has expectation at most $\rho s B$ since $l$ is fresh. The differences telescope with expected total at most $h$, proving (3).

## Conditioning to preserve the ratio

Let $\mathcal R$ have the laws of $X+Y$ indexed by $(I,J)$, and $\mathcal Q$ the laws of $X$ given $(I,J,X+Y)$ with these data as indices. Put $h=h(\mathcal P)>0$ and $r=e(\mathcal P)/h>0$. Then

~~~math
               h(\mathcal R)=rh,\qquad h(\mathcal Q)=(2-r)h .           \tag{4}
~~~

The second equality uses the entropy chain rule and independence. The family $\mathcal R$ inherits the projection bound of $\mathcal P$.

For $`U\le V^*`$ let $\mathcal P^U$ condition further on $X_U$, translating each fiber by a representative to the space $U^\perp$. Then $h(\mathcal P^U)=h-F_{\mathcal P}(U)$, and for $W\supseteq U$ its deficit on $W/U$ equals $F_{\mathcal P}(W)-F_{\mathcal P}(U)$. The posterior family of $\mathcal P^U$ is $\mathcal Q^U$ up to translations and relabeling. Indeed conditioning on both input evaluations and the sum of the translated inputs is equivalent to knowing $X_U$ and the original sum, in addition to both indices.

Suppose $\mathcal P$ has projection bound at $\lambda$. Choose $U$ maximizing

~~~math
                          F_{\mathcal Q}(U)-2\lambda\dim U.
~~~

Condition at $U$. The new posterior family has projection bound at $2\lambda$ by maximality. The new input family has it as well, since conditioning on a sum can only increase deficits. Also

~~~math
      e(\mathcal P^U)-r h(\mathcal P^U)
             = F_{\mathcal Q}(U)-(2-r)F_{\mathcal P}(U)\ge0
~~~

by (4) and comparison with the zero space. Here $h(\mathcal P^U)>0$, since otherwise $h=F_{\mathcal P}(U)\le\lambda\dim U$ would imply $F_{\mathcal Q}(U)\ge 2h>h(\mathcal Q)$.

Consequently we can begin each step with a family whose ratio is at least the original ratio and with projection bounds at $2\lambda$ on **both** $\mathcal R$ and $\mathcal Q$. In the next calculations $r,h$ refer to this new input family.

## Four samples

Use four independent indexed variables $X_i$ as above. Denote the full index tuple by $T$ and put

~~~math
      S=\sum_{i=1}^4 X_i,\quad A=X_1+X_2,\quad
      B=X_1+X_3,\quad C=X_2+X_3=A+B,\quad
      J_0=\mathsf I(A;B\mid S,T).
~~~

For a fixed law $Z$ put $D(Z)=\mathsf H(Z+Z')-\mathsf H(Z)$ with $Z'$ an independent copy. For two independent indices $u,w$ of $\mathcal Q$, put $`Z_{u,w}=Q_u*Q_w`$, using $Q_u$ for a component law. We need

~~~math
 \begin{aligned}
       e(\mathcal R)+e(\mathcal Q)&=2rh+J_0,
                \\ \mathbb E D(Z_{u,w})&\le 3J_0 .
 \end{aligned} \tag{5}
~~~

The first identity follows since $e(\mathcal R)=\delta(S\mid T)$ and $e(\mathcal Q)=\delta(B\mid A,S,T)$, writing conditional deficits as dimension minus conditional entropy. Indeed given the latter data $X_1,X_3$ have independent posterior laws, with the two posterior indices independent before conditioning. The deficit of $B$ given $S,T$ is $2rh-e(\mathcal R)$ by the pair of independent sums $B,S+B$ given $T$.

The second assertion is [Park, Lemma 6.3](https://arxiv.org/pdf/2610.38525#page=8). Here is a verification. For variables $U,V$ of any joint law put $W=U+V$. Draw two independent trials of the pair conditionally on $W$ and write $M=U_1+V_2=U_2+V_1$. Then

~~~math
    \mathsf H(M)+2\mathsf H(U,V)-\mathsf H(W)
       =\mathsf H(M)+\mathsf H(M,U_1,V_1)
       \le 2\mathsf H(U)+2\mathsf H(V)
~~~

by submodularity, since the triple determines both trials and each pair with $M$ is equivalent to one cross pair. Given $W$, $M$ is a translate of the sum of independent copies of $U$ given $W$. Subtracting $\mathsf H(U\mid W)$ from the bound on $\mathsf H(M\mid W)$ gives

~~~math
     \mathbb E D(\mathcal L(U\mid W))
         \le 3\mathsf I(U;V)+2\mathsf H(W)-\mathsf H(U)-\mathsf H(V).
~~~

Apply this to $B,C$ conditionally on $S,T$ and average. Their sum is $A$. By exchangeability the three averaged conditional entropies coincide, and the conditional mutual information is $J_0$. This proves (5).

Write $M_0$ for the maximum ratio $e/h$ of $\mathcal Q,\mathcal R$. Then

~~~math
          0\le J_0\le 2(M_0-r)h,\qquad
          e(\mathcal Q)\ge (2-M_0)rh+J_0\ge rh+J_0 .                  \tag{6}
~~~

The last lower bound is linear in the current ratio even when the ratio is very small. This is important for obtaining a power saving.

## A first positive exponent

For a fixed law $Z$ on $V$, [Gowers, Green, Manners and Tao, Theorem 1.8](https://arxiv.org/pdf/2311.05762#page=4) applied twice to the same law as the two inputs gives a subgroup $H$ at entropic Ruzsa distance at most $6D(Z)$ from $Z$ when endowed with its uniform law. Twice this distance equals

~~~math
       \mathsf H(Z\bmod H)+\delta(Z)-F_Z(H^\perp)
~~~

by computing the entropy after adding uniform noise in $H$. Both terms are nonnegative. Thus with $W=H^\perp$,

~~~math
         \delta(Z)\le F_Z(W)+12D(Z),\qquad
               \dim W\le 13\delta(Z).
~~~

Indeed $\dim W=F_Z(W)+\mathsf H(Z\bmod H)$ and $D(Z)\le\delta(Z)$.

Use these spaces for $Z_{u,w}$ in (3) for $\mathcal Q$, which has projection bound at $2\lambda$. Then $B\le13e(\mathcal Q)$. Taking $M=1+\lfloor1/(26\lambda)\rfloor$ gives

~~~math
         e(\mathcal Q)\le 26\lambda h(\mathcal Q)
                            +\tfrac12 e(\mathcal Q)+36J_0 .
~~~

Use (6) and $h(\mathcal Q)\le 2h$. Whenever $r\ge208\lambda$ this gives $J_0\ge rh/144$, hence $M_0\ge (1+1/288)r$.

Here is the iteration rule. If all families of initial ratio $r_0>C\lambda$ yield a family of ratio at least $A r_0$, with $A>1$, and projection bound at $2\lambda$, then every initial ratio satisfies

~~~math
                   r_0\ll_A (C\lambda)^{\log_2 A}
                         \qquad (1\lt A<2).                             \tag{7}
~~~

In fact while $C2^s\lambda<1$ we can iterate at step $s$ unless the current ratio is at most $C2^s\lambda$. At the first stop, including when that threshold reaches one, $A^s r_0\le C2^s\lambda$ and $2^s\le 2/(C\lambda)$ for $C\lambda<1$. Larger $\lambda$ need only the trivial bound. The ratio-preserving conditioning done before (4)–(6) is allowed at each step. Thus (2) holds for at least one absolute $a>0$.

## Improving the power with a single-law estimate

Apply that first power estimate to a **singleton** family. For any fixed $0<\epsilon<1/4$ choose $t>0$ small enough that $C_a t^a\le\epsilon$ with the exponent just proved. For any law $Z$ choose $W$ maximizing $F_Z(W)-t\dim W$. Then $\dim W\le\delta(Z)/t$, and the family of fibers given $Z_W$ has projection bound at $t$. For independent copies $Z,Z'$ we obtain

~~~math
               \delta(Z+Z')\le F_Z(W)+\epsilon\delta(Z).              \tag{8}
~~~

Indeed the deficit on $W$ is at most $F_Z(W)$. For the remaining deficit condition further on both input evaluations. It is then the mean deficit of the convolution of two independent fibers, at most $\epsilon(\delta(Z)-F_Z(W))$.

Use (8) for **each** $Z_{u,w}$. The indices $u,w$ are held fixed in the self-convolution. For the newly selected spaces $B\le e(\mathcal Q)/t$ in (3). Take $M=1+\lfloor\epsilon t/\lambda\rfloor$. Then

~~~math
 \begin{aligned}
     3J_0 &\ge\mathbb E D(Z_{u,w})
        \ge (1-2\epsilon)e(\mathcal Q)-\frac{\lambda}{\epsilon t} h(\mathcal Q),
     \\ (2+2\epsilon)J_0
        &\ge (1-2\epsilon)(2-M_0)rh-\frac{2\lambda}{\epsilon t}h .
 \end{aligned}                                                       \tag{9}
~~~

Here the first line uses $D(Z)=\delta(Z)-\delta(Z+Z')$, and the second uses (6).

Fix $1<A<3/2$. For some $`r_*>0`$ sufficiently small and $C$ sufficiently large, any starting ratio $`C\lambda<r_0\le r_*`$ improves by a factor $A$ at cost at most doubling the projection parameter. Indeed suppose $M_0<A r_0$. By (6) and (9), using $r\ge r_0$, this would require

~~~math
             (4+4\epsilon)(A-1)\ge
                  (1-2\epsilon)(2-A r_*)-2/(\epsilon t C) .
~~~

Choose first $\epsilon$, then $`r_*`$ small, then $C$ large to make this impossible. To apply (7) to all larger ratios as well, increase $C$ until the first power estimate ensures $`r_0\le r_*`$ whenever $\lambda\le 1/C$. For $\lambda>1/C$ the premise $r_0>C\lambda$ is empty. This proves (2) for every claimed exponent.

## Many rows

Fix real numbers

~~~math
      0<\gamma<\log_2(1+\log_2(3/2)),\qquad
                            \beta=\frac{\gamma}{2-\gamma}.
~~~

There are $c,\lambda_0>0$ depending only on $\gamma$ such that if independent random laws $\nu_1,\ldots,\nu_L$ on $V$ satisfy

~~~math
          \frac1L\sum_{l=1}^L\mathbb E F_{\nu_l}(U)
                    \le\lambda_0\dim U\qquad(U\le V^*)
~~~

then

~~~math
         \mathbb E\delta(\nu_1*\cdots *\nu_L)
                           \ll_\gamma (\dim V)\exp(-cL^\beta).       \tag{10}
~~~

All operations on laws in the expectation are performed **after** realizing them.

First take independent samples of laws from the same family, which for us will choose $l$ uniformly and then draw a fresh copy of $\nu_l$. For a power of two $s$ let $\lambda_s$ be the maximum over nonzero $U$ of the mean projection deficit of the $s$-fold convolution divided by $\dim U$. We can suppose $\dim V>0$. Apply (2) with $a=2^\gamma-1$ to the family of convolutions on each projection. All further projections are included in the hypothesis, so

~~~math
                \lambda_{2s}\le C_a\lambda_s^{1+a}.
~~~

Choosing $\lambda_0$ sufficiently small and $\lambda_1\le\lambda_0$ gives $\lambda_s\le\exp(-c_0 s^\gamma)$ by iteration. For instance one may take $C_a\ge1$ and $C_a^{1/a}\lambda_0\le e^{-1}$.

For $s\le L/2$ the probability of drawing distinct row indices is at least $\exp(-s^2/L)$, by $\ln(1-x)\ge-2x$ for $0\le x\le1/2$. Conditioning on this event increases the bound on the mean full deficit by at most the reciprocal probability. We now have the convolution of a uniform subset of the actual independent laws. Adding the others cannot increase deficit. Take $s$ the greatest power of two at most $c_1 L^{1/(2-\gamma)}$ with sufficiently small $c_1>0$, so $s^2/L\le c_0s^\gamma/2$. This proves (10), enlarging the constant for bounded $L$.

If the support of the convolution has more than half the points of $V$, its differences give every point. Otherwise the deficit is at least one bit. By Markov's inequality the probability of failing to cover $V$ by these differences is at most the right hand side of (10).

## Returning to the two outside words

Use the [independent row construction](a-common-exceptional-quotient-for-binary-changes.md#the-independent-row-laws) at modulus two, with middle dimension $d$ and exterior length $N=2n$. Here $d\ln2\le Nb$ from injectivity through the degree, so $N/d\to\infty$. The construction needs only this length condition for the chunk count and always uses $b=h_N/N$. No count labels are needed.

In detail, take chunks $[2di,2di+d)$ for $2\le|i|\le\lfloor N/(2d)\rfloor-1$. Use $2L$ colors grouped into $L$ pairs. The [thinning estimate](prescribing-chosen-residues-with-disjoint-binary-replacements.md#independent-rows-with-room-for-translations) applies because there are $\gg N/d$ chunks on each side and their span on each side is at most $N$. It bounds the expected information on each color and side by $O(Ldb)$ in nats or bits. Thus with auxiliary complementary middle words of length $d$ for each pair, the mean deficit of the uniform laws on feasible middle sets is $O(Ldb)$ as in (5)–(6) of the row construction. Fix a deterministic coloring attaining this bound on average.

Apply the [shift averaging lemma (4)](a-common-exceptional-quotient-for-binary-changes.md#averaging-all-conditional-deficits) with $\theta=\lambda_0$. Its proof allows any positive $\theta$ and changing the base of logarithms preserves the inequalities. It gives a deterministic ideal $K$ of codimension $O(Ldb/\lambda_0)$. Independent shifts in $[0,d)$ and conditioning on the resulting cosets modulo $K$ yield independent random laws on $K$ satisfying the hypothesis of (10), by (7) of that construction. A difference of any two elements of their convolution support is realized by using a feasible word and the complement of another in each color pair. The shifts keep all chunks disjoint. The two outside readings change by the same polynomial of height at most $L$ and degree at most $2d-2$. Forgetting the auxiliary random choices can only increase the probability of existence of such replacements from the sampled starts.

Choose $\gamma=10/17$, which is in the stated range and gives $\beta=5/12$. Now $L^\beta\ge j^{25/24}$ while $\ln d=O(j)$. Thus (10) gives (1), absorbing the dimension factor into the exponential.

Finally clear any negative powers in the two equalities of readings. The resulting polynomials have width at most $2N+3d$ and height at most $1+L$. The log absolute norm of any nonzero value at the lifted unit is at most

~~~math
            d\ln((2N+3d)(1+L))+(2N+3d)\ln M(P)
                      =O(n\ln n)<\ln p
~~~

for large $j$, since the lift has bounded log measure. Such a norm cannot be divisible by $p$, proving the claimed lift. This yields actual coverage of the parity ideal, leaving open the higher digits of these changes and the upper bound on runs of failed short fiber tests.
