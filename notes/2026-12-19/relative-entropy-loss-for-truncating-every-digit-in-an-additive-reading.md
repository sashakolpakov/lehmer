# Relative entropy loss for truncating every digit in an additive reading

Let $z_1,\ldots,z_N$ be an arbitrary list in an abelian group. Write $\Lambda$ for the lattice of integer relations among the steps. For $t\ge1$ let

~~~math
      B_{\ln t}=\min_{M\subseteq\Lambda}
            \big((N-\mathop{\mathrm{rank}}M)\ln t+\ln\det M\big)
~~~

where we use Euclidean covolume in the real span of each sublattice and $\det 0=1$. Put $`A=\{\sum_i b_i z_i:b_i\in\{0,1\}\}`$. There are absolute $C,c>0$ such that, for every integer $q\ge Ct$,

~~~math
      \boxed{\displaystyle
              \ln|(q-1)A|\ge(1-Ce^{-cq/t}) B_{\ln t}.}                 \tag{1}
~~~

Here $(q-1)A$ is the sum of $q-1$ copies of $A$. Its digits are $0$ through $q-1$. The error is proportional to the lattice minimum itself, even if that minimum is much smaller than the word length $N$. The [exact finite bound (1)](a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md) has zero loss for $q\ge 128 t\ln(8N)$. The relative estimate here applies with an alphabet independent of $N$.

The proof has two ingredients. A truncated discrete Gaussian digit retains almost all its information in **any** independent additive noise. The losses over the whole list are then paid out of the entropy of the sum. On the lattice side one must cancel the ordinary integer Gaussian factors even on very large lists.

## The finite consequence for powers of a multiplier

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $x$ of order $r\ge n$. Use the bound $H_j$ for the least log measure of a nontorsion algebraic unit of degree at most $j$, with infinity for an empty class. Put

~~~math
        h_n=\min\left\{\tfrac13\ln 2,
                         \max\{H_{n-1},(\ln p)/r\}\right\}.
~~~

For every list of $m$ sites among the first $n$ powers, the [determinant estimate (4)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition) gives $B_{h_n}=m h_n$ by padding relations with zeros. Therefore for all $q$ above an absolute cutoff,

~~~math
       \boxed{\displaystyle
             \ln|(q-1)A|\ge(1-Ce^{-cq})m h_n.}                       \tag{2}
~~~

This retains the leading constant up to a relative error tending to zero with **any** growing alphabet. For instance, the number of copies of the binary support can grow as slowly as desired along a sequence of primes, regardless of the sizes of the masks.

For the complete word and $`H_*`$ the infimum of log measures over all nontorsion units, we also obtain

~~~math
       (1-Ce^{-cq})H_*
       \le\inf_{p,x}\frac{\ln|(q-1)A|}n
       \le\limsup_{n\to\infty}\min_{p,x:\,\lceil\log_2p\rceil=n}
                           \frac{\ln|(q-1)A|}n
       \le H_*                                                       \tag{3}
~~~

for each fixed sufficiently large $q$. Use all odd primes and all eligible multipliers. The lower bound follows from $`H_*\le0.163`$ and (2). For the upper bound use the [fixed-unit embedding count and reductions](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#simultaneous-sharpness) at units of log measure approaching $`H_*`$. Indeed the fixed alphabet is eventually smaller than the one there. This comparison still allows $`H_*=0`$.

## One truncated digit in arbitrary noise

Let $s\ge2$, let $G$ be the random integer of law proportional to $e^{-\pi a^2/s^2}$, and put $b=\lfloor s\rfloor$. Take an integer $L\ge3$ and let $W$ have the law of $G$ conditional on $|G|<Lb$. Fix a group element $z$ and a countably supported random variable $Y$ of finite entropy in the group. For any integer digit $D$ independent of $Y$ define

~~~math
          I(D)=\mathsf H(Y+Dz)-\mathsf H(Y)
                             =\mathsf I(D;Y+Dz) .
~~~

We claim, uniformly even when $I(W)$ is very small,

~~~math
                      I(G)\le(1+Ce^{-c L^2}) I(W).                    \tag{4}
~~~

### Comparing bounded inputs

Every input $D$ supported on an interval of $b+1$ consecutive integers satisfies $I(D)\le C I(W)$. Translate it into $[0,b]$ without changing its information. For $U$ uniform on $`\{0,\ldots,b-1\}`$ independent of everything, $I(D)\le I(D+U)$ since adding an independent term increases entropy. The law of $D+U$ is supported on $[0,2b-1]$ and has maximum at most $1/b$. Each of those points has $W$-probability at least $c_0/b$ for an absolute $c_0>0$, since the normalizing sum is at most $1+s$ by integral comparison and $2b\le 2s$. Hence the input law of $W$ is a mixture containing the law of $D+U$ with weight at least $c_0$. Entropy concavity and nonnegativity give $I(W)\ge c_0 I(D+U)$.

Let $\mu$ be the law of $Y$ and $\mu_a$ that of $Y+az$. For probability masses use

~~~math
          d(P,Q)=\left(\sum_y(\sqrt{P(y)}-\sqrt{Q(y)})^2\right)^{1/2}.
~~~

In particular $d(P,Q)^2\le D_{\mathrm{KL}}(P\Vert Q)$ by $-\ln t\ge 1-t$ applied to the square-root ratio. For $|a|\le b$, take $D$ choosing $0$ or $a$ with equal probabilities. Its information is the mean relative entropy of $\mu_0$ and $\mu_a$ against their mixture. The triangle inequality and the comparison of bounded inputs give $d(\mu_a,\mu_0)^2\le 4 I(D)\le C I(W)$. Writing any larger translation as a sum of shorter ones yields

~~~math
              d(\mu_a,\mu_0)^2\le C(1+|a|/b)^2 I(W).                  \tag{5}
~~~

### Paying for the tail label

Record a label $T$ equal to zero when $|G|<Lb$, and equal to $\pm j$ when $jb\le |G|<(j+1)b$ and $G$ has that sign, for $j\ge L$. Write $p_i=\Pr(T=i)$, $\nu_i$ for the output law at label $i$, and $\nu=\sum p_i\nu_i$. One has $p_{\pm j}\le C e^{-c j^2}$, since $b\ge s/2$ and the normalizing sum is at least $c b$. Also $\mathbb E(|G|/b)^2\le C$, and the same bound holds conditional on the central label by monotonicity under truncation. Joint convexity of squared distance $d^2$ follows from concavity of the geometric mean. Thus (5) gives

~~~math
   d(\nu_i,\mu_0)^2\le C(1+|i|)^2 I(W),\qquad
   d(\nu,\mu_0)^2\le C I(W).
~~~

When $i\ne0$ this implies $d(\nu_i,\nu)^2\le C(1+|i|)^2I(W)$. For $i=0$ keep the small tail probability by convexity,

~~~math
       d(\nu_0,\nu)^2\le\sum_{i\ne0}p_i d(\nu_0,\nu_i)^2
                                          \le Ce^{-cL^2}I(W).
~~~

The density ratio of $\nu_i$ to $\nu$ is at most $1/p_i$. Consequently

~~~math
        D_{\mathrm{KL}}(\nu_i\Vert\nu)
                 \le C(1+\ln(1/p_i))d(\nu_i,\nu)^2.
~~~

Indeed $u\ln u-u+1\le (u-1)^2\le9(\sqrt u-1)^2$ for $0\le u\le4$, and above four use $u\le4(\sqrt u-1)^2$. Since $p_i(1+\ln(1/p_i))\le C\sqrt{p_i}$, summation gives

~~~math
        \mathsf I(T;Y+Gz)=\sum_i p_i D_{\mathrm{KL}}(\nu_i\Vert\nu)
                                         \le Ce^{-cL^2} I(W).
~~~

Finally given a nonzero label the input is supported on an interval of length at most $b$, giving information at most $C I(W)$ by the bounded-input comparison. At label zero the information is $I(W)$. The chain rule proves (4).

### Replacing the digits in reverse order

Take independent copies of the two laws over all sites. Write $h_G$ and $h_W$ for the entropies of the corresponding sums. Start with the Gaussian sum and replace the digits by truncated ones from site $N$ down to site one. At site $i$, use the current sum of all the other terms as $Y$ in (4). The loss is at most $Ce^{-cL^2}I(G)$, since the ratio in (4) is at most $1+Ce^{-cL^2}$. Removing the already replaced terms at indices greater than $i$ can only increase this last information, by data processing. What remains is exactly the entropy increment at $i$ in the original Gaussian sequence. Summing gives

~~~math
                   h_W\ge(1-Ce^{-cL^2})h_G.                            \tag{6}
~~~

This use of the entropy increments avoids a loss proportional to the number of sites.

## A relative bound on the dual Gaussian

Write $`\rho_a(D)=\sum_{x\in D}e^{-\pi\|x\|^2/a^2}`$. Let $u\ge 2$ and suppose a rank-$`r`$ lattice $D$ has a spanning family of vectors of norm at most one, and every rank-$`j`$ sublattice has covolume at least $u^{-j}$. For $s\ge C u$ we will use

~~~math
        \ln\rho_{1/s}(D)
            \le r\ln\rho_{1/s}(\mathbb Z)
                 +Ce^{-cs^2/u^2}\ln(1/\det D).                        \tag{7}
~~~

Here $D$ is considered in its span. We adapt the [relative Gaussian estimate (4)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) to track the dependence on $u$.

At each stage let $\lambda$ be the minimum determinant to the reciprocal of rank over positive-rank sublattices of the current quotient. The minimum exists by discreteness in exterior powers. We preserve $\lambda\ge 1/u$ and the spanning property under the following operations.

* When $\lambda\ge1/\sqrt u$, remove a shortest vector of length $l\in[1/\sqrt u,1]$ by projecting off it. A rank-$`j`$ sublattice in the quotient of determinant $d$ lifts with the removed vector to a lattice of determinant $ld\ge u^{-(j+1)/2}$. Hence $d\ge u^{-j}$.
* When $\lambda<1/\sqrt u$, project off a minimizing sublattice $D_0$ of rank $a$. Its determinant is $\lambda^a$. Lifting a quotient sublattice and adjoining $D_0$ shows the new minimum is at least $\lambda$.

Both removed lattices are primitive by minimality, and the original spanning vectors project to a spanning family with no increase in lengths. The [Gaussian quotient inequality (3)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) bounds the log mass by the sum for all removed pieces. Their log inverse determinants are nonnegative and sum to $\ln(1/\det D)$.

For a removed vector the excess over $\ln\rho_{1/s}(\mathbb Z)$ is at most $Ce^{-cs^2/u}\ln(1/l)$. Indeed at $z\ge s/\sqrt u$,

~~~math
        \left|z\frac{d}{dz}\ln\rho_{1/z}(\mathbb Z)\right|
                     \le 4\pi z^2\sum_{j\ge1}j^2e^{-\pi j^2z^2}
                     \le Ce^{-c s^2/u},
~~~

and one integrates over $[sl,s]$. For a removed $D_0$ the [stable Gaussian bound (4)](a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound) at $1/(\lambda s)$ gives $\ln\rho_{1/s}(D_0)\le C a e^{-cs^2/u^2}$, and $\ln(1/\det D_0)\ge (a/2)\ln u$. Adding proves (7).

## Proof of the support estimate

Take $u=8t$ and $s=\sqrt{qu}$. Let $M$ attain $B_{\ln u}$, of codimension $k$. Let $J$ be the projection of $\Lambda$ off $M$. As in the [volume proof](a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound), every sublattice of $J/u$ or $uM^\vee$ has covolume at least one. Moreover the projections of the $N$ coordinate vectors into the span of $M$ lie in $M^\vee$ by integrality, and span that space.

The Gaussian peak is bounded by the Gaussian mass of the relation lattice divided by that of the integer lattice. Applying the quotient and Poisson estimates and then (7) to $D=M^\vee$, we have

~~~math
 \begin{aligned}
   e^{-h_G}
     &\le \frac{\rho_s(\Lambda)}{\rho_s(\mathbb Z)^N}
     \le \frac{\rho_s(J)}{s^k\det M}
                    \frac{\rho_{1/s}(M^\vee)}{\rho_{1/s}(\mathbb Z)^N}
     \\ &\le (4/u)^k(\det M)^{-1+\epsilon},\qquad
                 \epsilon=Ce^{-cs^2/u^2}.
 \end{aligned}
~~~

Here $s\ge Cu$ by taking the alphabet cutoff sufficiently large. To see the bound for $J$, the ratio $s^{-k}\rho_s(J)$ decreases weakly by Poisson summation. At $s=u/2$ it is at most $(4/u)^k$ by the stable Gaussian estimate on $J/u$. The exact factor $\rho_{1/s}(\mathbb Z)^{N-k}$ from (7) cancels against the denominator.

Consequently $h_G\ge (1-\epsilon)B_{\ln t}$ by $u=8t$ and the definition of the minimum. With $b=\lfloor s\rfloor$ and $L=\lfloor q/(2b)\rfloor$ we have $L\ge3$ and $L^2\gg q/t$ under the same cutoff. The entropy in (6) is supported on a translate of a subset of $(q-1)A$, since $2Lb-1\le q$. Equations (6) and (7) now give (1).

The argument applies to the actual support and to the entropy of the indicated independent truncated digits. No comparison to the largest fiber for **uniform** digits was used.
