# Factorial dependence in ordinary binary power readings

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $\mathrm{ord}_p(x)\ge n$. Take one word of independent fair bits, and use nats for entropy and mutual information. Write

~~~math
     F(X)=\sum_{j=0}^{n-1} B_jX^j,\qquad
     Y_q=F(x^q),\qquad a=\frac1n\ln|\mathrm{supp}\,Y_1| .
~~~

**Theorem.** If $a$ is sufficiently small, there is a nontorsion algebraic unit $\alpha$ reducing to $x$ with log Mahler measure $O(a)$. Write $d_i=[\mathbb Q(\alpha^i):\mathbb Q]$ and $d=d_1$. For each integer $2\le q\le a^{-1/2}$ put

~~~math
      E(q)=\{q/\ell^j:\ \ell\text{ prime},\ j\ge1,\ \ell^j\mid q\}.
~~~

Simultaneously throughout this range, for absolute positive constants $c,C$,

~~~math
   \boxed{\displaystyle
       \mathsf I(Y_q;(Y_i)_{i\in E(q)})\ge d_q(\ln q-Ca^c).}          \tag{1}
~~~

If all $d_i=d$ for $i\mid q$, it suffices in (1) to use just $Y_{q/\ell}$ for each prime divisor $\ell$ of $q$. For example the square and the original reading share at least $d_2(\ln 2-Ca^c)$ nats, regardless of degree losses.

For $2\le M\le a^{-1/2}$ let $V_M=(Y_1,\ldots,Y_M)$, $J_M=\mathsf I(B_0;V_M)$ and $T_M=M(M+1)/2$. We have

~~~math
 \boxed{\displaystyle
    n(aT_M-J_M)
       \ge \sum_{q\le M}\mathsf H(Y_q)-\mathsf H(V_M)
       \ge \sum_{q=2}^M d_q(\ln q-Ca^c).}                            \tag{2}
~~~

The middle expression is the total correlation of the binary readings. If all these powers have degree $d$, its lower bound becomes $d\ln(M!)-O(dMa^c)$. This gives a counterpart of the [factorial estimate for Gaussian theta values](the-factorial-lower-bound-for-joint-theta-values-at-power-strides.md) using actual binary probabilities. There is no restriction on the degree relative to $\ln\ln n$.

The second inequality in (2) follows by the chain rule and (1). For the first, $J_M$ is the last entropy increment as word length grows to $n$. Indeed conditioning on the first bit leaves a translate of an invertible diagonal scaling of the previous word output. Adding independent noise makes the first-bit information nonincreasing with length, so $nJ_M\le\mathsf H(V_M)$. Also $\mathsf H(Y_q)\le qna$ by padding the positions $0,q,\ldots,(n-1)q$ with zeros to width $qn$ and cutting into $q$ blocks.

## One polynomial and the entropy of a lift

The proof retains the entire polynomial from the [long-interval lattice construction (7)–(8)](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#raising-the-threshold-throughout-a-longer-interval). We recall precisely the properties needed here. With $L=\ln(1/a)$, the construction gives a width $w\asymp n/a$, a threshold $t\asymp L/a$, and a primitive integer polynomial $G$ of degree $D$ with

~~~math
                G(0)\ne0,\qquad G(x)=0\bmod p,\qquad
                        1\le D\ll na/L .
~~~

In the notation of that construction $b\asymp a$ by its binary comparison (1). We use the width at which the codimension of the greatest-rank minimizer at the raised threshold agrees with the next one. At this width let

~~~math
 \Lambda=\{z\in\mathbb Z^w:\ \sum_{j=0}^{w-1}z_jx^j=0\bmod p\},
 \qquad V=G\,\mathbb R[X]_{\lt w-D}.
~~~

By the [minimizing span and saturation properties](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), the first $w-D$ shifts of $G$ are a basis of the minimizing lattice, whose log covolume is less than $\ln p$. Let $\Pi$ be orthogonal projection off $V$. Every rank-$`r`$ sublattice of $\Pi\Lambda$ has covolume at least $e^{tr}$. Each orthogonalized shift has norm at least the Mahler measure of $G$ by Jensen and Parseval, since the residual is $G$ times a monic polynomial. Thus $\ln M(G)\le\ln p/(w-D)\ll a$, so both end coefficients are units. Take $G$ monic. The linked construction supplies an irreducible factor $P$ of $G$ with a nontorsion root $\alpha$ reducing to $x$.

For $1\le i\le a^{-1/2}$ let $G_i$ be the monic polynomial on the $`i`$th powers of the roots of $G$, with each image given the **maximum** multiplicity among its preimages. Put $D_i=\deg G_i$. These polynomials have integer coefficients by Galois invariance and integrality, with constant term $\pm1$. The minimal polynomial $P_i$ of $\alpha^i$ divides $G_i$. We have $D_i\le D$ and $D_i\le (q/i)D_q$ when $i\mid q$, by grouping roots. For any real polynomial $A$,

~~~math
                 G\mid A(X^i)\quad\Longleftrightarrow\quad G_i\mid A,
~~~

since substitution preserves multiplicities at nonzero roots. Write $U_i=F\bmod G_i$ for the integer remainder. We claim

~~~math
                   \mathsf H(U_i\mid Y_i)\ll D_i e^{-t}.             \tag{3}
~~~

In fact the variance of the projected word costs only the rank $D_i$. Pad the coefficient vector at the positions $ij$ for $0\le j<n$ in width $w$, possible since $w\asymp n/a$. Project by $\Pi$, denoting the random output by $Z_i$. The displayed divisibility criterion shows that $Z_i$ and $U_i$ determine one another. The image space $S_i$ of this real linear map has dimension $D_i$, since $D_i\le D<n$. The map is a contraction, so for $\mu_i=\mathbb E Z_i$ we have

~~~math
              \mathbb E\|Z_i-\mu_i\|^2\le D_i/4
~~~

by taking the trace of the covariance. Given $Y_i$, $Z_i$ lies in a single translate of $(\Pi\Lambda)\cap S_i$. The [conditional Gaussian entropy estimate](the-fourth-moment-law-at-arbitrary-slow-prime-multipliers.md#the-entropy-cost-of-a-changing-projection) applies with rank at most $D_i$. Explicitly compare each conditional distribution with weights proportional to $`\exp(-\|z-\mu_i\|^2/(2e^t))`$ on that translate. The log normalizing sum is $O(D_i e^{-c_0e^t})$ by the translated Gaussian bound there, since after rescaling by $e^{-t}$ all sublattices have covolume at least one. The average quadratic cost is at most $D_i/(8e^t)$. Nonnegativity of relative entropy proves (3).

## Almost uniform residues from binary bits

Let $B$ be any monic integer polynomial with unit constant term of degree $1\le b\le D$, and $2\le m\le a^{-1/2}$ an integer. The notation $F\bmod(m,B)$ means the remainder modulo $B$ with coefficients then reduced modulo $m$. Uniformly,

~~~math
                 \mathsf H(F\bmod(m,B))
                      \ge b\big(\ln m-O(a^c)\big).                   \tag{4}
~~~

Indeed let $k=\lfloor n/b\rfloor$. Each consecutive block of $b$ powers is a basis in $(\mathbb Z/m\mathbb Z)[X]/(B)$ because $X$ is a unit. Fourier inversion for the collision probability gives the mean over the dual group of a product of squared absolute characteristic functions. Discard the final incomplete block and apply Hölder to the $k$ full blocks with exponent $k$. The invertible change of basis for each block makes its $`k`$th moment a product of $b$ identical sums. Hence the collision probability is at most

~~~math
      \left(\frac1m\sum_{v=0}^{m-1}\cos^{2k}(\pi v/m)\right)^b
        \le m^{-b}\big(1+O(e^{-c_1 k/m^2})\big)^b .
~~~

The last step uses Gaussian decay in the squared distance to the nearest integer and $k/m^2\gg L$, by $D\ll na/L$. Taking the negative logarithm proves (4) since Shannon entropy dominates collision entropy.

## Recovering the same residue from earlier readings

Let $A$ be any subset of $E(q)$. Whenever a residue $R$ is a function of $U_q$ and also of $(U_i)_{i\in A}$, we have

~~~math
 \begin{aligned}
    \mathsf I(Y_q;(Y_i)_{i\in A})
      &\ge \mathsf H(R)-\mathsf H(R\mid Y_q)
                      -\mathsf H(R\mid (Y_i)_{i\in A})
      \\ &\ge \mathsf H(R)-O(q^2 D_q e^{-t}) .
 \end{aligned}                                                       \tag{5}
~~~

The first inequality follows by adjoining $R$ to one side and using the chain rule. The second follows from (3) and $D_i\le(q/i)D_q$. We use two different residues, so the loss depending on $D_q$ can be absorbed even when $D_q/d_q$ is large.

First let $`m=\mathop{\mathrm{rad}}(q)`$ be the product of the distinct primes dividing $q$. For each prime $\ell\mid q$,

~~~math
                      G_q\bmod\ell\ \mid\ G_{q/\ell}\bmod\ell .
~~~

Indeed the polynomial obtained from $G_{q/\ell}$ by raising its roots to the $`\ell`$th power with all multiplicities reduces to $G_{q/\ell}$ modulo $\ell$, by Frobenius on elementary symmetric functions. It contains $G_q$ as a monic factor. Hence $U_{q/\ell}$ determines $F\bmod(\ell,G_q)$. By the Chinese remainder theorem, $R=F\bmod(m,G_q)$ is determined by the $U_{q/\ell}$ together, and by $U_q$ alone. Applying (4) and (5) gives

~~~math
     \mathsf I(Y_q;(Y_{q/\ell})_{\ell\mid q,\ \ell\ {\rm prime}})
                     \ge D_q(\ln m-O(a^c)).                          \tag{6}
~~~

Next take $R=F\bmod(q,P_q)$. Equality of all $U_i$ at $i\in E(q)$ for two words implies their difference is divisible in $\mathbb Z[X]$ by $\prod_{i\in E(q)}P_i$. Indeed the minimal polynomials are distinct irreducibles, as the absolute logarithmic heights of the corresponding roots are $i$ times the positive height of $\alpha$. For each $\ell^j\mid q$ with $\ell$ prime and $j\ge1$, the polynomial $P_{q/\ell^j}$ lies in the ideal $(\ell,P_q)$, by the same Frobenius argument applied to the $`\ell^j`$th powers. The product therefore vanishes modulo $(\ell^{v_\ell(q)},P_q)$ for every such prime, hence modulo $(q,P_q)$. This proves the required common determination. By (4) and (5),

~~~math
    \mathsf I(Y_q;(Y_i)_{i\in E(q)})
             \ge d_q(\ln q-O(a^c))-O(q^2D_q e^{-t}).                  \tag{7}
~~~

If $D_q\le d_q e^{t/2}$, (7) gives (1). Otherwise (6) alone gives (1), since $\ln m\ge\ln2$ and $\ln q\le L/2$. This step permits an arbitrarily large discrepancy between the auxiliary degree and the marked degree.

## One predecessor per prime when degrees are preserved

Suppose $d_i=d$ for every divisor of $q$. For $\ell$ prime and $\ell^j\parallel q$ we have the stronger coefficient congruence

~~~math
                         P_q\equiv P_{q/\ell}\pmod{\ell^j}.           \tag{8}
~~~

To prove it, take an integer companion matrix $A$ of $P_{q/\ell^j}$. Then $P_q$ and $P_{q/\ell}$ are the characteristic polynomials of $A^{\ell^j}$ and $A^{\ell^{j-1}}$ respectively, by degree preservation. Their coefficients up to signs are traces of exterior powers. Since exterior powers commute with taking powers, it suffices to show for every square integer matrix $C$ that

~~~math
          \mathrm{tr}(C^{\ell^j})
                     \equiv\mathrm{tr}(C^{\ell^{j-1}})\pmod{\ell^j}.
~~~

Expand each trace as a sum over cyclically indexed words of matrix indices, with one factor of $C$ for each successive pair. A primitive cyclic word of length $\ell^s$ and weight $v$ contributes $\ell^s v^{\ell^{j-s}}$ to the longer trace if $s\le j$, counting its distinct rotations. When $s=j$ this vanishes modulo $\ell^j$. When $s<j$ the corresponding contribution to the shorter trace is $\ell^s v^{\ell^{j-1-s}}$. The difference is divisible by $\ell^j$ by Fermat's congruence followed by successive $`\ell`$th powers, each increasing the congruence exponent by at least one. This proves (8).

Consequently $U_{q/\ell}$ alone determines $F\bmod(\ell^j,P_q)$, and (7) applies with just the direct predecessors $q/\ell$. This proves the last assertion of the theorem concerning (1).

## Effect on the Abel deficit

For the [fixed Abel test](a-fixed-abel-value-for-the-first-bit-at-the-original-multiplier.md), write $\mathcal D=1-\sum_{M\ge1}2^{1-M}J_M/(8a)$. Each summand of $\mathcal D=\sum_{M\ge1}2^{1-M}(aT_M-J_M)/(8a)$ is nonnegative. For $K=\lfloor a^{-1/2}\rfloor$, summing (2) gives

~~~math
        \mathcal D\ge
          \frac1{4na}\sum_{q=2}^{K}
            2^{1-q}(1-2^{q-K-1})d_q(\ln q-Ca^c).
~~~

This identifies a loss forced by the common bits at every stride in the range. It can still be small compared with the required lower bound when the degrees are small relative to $na$. The uniform positive growth question remains open.
