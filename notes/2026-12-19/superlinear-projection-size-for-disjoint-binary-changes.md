# Superlinear projection size for disjoint binary changes

Use the [independent row laws](a-common-exceptional-quotient-for-binary-changes.md#the-independent-row-laws) for binary replacements at modulus $m$. Suppose there are $L$ rows. The group $K$ below is the subgroup left after conditioning on the exceptional characters. We prove that a prescribed quotient of $K$ can be covered even when its log size grows faster than $L$.

The extra power comes from using entropic polynomial Freiman–Ruzsa to decrease the entropy deficit before applying a Fourier estimate. The method allows unequal row laws and a deterministic assignment of the exterior masks. No invariance of the desired quotient under multiplication by the generating power is required.

## Statement

Let $K$ be a finite abelian group killed by $m\ge2$. Let $\mu_1,\ldots,\mu_L$ be independent random probability measures on $K$. For a law on a finite group $A$ put

~~~math
                     \delta_A(\mu)=\ln|A|-\mathsf H(\mu)
~~~

with entropy in nats, omitting $A$ when clear. For each subgroup $H\le K$ assume

~~~math
       \frac1L\sum_{j=1}^L
          \mathbb E\delta_{K/H}(\mu_j\bmod H)
             \le \theta\ln|K/H|,\qquad
                   \theta=\frac1{8(1+\ln m)} .                       \tag{1}
~~~

Write $A_j$ for the support of the realized measure $\mu_j$. In the binary application all of

~~~math
                       \mathcal D=\sum_{j=1}^L(A_j-A_j)
~~~

can be requested from the same two starting words, using disjoint pairs of colors. An individual request ends in one binary replacement on each side.

**Theorem.** There is $\beta_m>0$, with $\beta_m\gg m^{-3}$, such that for every fixed surjection $\pi:K\to Q$ and every power of two $8\le t\le L/4$,

~~~math
       \boxed{\displaystyle
         \Pr(\pi(\mathcal D)\ne Q)
             \le \frac{4\ln|Q|}{t^{1+\beta_m}}+2^{1-t/2}.}           \tag{2}
~~~

For fixed $m$, the success probability tends to one whenever $\ln|Q|=o(L^{1+\beta_m})$ as $L\to\infty$. In particular at a fixed prime modulus this applies to any prescribed projection of rank $o(L^{1+\beta_m})$. One can also take $Q=K$ if its size satisfies the bound.

There is an amplified estimate with absolute constants,

~~~math
          \Pr(\pi(\mathcal D)\ne Q)
             \le C\exp\left(-\frac{cL}
                        {(1+\ln|Q|)^{1/(1+\beta_m)}}\right).         \tag{3}
~~~

A union bound applies to any fixed list of projections. The estimate for one projection is uniform over its choice, with that choice made before sampling the row laws.

## Revealing a random order

Order the rows by an independent uniform permutation and reveal their indices and laws successively, using at most the first half of the list. At any step in this portion of the list, conditional on all the past, the expected deficit of the next row modulo any subgroup is at most $2\theta$ times the log size of the quotient. Indeed the unrevealed rows retain their original laws, their index set has size at least $L/2$, and deficits are nonnegative in (1). The subgroup may be selected using the past.

This also holds for the convolution of any subsequent nonempty block in the first half, conditional on the history before that block. Convolution with independent noise cannot decrease entropy on a quotient. Here convolution always means the law of a sum of independent samples **given** the realized row laws. The shuffled laws themselves need not be independent.

In particular this conditional estimate holds on every quotient of $Q$ by taking its inverse image in $K$. We use $\eta=1/4\ge2\theta$ as a bound on the ratio of expected deficit to log size. For each nontrivial character $\chi$ of $Q$, the next projected row $\nu$ also satisfies

~~~math
                   \mathbb E\left(|\widehat\nu(\chi)|^2
                             \mid\text{past}\right)\le1/2 .          \tag{4}
~~~

Indeed the character image is cyclic of order at most $m$, and its uniform law has zero character average. Pinsker's inequality bounds the squared bias by twice the entropy deficit on that image. Use the sharper ratio $2\theta$ here to obtain $4\theta\ln m\le1/2$.

## The entropy decrease over two blocks

We use [Gowers, Green, Manners and Tao, Theorem 1.3](https://arxiv.org/pdf/2404.02244#page=4). In the form needed here, for any $Q$-valued variable $Y$ and an independent copy $Y'$, some subgroup $H\le Q$ satisfies

~~~math
       \mathsf H(Y+U_H)-\tfrac12\mathsf H(Y)-\tfrac12\ln|H|
                   \le C_m\big(\mathsf H(Y-Y')-\mathsf H(Y)\big),     \tag{5}
~~~

where $U_H$ is independent and uniform on $H$, and $1\le C_m\ll m^3$. With the sum convention for the distance in [equation (1.1)](https://arxiv.org/pdf/2404.02244#page=3), apply the theorem to the laws of $Y$ and $-Y'$. Uniform measure on a subgroup is symmetric.

For a power of two $t$, let $B_t$ be an upper bound on the expected deficit on $Q$ of the convolution of any next $t$ rows in the first half of the shuffled list, conditional on any possible past before the block. We can take $B_1=\eta\ln|Q|$. We show we can take

~~~math
             B_{2t}=\rho_m B_t,\qquad
             \rho_m=\frac{4C_m+\eta}{4C_m+1}<1 .                   \tag{6}
~~~

Fix the history before a block of $2t$ rows. After realizing their laws let $Y,Z$ be independent samples from the projected convolutions of the first and second $t$ rows. All entropies in the following computation are for fixed laws. Choose the subgroup in (5) by the first block alone, resolving ties by a fixed rule. Set

~~~math
      u=\ln|Q/H|,\quad a=\ln|H|-\mathsf H(Y\mid Y\bmod H),
               \qquad h=\mathsf H(Y\bmod H).
~~~

Both $a$ and $h$ are nonnegative. We have $\delta(Y)=u+a-h$, and the left side of (5) equals $(a+h)/2$. Put

~~~math
            d=\mathsf H(Y+Z)-\tfrac12\mathsf H(Y)
                                    -\tfrac12\mathsf H(Z).
~~~

Then $\mathsf H(Y-Y')-\mathsf H(Y)\le2d$. To see this use the joint entropy of $Y+Z,Y'+Z$ with $Y'$ independent of both variables $Y,Z$. Their difference gives $Y-Y'$, and the remaining conditional entropy is at least $\mathsf H(Z)$ by conditioning further on $Y,Y'$. The joint entropy is at most $2\mathsf H(Y+Z)$. Consequently

~~~math
                           a+h\le4C_m d.                             \tag{7}
~~~

On the other hand

~~~math
                         \delta(Y+Z)\le\delta(Z\bmod H)+a .         \tag{8}
~~~

Indeed the sum modulo $H$ has entropy at least that of $Z\bmod H$. Given its class, its remaining entropy is at least $\mathsf H(Y\mid Y\bmod H)$ by further conditioning on $Z$.

Since $H$ was chosen using only the first block, the conditional expected first term on the right of (8) is at most $\eta u$. By (7),

~~~math
        a+\eta u=\eta\delta(Y)+(1-\eta)a+\eta h
                                \le \eta\delta(Y)+4C_m d .
~~~

Averaging over both blocks, still conditional on the initial history, put $D=\mathbb E\delta(Y+Z)$. Both expected single-block deficits are at most $B_t$, so

~~~math
       \mathbb E d=\tfrac12\mathbb E(\delta(Y)+\delta(Z))-D
                      \le B_t-D,\qquad
          D\le \eta B_t+4C_m(B_t-D).
~~~

This proves (6). With $\beta_m=-\log_2\rho_m\gg m^{-3}$ we obtain the bound

~~~math
                     B_t=\frac{\ln|Q|}{4t^{\beta_m}} .               \tag{9}
~~~

## Turning the entropy bound into full coverage

Use two successive blocks of $t$ rows each. Write $p$ for the projected convolution law of the first block and $M=|Q|$. Delete the heavy points $x$ with $Mp(x)>2^{t/2}$. Their total mass is at most $8\delta(p)/t$. Indeed write

~~~math
           \delta(p)=\frac1M\sum_x
                     \big(Mp(x)\ln(Mp(x))-Mp(x)+1\big).
~~~

The summands are nonnegative, and on the heavy points each is at least $Mp(x)(t\ln2/2-1)\ge Mp(x)t/8$ for $t\ge8$. By (9) the probability that at least half the mass is deleted is at most $16B_t/t$.

Otherwise normalize the surviving mass to a law $p_0$. Its support is still available on the first block. Character orthogonality gives

~~~math
              \sum_\chi|\widehat p_0(\chi)|^2
                     = M\sum_xp_0(x)^2\le 2^{1+t/2}.
~~~

Write $q$ for the projected convolution of the second block. Iterating (4) at a fixed character bounds the expected squared bias of $q$ by $2^{-t}$ conditional on the first block, for each nontrivial character. Therefore

~~~math
       \mathbb E\left(
         M\sum_x (p_0*q)(x)^2-1\ \bigg|\ \text{first block and past}
                    \right)\le 2^{1-t/2}.
~~~

If the support has size at most $M/2$, the expression inside the expectation is at least one by Cauchy–Schwarz. With failure probability at most $16B_t/t+2^{1-t/2}$ the projected sumset of the two blocks thus has size greater than $M/2$. Every translate then intersects that sumset. Taking differences gives all of $Q$, using only differences within each realized row. Every other row may contribute zero. This proves (2), conditionally also after any history leaving room for the two blocks in the first half.

For (3), choose the least power of two $t\ge8$ with $t^{1+\beta_m}\ge16\ln|Q|$. Each trial on $2t$ fresh rows has conditional failure probability at most $1/2$. There are $\lfloor L/(4t)\rfloor$ trials in the first half. Multiplying the conditional bounds proves (3), since $t\le C(1+\ln|Q|)^{1/(1+\beta_m)}$. The random order only certifies that some subset of the given rows works. Success of a trial implies success for their full sum of differences.

## Scope in the binary problem

In the [binary construction](a-common-exceptional-quotient-for-binary-changes.md#the-independent-row-laws), take $\mu_j$ to be the law denoted there by $\nu_j$. These measures incorporate the auxiliary words, shifts and conditional classes. Equation (7) there gives (1) here by taking the characters trivial on $H$. The evaluation on these characters identifies $K/H$ with its image. The projection is fixed before these choices. The final differences cancel the class translations. Since the existence of the actual replacements is a property of the two starting words, forgetting all auxiliary choices preserves the probability lower bound.

For an additive map on the ambient power ring $G$, use $Q=\pi(K)$. If $\pi$ vanishes on a [sufficient run of consecutive powers](a-common-exceptional-quotient-for-binary-changes.md#a-run-of-unused-powers), then $Q=\pi(G)$ as well. For example, at fixed modulus one may test the first and last basis digits together in total number $o(L^{1+\beta_m})$, provided the intervening run has length at least $\lfloor\log_2[G:K]\rfloor$.

The argument improves the dependence on the number of rows for each fixed modulus. It does not imply that the allowed row count is large enough to reach the full group $K$ in the small entropy regime. Nor does it remove the exceptional quotient or prescribe exact integer values for the remaining digits.
