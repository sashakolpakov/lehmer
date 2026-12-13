# What an actual binary collision in two short intervals forces

Let $`n=\lfloor\log_2p\rfloor`$, fix $`\kappa>0`$, and let $`x\in\mathbb F_p^*`$ have order at least $`\kappa n`$. Let $`h=n^{-1}\ln |S_n(x)|`$ for the ordinary binary subset sums. Suppose two distinct words with the same value at $`x`$ agree outside the union of two intervals of at most $`k`$ consecutive sites each. At every sufficiently large prime,

```math
                   h\ \ge\ \exp(-C_\kappa k\ln(2k)).                    \tag{1}
```

The separation of the intervals is arbitrary. There is no exceptional set of primes. In the case of two disjoint nonempty blocks, write the difference polynomial after a monomial shift as $`A(T)+T^mB(T)`$, with both $`A,B`$ of degree less than $`k`$ and coefficients in $`\{-1,0,1\}`$. Relative shifts within a block do not affect its autocorrelation $`A(T)A(1/T)`$. If the two block autocorrelations differ, the stronger conclusion is

```math
        h\ \gg_\kappa          \left(\frac{\ln\ln(8k)}{\ln(2k)}\right)^3.                    \tag{2}
```

A single occupied interval, or two overlapping intervals, also give (2). In particular, disjoint blocks with different numbers of changed bits qualify for (2), by the constant autocorrelation coefficient. A single collision suffices for both estimates.

## Lifting the collision at the same prime

Write $`g(k)=(\ln\ln(8k)/\ln(2k))^3`$. Suppose $`h<c_\kappa g(k)`$ for a sufficiently small constant. The every-prime inverse at $`x`$ gives a nontorsion algebraic unit $`\alpha`$ with monic irreducible polynomial vanishing at $`x`$, of degree $`d\ll_\kappa nh`$ and log Mahler measure $`H\ll_\kappa h`$. In particular $`\alpha`$ is reciprocal by Smyth's bound after decreasing $`c_\kappa`$. If the signed difference has nonzero native value, its log absolute norm is at most $`d\ln(2k)+(n-1)H`$ and the norm is divisible by $`p`$. But $`g(k)\ln(2k)`$ is bounded on $`k\ge1`$. The norm bound is therefore strictly below $`\ln p`$ if $`c_\kappa`$ is sufficiently small. The very same collision lifts to $`\alpha`$. This comparison holds simultaneously for every pair of words with the indicated support. [Every-prime degree and height inverse](how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier) · [Smyth's bound](https://doi.org/10.1112/blms/3.2.169)

For a single interval, or overlapping intervals, the trimmed signed difference has degree less than $`2k`$. For disjoint intervals, if the two blocks both vanish at $`\alpha`$, its degree is less than $`k`$. Otherwise both are nonzero there. Apply the conjugation $`\alpha\mapsto1/\alpha`$ to the relation $`A(\alpha)=-\alpha^mB(\alpha)`$ and multiply. Thus $`\alpha`$ annihilates the difference of the two autocorrelations. If that difference is nonzero, clearing its Laurent monomial gives $`d\le 2k`$. Whenever $`d\le2k`$, Dobrowolski's bound and finiteness in bounded degree give $`H\gg g(k)`$. This contradicts the assumed small $`h`$ and proves (2). [Dobrowolski's inequality](https://doi.org/10.4064/aa-34-4-391-401)

## Equal autocorrelations at arbitrary separation

Suppose the autocorrelations coincide identically. Remove any zeros at zero from both blocks, adjusting $`m`$ and switching the two terms if necessary. We may choose the lower and upper occupied blocks so that the adjusted exponent $`m`$ is their positive separation of starting sites. The reduced rational function $`R=-A/B`$ satisfies $`R(T)R(1/T)=1`$ and $`\alpha^m=R(\alpha)`$. A monomial $`R`$ would be $`\pm T^s`$ with $`|s|<k`$, and the relation would force torsion unless the entire trimmed word were zero. Thus we need only nonmonomial $`R`$.

There is a number $`\delta=\exp(-C k\ln(2k))`$, for an absolute $`C`$, such that every nonzero zero and pole of reduced $`R`$ satisfies $`|\ln |\rho||\ge4\delta`$. First, a zero or pole on the circle is impossible: the real rational function has the same valuation at $`\rho`$ and $`\bar\rho=1/\rho`$, whereas the product identity makes their sum zero. For separation, form the squarefree part $`Q`$ of the product of the two trimmed blocks and their reversals. Up to sign it is monic, has degree $`D\le4k`$ and has $`M(Q)\le k^2`$, since each block has Mahler measure at most the Euclidean norm of its coefficients. If $`\rho`$ is a nonzero zero or pole of reduced $`R`$, then $`\rho`$ and $`1/\bar\rho`$ are distinct roots of $`Q`$. Their distance is at least $`\exp(-C_1 k\ln(2k))`$. To see this directly, use the ordinary Vandermonde determinant on the $`D`$ roots. Its modulus is at least one by the nonzero integral discriminant. Replace one of the two rows by their difference divided by $`\rho-1/\bar\rho`$. The norm of the divided row is at most $`D^{3/2}\max(1,|\rho|,|\rho|^{-1})^D`$, by the finite geometric sum in each entry. Every other row has norm at most $`\sqrt D\max(1,|z|)^D`$. Hadamard's inequality bounds the new determinant by $`D^{D/2+1} M(Q)^{2D}`$. This proves the separation claim, and $`|\rho-1/\bar\rho|=2|\sinh(\ln|\rho|)|`$ gives the claimed bound on logarithmic radii after increasing $`C`$.

On the annulus $`|\ln|z||\le\delta`$, the logarithmic derivative over the zeros and poles gives $`|zR'(z)/R(z)|\le C_2 k/\delta`$. Indeed each summand $`z/(z-\rho)`$ is $`O(1/\delta)`$ by the radial separation. On the circle $`|R|=1`$. Integration on each radial segment now gives

```math
          |\ln|R(z)||\le(C_2k/\delta)|\ln|z|| .
```

Choose an exterior conjugate $`z`$ of the nontorsion unit $`\alpha`$. If $`m>C_2k/\delta`$, its relation $`z^m=R(z)`$ excludes $`0<\ln|z|\le\delta`$, hence $`H>\delta`$. If $`m\le C_2k/\delta`$, the degree satisfies $`d\le m+k\le\exp(C_3 k\ln(2k))`$. Dobrowolski gives $`H\gg (k\ln(2k))^{-3}`$ already. Both branches imply $`H\ge\exp(-C_4 k\ln(2k))`$. Using $`H\ll_\kappa h`$ proves (1).

For a fixed pair of blocks, the same proof can use their actual radial separation. If all uncancelled zeros and poles have $`|\ln |\rho||\ge4\delta'`$ with $`0<\delta'\le1/4`$, then either the source measure has $`H>\delta'`$ or its degree is $`O(k/\delta')`$, irrespective of the separation of the blocks. This distinction determines whether the fine radial geometry of a particular collision can improve (1).

## The quotient determined by a pair of intervals

There is additional rigidity in the range $`h<c_\kappa g(k)`$. Here $`d>2k`$ and a single native label lifts all the two-block collisions. Fix two disjoint $`k`$-site intervals and their separation $`m`$. If there is any collision, write $`R=-A/B`$ from it in reduced form. Every other nontrivial collision $`C(\alpha)+\alpha^m E(\alpha)=0`$ across the same two intervals satisfies $`AE=BC`$ as a polynomial identity. Indeed this polynomial vanishes at $`\alpha`$ and has degree below $`2k`$. Thus all these pairs give the same rational function $`R`$. It satisfies $`R(T)R(1/T)=1`$, so $`R(1)=\pm1`$; cancellation has already removed any zero or pole at one. If two binary words on those intervals represent the same residue, the signed changes in their two Hamming weights satisfy

```math
            \Delta w_1+R(1)\Delta w_2=0 .
```

The sign is fixed by the two intervals and multiplier, independently of the colliding words. More generally all these differences have the exact identity $`C(T)+R(T)E(T)=0`$ over the rationals. This local constraint does not ensure that an arbitrary high-order multiplier has a collision on intervals of bounded length.
