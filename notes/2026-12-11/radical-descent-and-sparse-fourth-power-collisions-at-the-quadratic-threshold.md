# Radical descent and sparse fourth-power collisions at the quadratic threshold

Let $`u=(\ln 2)/4`$ and let $`z=b^2`$ be a nontorsion algebraic unit with $`\mathbb Q(b)=\mathbb Q(z)`$. Write $`K_m(z)`$ for the number of binary sums in positions zero through $`m-1`$ and $`g(z)=\inf_{m\ge1}m^{-1}\ln K_m(z)`$. Submultiplicativity makes this infimum a limit. Suppose $`K_m(z)< e^{um}`$ at some width. These are precisely the characteristic-zero sources of positive quadratic excess. The unresolved interval is $`2^{1/8}\le M(b)<1.0905181`$. Every source in this interval with a real embedding has a binary collision at $`z^4`$, and every such collision changes **at least six digits**. The same restriction holds for every source with $`\mathbb Q(z)=\mathbb Q(z^4)`$. [Measure and width bounds](how-close-the-quadratic-character-test-comes-to-the-exact-mahler-threshold.md)

## Descending the radical

Choose $`N`$ divisible by the orders of the root-of-unity quotients among the conjugates of $`z`$. The field $`K=\mathbb Q(z^N)`$ is contained in $`\mathbb Q(z^j)`$ for every $`j\ge1`$. Indeed equality of the $`j`$-th powers of two conjugates implies equality of their $`N`$-th powers, which proves the inclusion by the stabilizers in a normal closure. Put $`F=K\mathbb Q^{\mathrm{ab}}`$. Let $`\ell`$ be the least positive integer with $`\gamma=z^\ell\in F`$. The extension $`F(z)/F`$ is Galois because it contains every root of $`X^\ell-\gamma`$. The ratios $`\sigma(z)/z`$ form a subgroup of the $`\ell`$-th roots of unity. If its order were $`h<\ell`$, then $`z^h\in F`$. Hence the degree over $`F`$ is $`\ell`$. The polynomial $`X^\ell-\gamma`$ is also irreducible over $`\mathbb Q(\gamma)`$.

Taking the relative norm in $`\mathbb Q(z)/\mathbb Q(\gamma)`$ gives the new source

```math
 \delta=(-1)^{\ell+1}\gamma
       =N_{\mathbb Q(z)/\mathbb Q(\gamma)}(b)^2,\qquad M(\delta)=M(z).
```

The norm on the right belongs to $`\mathbb Q(\gamma)=\mathbb Q(\delta)`$ and generates it because its square does. The measure identity follows from the degree ratio and the absolute height formula $`h(z^\ell)=\ell h(z)`$. At width $`m`$ the positions in residue class $`j\bmod\ell`$ form a binary word of length $`n_j`$ in base $`\gamma`$. Linear independence of the first $`\ell`$ powers of $`z`$ over $`\mathbb Q(\gamma)`$ gives

```math
              K_m(z)=\prod_{j=0}^{\ell-1}K_{n_j}(\gamma)
                    =\prod_{j=0}^{\ell-1}K_{n_j}(\delta).
```

Here $`K_0=1`$, and changing the sign of a base preserves each support size by complementing the odd digits. Thus $`g(\delta)=g(z)`$. Whenever width $`m`$ qualifies, a positive width at most $`\lceil m/\ell\rceil`$ qualifies for $`\delta`$. Both sources have the same stable power field since $`\delta^{2N}=z^{2\ell N}`$ generates $`K`$ and every power of $`\delta`$ generates a field containing $`K`$ (the sign is rational). Consequently $`\delta\in F`$, and selecting a witness of least degree allows us to impose $`z\in F`$.

For a witness in $`F`$ with a real embedding one even has $`\mathbb Q(z)=K`$. Work in the chosen real embedding. The finite extension $`\mathbb Q(z)/K`$ is abelian as a subextension of $`F/K`$. All relative conjugates of $`b`$ are therefore real. Their squares are positive, and their ratios to $`z`$ after squaring are roots of unity since $`z^N\in K`$. All those squares are equal, proving the assertion.

## Fourth powers before descent

For every original square source, and every integer $`j\ge1`$, the degree $`[\mathbb Q(z):\mathbb Q(z^{2^j})]`$ is at most two. When this degree is two, $`i\in\mathbb Q(z)`$. Indeed the chain of successive square roots from $`z^{2^j}`$ through $`z`$ to $`b`$ splits at the last edge. Any such chain has at most one quadratic extension, which introduces $`i`$. The short argument compares the coefficients in $`v=(A+Bv)^2`$ whenever $`v^2=x`$ generates an extension just before a split. [Proof for dyadic chains](testing-a-fixed-binary-rate-with-one-quadratic-character.md#a-path-ending-in-a-split)

In particular any source with a real embedding has $`\mathbb Q(z)=\mathbb Q(z^4)`$ even before descent. In this case, and whenever the two fields agree, $`\beta=z^4=b^8`$ has $`M(\beta)=M(b)^8\ge2`$ throughout the interval. The inequality $`K_n(z^4)\le K_{4n}(z)`$ shows $`g(z^4)\le4g(z)<\ln 2`$ for every source. Hence $`\beta`$ annihilates some nonzero polynomial $`W`$ with coefficients in $`\{-1,0,1\}`$. Cancel initial zero coefficients and normalize the overall sign to make $`W`$ monic.

## Excluding sparse collisions

Suppose $`M(\beta)\ge2`$ as above. The minimal polynomial of $`b`$ is reciprocal by Smyth's nonreciprocal lower bound, because $`M(b)`$ is below the plastic constant $`\vartheta`$, the real root of $`X^3-X-1`$. Consequently the minimal polynomial $`P`$ of $`\beta=b^8`$ is reciprocal as well, by applying a conjugation carrying $`b`$ to $`b^{-1}`$. For a relation $`W=PQ`$ with $`s`$ nonzero coefficients, Jensen's inequality and Parseval give $`M(W)<\sqrt{s}`$. Strictness follows because the squared modulus of a nonmonomial Laurent polynomial with nonzero endpoint coefficients has a nonzero outer Fourier coefficient. Thus $`s\ge5`$. If $`s\le7`$, then $`M(Q)<\sqrt{7}/2<\vartheta`$. The last comparison follows on substituting $`\sqrt{7}/2`$ into $`X^3-X-1`$ and using $`3\sqrt{7}<8`$. All irreducible factors of $`Q`$ are reciprocal up to sign by the same theorem. It follows that $`W`$ is reciprocal or antireciprocal. At odd $`s`$ it must be reciprocal because negation under reversal forces the central coefficient to vanish. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

Every reciprocal signed pentanomial has Mahler measure less than $`1.996`$, contradicting $`M(W)\ge2`$ at $`s=5`$. To verify the uniform bound, center the pentanomial at its middle coefficient and normalize that coefficient to one. On the circle its absolute value is the absolute value of

```math
             f(t)=1+2a\cos(jt)+2b\cos(kt),
       \qquad a,b\in\{-1,1\},\qquad 1\le j<k.
```

One can assume $`(j,k)=1`$ by invariance of circle measure under integer dilation. With $`\mathbb E`$ denoting the normalized circle integral, the logarithmic series gives

```math
 \ln M(W)\le\ln 5-\frac12
        \sum_{h=1}^{16}\frac{\mathbb E(1-f(t)^2/25)^h}{h}.
```

For the exact minimum of the sum take $`D=1+X+X^{-1}+Y+Y^{-1}`$ and form $`A=\sum_{h=1}^{16}(1-D^2/25)^h/h`$. Its exponent vectors have $`|v_1|+|v_2|\le32`$. Under $`X=a e^{ijt},Y=b e^{ikt}`$ a monomial contributes only if $`(v_1,v_2)=t'(k,-j)`$ for an integer $`t'`$. At $`j+k>32`$ the sum is the ordinary constant coefficient of $`A`$. All other cases are obtained by adding twice the positive-$`t'`$ coefficients with signs $`(a^k b^j)^{t'}`$, by symmetry. The finite minimum over reduced pairs and signs is

```math
 \frac{308303982663518465340653093}{167805701494216918945312500}
       >\frac{11}{6},
```

attained at $`(j,k)=(1,2)`$ and $`a^k b^j=-1`$. If this minimum is $`v`$, the first nine terms of the exponential at $`v/2`$ sum to more than $`1250/499`$. Thus $`5e^{-v/2}<1.996`$. The accompanying standard-library Python calculation checks both the exact minimum and this rational comparison. Run `python3 verify_reciprocal_signed_pentanomials.py` in this directory. [Exact coefficient certificate](verify_reciprocal_signed_pentanomials.py)

It follows that every two colliding binary words at stride four differ in at least six positions. At distances six and seven the normalized difference has reversal symmetry up to sign. These restrictions hold at every width in the equal-field case. A uniform bound on collisions of higher weight and the possibility of a positive quadratic contributor in the unresolved interval remain open.
