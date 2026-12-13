# Recovering every ordinary binary multiplicity from the squared Fourier spectrum

Let $p$ be an odd prime, $m=\lceil\log_2 p\rceil$, and $B=2^m$. Let $a_0,\ldots,a_{m-1}\in\mathbb F_p$ be arbitrary, with at least one entry nonzero. Taking $a_j=x^j$ gives the ordinary subset-sum problem for a prime multiplier. Subtract $\tfrac12\sum_j a_j$ from each binary endpoint, and let $n_z$ count the words at centered endpoint $z$. In the ring $\mathbb Z[T]/(T^p-1)$ set

```math
 N(T)=\sum_z n_z T^z
      =\prod_{j\lt m}(T^{a_j/2}+T^{-a_j/2}),
 \qquad D(T)=N(T)N(T^{-1}).
```

Exponents and their halves are in $\mathbb F_p$. The coefficients of $D$ count pairs of words with a prescribed difference. Write $D_z$ for these integers and set

```math
 f(k)=\prod_{j\lt m}\cos^2(\pi k a_j/p).
```

## An exact inverse in the finite group

In $\mathbb F_p[T]/(T^p-1)$ one has

```math
                 N(T)=B^{-1}D(T)^{(p+1)/2}.
```

Indeed centering gives $N(T)=N(T^{-1})$, hence $D=N^2$. Frobenius gives $N(T)^p=\sum_z n_z^pT^{pz}=B$ in the ring. Thus $D^{(p+1)/2}=N^{p+1}=BN$ there. Fixing all bits except a bit with nonzero $a_j$ gives two distinct endpoints, so every $n_z$ belongs to $[0,B/2]$. Since $B/2<p$, the least nonnegative residues of the coefficients on the right are the **integer** counts of the original centered words. The uncentered support is a translate and has the same size.

The inverse needs only the difference counts modulo $p$. It consists of one exponentiation in the finite group algebra, which can be computed by repeated squaring. This reduces the ordinary growth question to the Hamming weight of an explicit cyclic convolution power. Obtaining a uniform lower bound for that weight remains necessary.

## How accurately labeled annuli determine the ordinary word

Let $\zeta=e^{2\pi i/p}$. Fourier inversion gives

```math
       D_z=\frac{B^2}{p}\sum_{k\in\mathbb F_p} f(k)\zeta^{-kz}.
```

Given real labeled approximations $\widetilde f(k)$ satisfying

```math
       \frac1p\sum_k |\widetilde f(k)-f(k)|<\frac{1}{2B^2},
```

round the real parts of the inverse transform of $B^2\widetilde f$ to the nearest integer. The error bound holds simultaneously at every $z$, so this recovers each $D_z$ and the finite group inverse recovers every $n_z$. For example one can drop all values below $1/(4B^2)$ and approximate the retained values within $1/(4B^2)$. It suffices to record each retained character's bin with this width. Since $p<B<2p$, the required accuracy is of order $p^{-2}$.

## Exact counts in sufficiently fine unlabeled annuli

Each $B^2f(k)$ for $k\ne0$ is the value $D(\zeta^k)$ of an integer polynomial, and all such values are conjugate under $\zeta\mapsto\zeta^j$, $j\in\mathbb F_p^\times$. Consequently a single **exact algebraic value** from a nontrivial character determines the full list via Galois conjugation, up to relabeling $k\mapsto jk$. Relabeling dilates the reconstructed ordinary endpoints. Their cardinality and multiplicity histogram are therefore determined by that single value. This also proves that the exact unlabeled squared spectrum determines the histogram.

There is an explicit, weaker precision guarantee for unlabeled data. Compare any two lists at the same $p,m$. Every difference $B^2(f(k)-f'(k'))$ at nonzero frequencies is an algebraic integer in the maximal real subfield of $\mathbb Q(\zeta)$, of degree $(p-1)/2$. Each conjugate has absolute magnitude at most $B^2$ since both normalized squared Fourier values are in $[0,1]$. A nonzero difference has nonzero integral norm, so

```math
               |f(k)-f'(k')|\ge B^{-(p-1)}.
```

Thus if the two finite lists share an occupied unlabeled bin of width strictly below $B^{-(p-1)}$ among the nontrivial characters, they have equal multiplicity histograms. A nontrivial character cannot give $f(k)=1$ because the list contains a nonzero generator. Restricting to nontrivial frequencies removes the trivial isolated value. The larger precision allowance for labeled annuli uses integer Fourier inversion directly.
