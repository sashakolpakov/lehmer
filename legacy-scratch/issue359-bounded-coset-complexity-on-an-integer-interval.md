# An extension bound for integer Fourier coefficients on an interval

Use normalized Haar measure on the circle and write $\widehat\mu(j)=\int e^{-ij\theta}\,d\mu(\theta)$. An arithmetic coset in $\mathbb Z$ is a class modulo a positive integer or a singleton. Count repetitions separately. For each $M\ge1$ there is a finite $F(M)$ with the following property. If a complex measure $\mu$ has $\|\mu\|\le M$ and $\widehat\mu(j)\in\mathbb Z$ for $|j|\le N$, its values on the entire closed integer interval $[-N,N]$ are a sum of at most $F(M)$ signed arithmetic-coset indicators. The resulting extension is integer-valued on all of $\mathbb Z$ and has Fourier–Stieltjes norm at most $F(M)$. The central-interval constants below have no numerical formula here.

## A central interval of proportional length

There exist integers $C\ge2$ and $s\ge1$, depending only on $M$, such that at most $s$ signed arithmetic cosets suffice on $[-b,b]$ for $b=\lfloor N/C\rfloor$. Otherwise, for each integer $l\ge2$ take a counterexample with $C=s=l$. Write $N_l$ for its radius, $b_l=\lfloor N_l/l\rfloor$, and $f_l=\widehat\mu_l$. At most $(2b_l+1)\lfloor M\rfloor$ signed singletons suffice on its central interval, so $b_l\to\infty$. Each fixed box $[-Rb_l,Rb_l]$ lies in the given interval for all $l\ge R$.

Fix a nonprincipal ultrafilter and call its member sets large. In the ultrapower of $\mathbb Z$, take the discrete abelian group $\Gamma$ of elements $x=[x_l]$ with $|x_l|\le Rb_l$ on a large set for some ordinary $R$. The ultralimit $f(x)$ of $f_l(x_l)$ is an integer attained on a large set. This function belongs to $B(\Gamma)$. Indeed decompose each complex measure into the positive and negative parts of its real and imaginary parts. For each of the four positive families the ultralimit of the transforms is positive definite on every finite tuple, by the Gram inequality. Bochner's theorem gives the assertion.

Polynomial interpolation on the finite image of $f$ puts each level indicator in $B(\Gamma)$. Cohen's idempotent theorem puts its level set in the coset ring. Schreiber's Lemma 1.2 allows the cosets generating that level set to be chosen as finite Boolean combinations of translates of the level set itself. Inclusion–exclusion therefore expresses $f$ as a fixed finite signed sum of cosets each defined by a Boolean combination of translates of level sets. Intersections appearing in the expansion are again cosets or empty and retain this definability. [Cohen's idempotent theorem](https://doi.org/10.2307/2372731). [Schreiber, §1.2](https://msp.org/pjm/1970/32-3/pjm-v32-n3-p24-s.pdf).

For a constituent $x+H$, translate its Boolean formula to one for $H$. Represent all translation parameters by integer sequences of size $O_{\mathcal U}(b_l)$. Reading the formula in the $l$th coordinate, using equality of $f_l$ to the specified integers, gives a set $H_l\subseteq\mathbb Z$. For each fixed $R$, on a large set it contains zero and is closed under subtraction whenever both operands and their difference lie in $[-Rb_l,Rb_l]$. A sequence of counterexamples in the box would violate the subgroup law in $H$. If $H=\{0\}$, the same selection argument gives equality with $\{0\}$ on each fixed box on a large set.

Otherwise choose a positive element of $H$ represented within $C_H b_l$ for fixed $C_H$. On a large set let $q_l$ be the least positive member of $H_l$ up to $C_H b_l$. For each fixed $R\ge C_H$, the simultaneous subtraction rule gives $H_l\cap[-Rb_l,Rb_l]=q_l\mathbb Z\cap[-Rb_l,Rb_l]$ on a large set. It gives both signs and every multiple up to the boundary. Repeated subtraction from any positive member leaves a nonnegative member below $q_l$, hence zero. Choose $R$ large enough to absorb the translation $x_l$ and transfer back to the coset on $[-b_l,b_l]$. A final counterexample selection in this box shows that the sum of the resulting ordinary arithmetic-coset indicators agrees everywhere there with $f_l$ on a large set. The number of summands is fixed, contradicting the choice of the examples.

## Reaching the endpoints

Let $g$ be the central coset sum, extended to all of $\mathbb Z$. A class $a+q\mathbb Z$ is the transform of $e^{ia\theta}$ times Haar probability on the $q$th roots of unity. A singleton $\{a\}$ uses $e^{ia\theta}$ times circle Haar probability. Thus $g=\widehat\sigma$ with $\|\sigma\|\le s$. The residual $\lambda=\mu-\sigma$ has norm at most $M+s$, zero coefficients on $[-b,b]$ and integer coefficients on $[-N,N]$.

For $N=0$ the central representation already suffices. For $N\ge1$ put
$$
 w=(b+1)^{-1}1_{[b+1,N+b]}*1_{[-b,0]},\qquad W(\theta)=\sum_j w(j)e^{ij\theta},
$$
using discrete convolution and integer intervals. Its support is $[1,N+b]$ and $w=1$ on $[b+1,N]$, including the case $b=0$. By Cauchy–Schwarz and Parseval applied to the product of the two interval kernels, $\|W\|_1\le\sqrt{N/(b+1)}\le\sqrt C$. The analytic polynomial $P=W*\lambda$ on the circle has $\|P\|_1\le\sqrt C(M+s)$. All its coefficients through $N$ agree with the residual on $[0,N]$. The initial transition multiplies zeros. The unrestricted transition starts strictly after $N$.

For a polynomial with nonzero frequencies $n_1<\cdots<n_J$, the strong McGehee–Pigno–Smith inequality gives $\sum_{i=1}^J|\widehat P(n_i)|/i\le C_0\|P\|_1$ with an absolute constant. If the residual has $A$ nonzero positive sites through $N$, these give its first $A$ terms, each with numerator at least one. Thus $\log(1+A)\le C_0\sqrt C(M+s)$. Reflecting $\lambda$ gives the same bound on the negative side. Each exceptional coefficient costs at most $\lfloor M+s\rfloor$ signed singletons. In particular one can take
$$
 F(M)=s+2\lceil M+s\rceil\lceil\exp(C_0\sqrt C(M+s))\rceil .
$$
[McGehee, Pigno and Smith, Theorem 1](https://annals.math.princeton.edu/1981/113-3/p09).

## Toeplitz matrices and the interlacing moments

An integral positive semidefinite Toeplitz matrix has the required extension by a positive measure of mass its diagonal. Realize it by Gram vectors and extend the isometry shifting their initial segment to their terminal segment to a unitary on the joint span. Its spectral measure at the first vector represents the specified moments.

For an integral interlacing prefix at level $k$, the second differences on $[-m,m]$ satisfy $r_j=2a\cosh(jh)+\widehat\nu(j)$, $\nu\ge0$, $\|\nu\|=2(k-a)$. The finite curvature estimate gives $a e^{mh}\le e^{C_k}$ for all sufficiently small $h$, uniformly over the given prefix. With $P_{e^{-h}}$ the Poisson probability on the circle, the real measure $d\psi=e^{mh}\cos(m\theta)\,dP_{e^{-h}}(\theta)$ satisfies
$$
 \widehat\psi(j)=\tfrac12e^{mh}(e^{-h|j-m|}+e^{-h|j+m|})=\cosh(jh)
 \qquad(|j|\le m),\qquad \|\psi\|\le e^{mh}.
$$
Thus the complete finite sequence $r_j$ agrees exactly with at most $F(2k+2e^{C_k})$ signed arithmetic cosets, by applying the theorem to $\nu+2a\psi$. This includes both terminal second differences. The constant is uniform in $h,m$ at fixed $k$.

## Related results

Svensson and Yamaguchi prove integer Fourier–Stieltjes extension theorems for convex domains and their inverse images. Yamaguchi's Corollary 3.2 gives existence of an integer-valued extension. On each fixed finite integer interval existence alone also follows by singleton interpolation. The bound proved above depends only on the norm of the given interpolant. Green and Sanders give explicit bounds for functions already integer-valued on the entire dual group. [Svensson](https://www.mscand.dk/article/view/11798). [Yamaguchi, Corollary 3.2](https://www.mscand.dk/article/download/12045/10061/31000#page=7). [Green and Sanders](https://annals.math.princeton.edu/2008/168-3/p09).

Klemes's Lemmas 2 and 5 use ordered McGehee–Pigno–Smith tests to compare support counts in intervals for Hardy-space multipliers. The endpoint step above uses this localization principle after finding a central interval of exact agreement. Goh and Hatami study bounded Schur multiplier norm for unrestricted Boolean matrices, with a conjecture about signed sums of block matrices. The hypotheses used here are bounded Fourier–Stieltjes interpolation norm and integral data throughout an interval. [Klemes, Part I, Lemmas 2 and 5](https://thesis.caltech.edu/11349/1/Klemes_I_1985.pdf). [Goh and Hatami](https://doi.org/10.1093/imrn/rnaf356).

## A finite test for periodicity of an active recurrence

Let \(S\) denote forward shift, and let \(v:\mathbb Z\to\mathbb C\) satisfy \(P(S)v=0\) for a polynomial of degree \(d\ge1\) with \(P(0)\ne0\). Suppose that, on \(L\) consecutive sites, \(v\) agrees with a sum of at most \(s\ge1\) signed arithmetic-coset indicators. With \(A=8(s+1)^2\), the following length suffices:
\[
                    L\ge A^{s+1}d .
\]
Then \(v\) agrees on all of \(\mathbb Z\) with the sum of a subcollection of the periodic terms. Each retained period is at most \(A^s d\).

To see this, put \(t_j=A^j d\) for \(0\le j\le s+1\). One of the \(s+1\) disjoint bands \((t_j,t_{j+1}]\) contains none of the finite periods. Write \(t=t_j\). Retain the periodic terms of period at most \(t\), and denote their sum by \(g\). Each remaining term is a singleton or has period greater than \(At\), so their supports hit at most \(sL/(At)+s\) sites of the window. Split it into consecutive disjoint blocks of \(D=d+s t\) sites, dropping any final incomplete block. Put \(X=L/D\). Since \(D\le(s+1)t\) and \(L\ge At\), we have \(X\ge8(s+1)\) and
\[
            sL/(At)+s\le X/8+s\le X/4<\lfloor X\rfloor .
\]
At least one complete block therefore contains no hit. On it \(v-g\) vanishes for \(D\) consecutive sites. The polynomial \(P(T)\prod_q(T^q-1)\), with one factor for each retained term, annihilates \(v-g\), has nonzero constant term and degree at most \(D\). Its recurrence propagates these zeros in both directions. This proves the global identity, including the case where the retained sum is empty.

In particular, take \(s=\max(1,\lceil F(M)\rceil)\). Suppose \(v\) takes integer values on a window of at least \(A^{s+1}d+1\) consecutive sites, and its values there are the Fourier coefficients of a complex measure of norm at most \(M\). Discard at most one site to obtain an odd-length interval and translate it to be centered at zero. Translation modulates the measure and preserves its norm. The interval theorem and the preceding argument apply. Thus the **active minimal recurrence**, the monic polynomial of least degree annihilating \(v\), divides \(\operatorname{lcm}_q(T^q-1)\) over the retained periods. It has only simple roots of unity. The zero sequence has annihilator \(1\), and periodic components are allowed. An unused root of an initially supplied \(P\) imposes no restriction. In particular, a genuinely active non-torsion root or a repeated active root excludes such a window. The length is explicit in the coset count \(s\); its dependence on the interpolation norm \(M\) remains ineffective.
