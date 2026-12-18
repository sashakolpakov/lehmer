# Retaining the lattice cost on a random mask of the ordinary powers

Take any prime $p$, any $x\ne0$ modulo $p$ and any width $n\ge2$. Put $F=[0,n)\cap\mathbb Z$ and $Y_I=\sum_{i\in I}X_i x^i$ for independent fair bits $X_i$. Write $Y=Y_F$ and $\mu=\mathcal L(Y)$. The estimates also hold with $x^i$ replaced by the successive images of one element under an automorphism of an abelian group. This includes simultaneous Hasse readings at a nonzero multiplier by working modulo $(T-x)^j$.

For $I\subseteq F$ let $\Lambda_I$ consist of the integer relations on the indicated sites, and let
~~~math
     B_t(I)=\min_{M\subseteq\Lambda_I}
         \big((|I|-\mathop{\mathrm{rank}}M)t+\ln\det M\big),
       \qquad B=B_u(F),\quad u=\ln\sqrt2,\quad b=B/n .
~~~
Use covolumes in the real spans and $\det 0=1$. Assume $b>0$ is sufficiently small, set $L=\ln(1/b)$ and put $\eta=(1+\ln\ln L)/L$. All constants are absolute.

**Theorem.** Retain each site independently with probability $\delta\in(0,1]$, giving a mask $I$. Then
~~~math
 \begin{aligned}
    0\le B-\mathbb E B_u(I)
       &\ll B\,\frac{1+\ln(1/\delta)}L,
    \\ \mathbb E\big[-\ln\max_y\Pr(Y_I=y\mid I)\big]
       &\ge B\left(1-C\frac{1+\ln\ln L+\ln(1/\delta)}L\right).
 \end{aligned}                                                        \tag{1}
~~~
In particular $\ln(1/\delta)=o(L)$ suffices to retain asymptotically the full entropy in expectation. At the original width every Rényi entropy of order at least one, including Shannon entropy and negative log peak, is
~~~math
                       B+O(B\eta).                                     \tag{2}
~~~
For the sum of $R$ independent copies of $Y$, the same assertion holds with error $O(B(\eta+(\ln R)/L))$. The estimates concern the actual binary law. For log support the [general upper bound is $2B$](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube).

In the prime field define $\widehat\mu(k)=\mathbb E e^{2\pi i kY/p}$ and let $\nu$ be the probability proportional to $|\widehat\mu(k)|^2$. In nats, with $\tau_a$ denoting translation by $a$,
~~~math
 \begin{aligned}
    \sum_{i\in F} I(X_i;Y)
     +\sum_{i\in F}\mathbb E_\nu\sin^2(\pi kx^i/p)&\ll B\eta,
    \\ \|\mu-\tau_{x^i}\mu\|_{\rm TV}^2
       &\ll \frac{B\eta}{1+\min(i,n-1-i)}.
 \end{aligned}                                                        \tag{3}
~~~
The second estimate holds in every individual direction. Thus in any fixed interior fraction of the interval the squared total variation is $o(b)$, uniformly even when the prime, multiplier and width vary together. The proof leaves open whether $b$ can approach zero under the order condition at $n=\lceil\log_2p\rceil$.

## What deleting one coordinate costs

We first work with any list of steps in an abelian group. Let $M_t(I)$ be the minimizer of largest rank, $`k_t(I)=|I|-\mathop{\mathrm{rank}}M_t(I)`$. A minimizer exists by discreteness of squared determinants in each rank. We use the [variational comparisons and isometric inclusion](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). In brief, every rank-$`j`$ orthogonal quotient of a minimizing lattice has covolume at most $e^{jt}$, by comparison with its kernel. Every positive rank-$`j`$ sublattice of the projection of $\Lambda_I$ off a largest-rank minimizer has covolume strictly greater than $e^{jt}$, by lifting and the tie rule. A minimizer is primitive in its kernel lattice. Thus an isometry carrying a minimizing lattice into a second kernel at threshold at least $t$ carries it into the second chosen minimizer. Otherwise projection would contract an orthogonal quotient in violation of these bounds. In particular the chosen minimizer is unique and is nested under either adding sites or increasing $t$.

The function $B_t(I)$ is piecewise linear in $t$, with right derivative $k_t(I)$. Call a coordinate active when some member of $M_t(I)$ is nonzero there. Write $E_t$ for the active set and put
~~~math
                    k_t^+=|E_t|-\mathop{\mathrm{rank}} M_t(I),
              \qquad k_t^-=|I|-|E_t| .
~~~
In the next estimates suppress $I$ in this notation. For $i\in E_t$ let $p_i(t)$ be one minus the squared length of the orthogonal projection of $e_i$ onto the span of $M_t(I)$. For $t<\ln 2$, the image of $M_t(I)$ at coordinate $i$ is $\mathbb Z$. Indeed if it were $g\mathbb Z$, $g>0$, the rank-one quotient would have length $g/\sqrt{1-p_i(t)}\le e^t$. Consequently
~~~math
 \sum_{i\in E_t}p_i(t)=k_t^+,\qquad
 k_t^+\ln\frac1{1-e^{-2t}}\le 2\ln\det M_t(I).                          \tag{4}
~~~
The sum is a trace. For the bound, project the coordinate lattice on the active sites off the minimizing span. Its covolume is the reciprocal of the covolume of the saturation of $M_t(I)$ in these integer coordinates, by extending a basis of the saturation to an integer basis. In particular it is at least $1/\det M_t(I)$. Each projected coordinate vector has length at most $\sqrt{1-e^{-2t}}$. Use Hadamard on $k_t^+$ independent ones.

Let $`d_i(t)=B_t(I)-B_t(I\setminus\{i\})`$. Then $0\le d_i(t)\le t$ by intersecting a minimizer with the deletion hyperplane or padding a smaller minimizer. In the former argument any rank-one loss has orthogonal quotient length at least one by integrality. If $0\le s\le t<\ln2$ and $i\in E_s$, we claim
~~~math
             d_i(t)\le\max\left\{-\tfrac12\ln(1-p_i(s)),\,2s-t\right\}
                        \le s.                                        \tag{5}
~~~

Put $M=M_t(I)$, $`N=M_t(I\setminus\{i\})`$ padded by zero, and $A=M_s(I)$. Both $N$ and $A$ lie in $M$. The quotient $J=M/N$ in orthogonal coordinates has rank $j\ge1$. The image of $A$ there has some rank $\ell\ge1$, and
~~~math
                  d_i(t)=\ln\det J-(j-1)t .
~~~
The image has determinant at most $e^{s\ell}$, since projection contracts the orthogonal quotient of $A$ by $A\cap N$. The orthogonal quotient of $J$ off that image has determinant at most $e^{(j-\ell)t}$, being an orthogonal quotient of $M$. Their determinants multiply to at least $\det J$, with an index factor if the image is not primitive. For $\ell\ge2$ this gives $d_i(t)\le t-\ell(t-s)\le2s-t$. For $\ell=1$, the kernel $A\cap N$ is exactly the kernel in $A$ of coordinate $i$, by rank and primitivity. The first determinant bound can then be replaced by $1/\sqrt{1-p_i(s)}$. This proves (5).

Take $s=t/2$, $0<t\le\sqrt b$. For active $i$ at $s$ the first term on the right of (5) is $O(p_i(s))$. By (4) their total deletion cost is $O(B/L)$ since $B_s(I)\le B$. For all other sites let $\rho_i$ be the first threshold of activity, possibly infinite. The finite list of possible optimizing ranks and the tie rule ensure activity at a finite first threshold. By (5) at that threshold or the trivial bound, $d_i(t)\le\min(t,\rho_i)$. Now
~~~math
 \begin{aligned}
   \sum_{i\notin E_s}(\min(t,\rho_i)-s)
      &=\int_s^t k_v^-\,dv\le B_t(I)-B_s(I),
               \\ s k_s^-&\le2(B_s(I)-B_{s/2}(I)).
 \end{aligned}
~~~
The second line follows from monotonicity of activity. We obtain, for every mask,
~~~math
    \boxed{\displaystyle
       \sum_{i\in I} d_i(t)\le CB/L+2(B_t(I)-B_{t/4}(I)).}              \tag{6}
~~~

## Integrating the deletion estimate

Here we use the shifts of the full word. For $4b\le t\le\sqrt b$, the first $m=\lfloor n/2\rfloor$ sites have nonzero minimizing lattice since $mt>B$. Its active sites include both ends. Indeed if the first coordinate were unused, shifting this lattice one position left would carry it isometrically into the same relation kernel, hence into the same minimizer. This contradicts its least active position. The other end follows by shifting right. Translating into all length-$`m`$ subintervals of $F$ gives activity at every site of $M_t(F)$. Thus (4) gives $k_t(F)\ll B/L$. In particular, using concavity up to $u$,
~~~math
                 B-B_t(F)\ll B/L,\qquad k_u(F)\ll B/L.                 \tag{7}
~~~

Let $I_z$ retain the sites independently with probability $e^{-z}$. For any set function $f$, differentiation of the finite expectation gives
~~~math
   \frac{d}{dz}\mathbb E f(I_z)
        =-\mathbb E\sum_{i\in I_z}\big(f(I_z)-f(I_z\setminus\{i\})\big).
~~~
Put $t_j=4^{-j}\sqrt b$ and $f_j(z)=B-\mathbb E B_{t_j}(I_z)$. Let $J$ be the largest index with $t_J\ge4b$, so $J\asymp L$. By (6) and (7),
~~~math
   f_j'(z)\le CB/L+2(f_{j+1}(z)-f_j(z))\quad(0\le j\lt J),\qquad
                    f_j(0)\le CB/L\quad(0\le j\le J).
~~~
With $f_J(z)\le B$ this implies
~~~math
             f_0(z)\le CB(1+z)/L+B\Pr(\mathop{\mathrm{Pois}}(2z)\ge J).
~~~
Indeed the same expression with $J-j$ in the tail is a supersolution at index $j$ by direct differentiation. Compare successively from the last index using the integrating factor $e^{2z}$. Markov's inequality bounds the tail by $2z/J$. Since $u\ge t_0$, this proves the first part of (1). We also have
~~~math
             \mathbb E k_u(I_z)
               \le\frac{f_0(z)}{u-t_0}\ll B(1+z)/L .                   \tag{8}
~~~

## From a thinned lattice to the ordinary binary law

Work in the subgroup generated by the sites, with Haar probability on its character group. Write $\theta_i$ for the value of a character on site $i$ in turns, so the absolute characteristic function of $Y_I$ is $\Phi_I=\prod_{i\in I}|\cos(\pi\theta_i)|$. We will use the following bound at a large integer $q$, uniform in $I$,
~~~math
          -\ln\int\Phi_I^q
               \ge B_u(I)-C k_u(I)-Ce^{-cq} B_u(I).                   \tag{9}
~~~

Here are details of the Gaussian estimate. Write $`\Theta_D(a)=\sum_{v\in D}e^{-\|v\|^2/(2a^2)}`$ for a lattice $D$. For $\sigma=\sqrt q/2$, integration of the logarithmic derivative of the cosine and Poisson summation give
~~~math
   |\cos(\pi y)|^q\le e^{-2\pi^2\sigma^2\|y\|_{\mathbb R/\mathbb Z}^2}
      \le\frac1{\Theta_{\mathbb Z}(\sigma)}
           \sum_{j\in\mathbb Z}e^{-j^2/(2\sigma^2)}e^{2\pi i j y}.
~~~
For the last inequality pair opposite dual translates about a nearest integer. Integrate the product to obtain $\Theta_{\Lambda_I}(\sigma)/\Theta_{\mathbb Z}(\sigma)^{|I|}$ as an upper bound.

Use $M=M_u(I)$, $k=k_u(I)$, $r=|I|-k$, and the orthogonal projection $\Gamma$ of $\Lambda_I$ off $M$. Translated Gaussian sums are maximal at zero, giving $\Theta_{\Lambda_I}(\sigma)\le\Theta_M(\sigma)\Theta_\Gamma(\sigma)$. Every sublattice of $\Gamma/\sqrt2$ has determinant at least one. Hence $\Theta_\Gamma(\sigma)\le(C\sigma)^k$ for $\sigma\ge1$ by the [stable lattice estimate (2)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at fixed width and Poisson summation to increase the width. The latter works since $`\Theta_D(\sigma)/\sigma^{\mathop{\mathrm{rank}}D}`$ is nonincreasing and $`\mathop{\mathrm{rank}}\Gamma\le k`$.

Every sublattice of $`\sqrt2 M^*`$ also has determinant at least one by duality of orthogonal quotients. The dual $`M^*`$ is spanned over the reals by the projections of the coordinate vectors onto the span of $M$, with lengths at most one. Apply [the relative estimate (4)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at $v=1/(2\pi\sigma)$ with fixed $a=1/\sqrt2$ to obtain
~~~math
         \ln\Theta_{M^*}(v)\le r\ln\Theta_{\mathbb Z}(v)
                                  +C e^{-cq}\ln\det M .
~~~
Indeed the proof there bounds the error coefficient by the larger of $-\ln(1-e^{-c_0 a^4/v^2})/\ln(1/a)$ and $\sup_{0<w\le v/a}w(\ln\Theta_{\mathbb Z})'(w)$. Both are $O(e^{-cq})$ by the one-dimensional series. By Poisson summation the log ratio $\ln(\Theta_M(\sigma)/\Theta_{\mathbb Z}(\sigma)^r)$ is therefore at most $-(1-Ce^{-cq})\ln\det M$. Since $\Theta_{\mathbb Z}(\sigma)\ge\sqrt{2\pi}\sigma$, these estimates give (9).

Given $I_z$, color its sites independently uniformly in $q$ colors, writing $J_l$ for the color classes. Hölder gives
~~~math
          -\ln\int\Phi_{I_z}
             \ge\frac1q\sum_{l=1}^q\left(-\ln\int\Phi_{J_l}^q\right).
~~~
Each class separately has the law of $I_{z+\ln q}$. Thus (8), (9) and the first part of (1) imply
~~~math
        \mathbb E\left[-\ln\int\Phi_{I_z}\right]
              \ge B\left(1-C\left(\frac{1+z+\ln q}{L}+e^{-cq}\right)\right).
                                                                          \tag{10}
~~~
Choose $q=\lceil C_1\ln L\rceil$ with $C_1$ sufficiently large. Fourier inversion bounds the peak by the integral, giving (1).

## Upper entropy estimate

Let $M=M_u(F)$, $k=k_u(F)$, and $M_0$ its saturation in $\mathbb Z^n$. The orthogonal projection $\pi$ off $M$ sends $\mathbb Z^n$ onto a lattice $D$ of rank $k$ and covolume $1/\det M_0$. For the sum $Z$ of $R$ independent binary digit vectors the endpoint of $Z$ can take at most $[M_0:M]$ values at a fixed projection. We claim
~~~math
         \mathsf H(\pi Z)\le \ln\det M_0+\tfrac k2\ln(C R).
~~~
For $k>0$ let $U$ be independent and uniform in a Voronoi cell of $D$ at zero. It has second moment at most $k/12$. In fact the projection of a vector uniform on the centered unit cube is Haar modulo $D$ because the projection induces a surjective homomorphism of tori. Choosing its shortest representative only decreases its norm. The cell translates have disjoint interiors, so the differential entropy of $\pi Z+U$ equals $\mathsf H(\pi Z)-\ln\det M_0$. Its covariance trace is at most $kR/4+k/12$. The Gaussian upper bound for differential entropy proves the claim. For $k=0$ it is immediate.

Adding the logarithm of the index gives Shannon entropy at most $B+O(k(1+\ln R))$ for the endpoint. Convolution does not increase a peak. Now (7), (10) at $z=0$, and the bounds on Rényi entropies between the two extremes give (2) and its extension to all $R$.

## Almost invariance for the single binary word

For fixed $I$, $\mathsf H(Y)-\mathsf H(Y_I)$ is the information in $Y$ about the bits outside $I$. Since the bits are independent, it is at least the sum of their separate mutual informations with $Y$, by the chain rule and conditioning. Average at $\delta=1/2$ and apply (1) and (2). This proves the information bound of (3).

In the prime case $\Phi_F=|\widehat\mu|$. By Jensen on the support of $\nu$,
~~~math
    \tfrac12\sum_i\mathbb E_\nu\sin^2(\pi kx^i/p)
         \le\mathbb E_\nu\ln(1/\Phi_F)
         \le\ln\frac{\int\Phi_F}{\int\Phi_F^2}\ll B\eta .
~~~
The last step uses (10) at $z=0$ for the numerator and (2) for collision entropy in the denominator. In particular by Plancherel the sum of the squared translation differences in $\ell^2$, divided by $`\|\mu\|_2^2`$, is $O(B\eta)$.

Finally let $d=1+\min(i,n-1-i)$ and $m=\lfloor n/2\rfloor$. Averaging is only needed when $m\ge2$. Then $B_u([0,m))\le B$, so the length-$`m`$ information sum is $O(B\eta)$ as its rate is at most $3b$. There are at least $d/2$ length-$`m`$ windows containing $i$, in which it has different relative positions. Each corresponding information dominates $I(X_i;Y)$ by data processing under independent addition. The distributions in the windows are related by automorphisms, hence $I(X_i;Y)\ll B\eta/d$. This follows directly from the full sum for $m<2$. Conditional on $X_i=0$ or $1$, the laws of $Y$ are a law $\lambda$ and its translate by $x^i$. Pinsker applied to their mixture gives $`\|\lambda-\tau_{x^i}\lambda\|_{\rm TV}^2\le2I(X_i;Y)`$. Convolving both laws with the bit at $i$ proves (3).
