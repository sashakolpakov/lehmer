# Many large affine overlap rows outside the signed seed

Internal. Fix a prime p, a nonzero x, and integers 1≤L≤m, m+L−1≤N. Let A be the binary support at width m and Y=|A|. For z∈F_p put H(z)=L⁻¹Σ_{r=0}^{L−1}|A∩(A+x^(−r)z)|/Y and B(t)={z:1−H(z)≤t}. Then ΣH=Y, 0∈B(t), and this deficit is symmetric and subadditive. The window contains the central powers D={x^i:L−1≤i<m} in B(κ), κ=ln Y/(2L ln2), by the original support conductance bound. Consequently C_k, the entire set of at most k signed sums from D (repetitions allowed), is contained in B(kκ).

## Growth of level sets at the same physical width

Take 0<t≤1/6, s=min(ord_p(x),1+floor(tL)), and A_t=B(t) of size a. Suppose A_t contains a nonzero element and s a²≤p². For an absolute constant c>0,

    |B(3t)| ≥ c √s |B(t)| .                                              (1)

The dilation average telescopes, giving |H(x^j z)−H(z)|≤j/L for 0≤j≤L. Thus for 0≤j<s and u,v∈A_t one has 1−H(x^j u+v)≤2t+j/L≤3t. Put B=B(3t), b=|B|. Each of the sa distinct lines y=x^j z+v hits A_t×B at precisely a points. If ab²>(sa)³ then b>s^{3/2}a. Otherwise the Stevens–de Zeeuw Cartesian incidence theorem applies to a≤b and a·sa≤p², giving sa²≤C[a^{3/4}b^{1/2}(sa)^{3/4}+sa]. Absorb the last term when a≥2C to get (1). For a<2C a nonzero u∈A_t and v=0 give s distinct elements of B, proving (1) after reducing c. The geometry is the archived triangular-growth argument for powers, now applied to overlap levels at one fixed word width. [Stevens–de Zeeuw, Theorem 4](https://arxiv.org/pdf/1609.06284#page=3). [Triangular growth precursor](../research/lehmer-mahler-measure/triangular-growth-factors-for-geometric-subset-sums-in-a-prime-field.md).

In the original regime N=ceil(log₂p), L=ceil(N/4), m=N−L+1, ord_p(x)≥N and Y≤√p, the size hypothesis holds uniformly at every t≤1/6 for all large p: one has a≤Y/(1−t)≤2Y and 4LY²≤p². The nonzero condition holds for t≥κ. For κ≤u≤v≤1/2 with r=floor(log₃(v/u)), iterating gives

    |B(v)| ≥ |B(u)| · c^r ∏_{i=0}^{r−1}(1+floor(3^i uL))^{1/2}.          (2)

Each executed scale 3^i u is at most v/3≤1/6. The empty product is one. In particular the amplification is at least (c√(uL))^r. With u=kκ, every factor is at least c√(k ln Y/(2ln2)); along any slow high-order sequence with k fixed and fixed v>0 the ratio |B(v)|/|C_k| gains arbitrarily large fixed powers of ln Y. This uses the actual support at that prime and keeps N fixed across every scale. In that regime ln Y grows, since A contains m distinct nonzero powers.

## Truly non-sparse rows with genuine input matching

Fix k≥1 and κ<v≤1/2. Suppose u=(k+1)κ≤v−κ and let r=floor(log₃((v−κ)/u)). At least

    |C_{k+1}| · max(0, c^r ∏_{i<r}(1+floor(3^i uL))^{1/2} −1)               (3)

distinct offsets t₀ lie in B(v−κ) outside C_{k+1}, by (2). For EVERY such offset, simultaneously at every central exponent i, the actual affine shift x^i−t₀ belongs to B(v) outside C_k. Its deficit is ≤κ+(v−κ); if it had a k-signed representation, t₀=x^i−(x^i−t₀) would belong to C_{k+1}. Thus every entire row consists of genuine large-overlap shifts outside the sparse certificate pool. Distinct offsets already give distinct outputs at any one fixed exponent. Taking an independent uniform offset from this family and a uniform exponent from the positive half of any Rudin–Shapiro window within the central interval gives an actual input law, whose matching negative half is in the same non-sparse ball. This initial law is checked from measured overlaps; it is not a law supported on the k-signed pool.

If the number of offsets is B₀≥2, either half-law has maximum atom ≤1/B₀ by conditioning on its exponent. From N independent draws one can select a dissociated sublist of expected size at least a constant times min(N,ln B₀). Indeed, until collecting l=floor(min(N/2,log₃(B₀/2))) labels, the signed span of the earlier accepted labels excludes at most 3^l≤B₀/2 residues, so each next draw succeeds conditionally with probability ≥1/2. The accepted count dominates min(l,Bin(N,1/2)), giving the assertion after covering bounded B₀ (a nonzero draw has chance ≥1/2). Formula (3) supplies many actual nonsparse routes; the guaranteed logarithm of their number can still be o(N). Their existence does not establish positive original growth.
