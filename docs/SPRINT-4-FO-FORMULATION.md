# Modelo matemático — comb FO com quatro slots etiquetados (primeiro marco)

**Status:** formulação estrutural FO de igualdade de mapas, com testes locais de normalização. **Não é um SDP construído/canonicalizado ou resolvido com solver.** Não contém modelo QC-CC.

As entradas externas são `P=C_in⊗T_in`, dimensão 4, e `F=C_out⊗T_out`, dimensão 4. A ordem física inicial é `(A1,B1,A2,B2)` com slots qubit independentes `I_k,O_k` de dimensão 2. Antes da avaliação da base, identificamos `A1=A2=A_{η,U}` e `B1=B2=B_{λ,V}`; a dependência nos slots **independentes** é multilinear.

## Blocos e causalidade

Os blocos `W^(k) ⪰ 0` estão em:

- `W^(1)`: `P I1`, dimensão 8;
- `W^(2)`: `P I1 O1 I2`, dimensão 32;
- `W^(3)`: `P I1 O1 I2 O2 I3`, dimensão 128;
- `W^(4)`: `P I1 O1 I2 O2 I3 O3 I4`, dimensão 512;
- `W^F`: `P I1 O1 I2 O2 I3 O3 I4 O4 F`, dimensão 4096.

As condições de traço para uma ordem fixa são, com tensor factors na ordem temporal explícita:

\[
\mathrm{Tr}_{I_1} W^{(1)} = I_P,
\quad\mathrm{Tr}_{I_k} W^{(k)} = W^{(k-1)}\otimes I_{O_{k-1}}\quad(k=2,3,4),
\quad\mathrm{Tr}_F W^F = W^{(4)}\otimes I_{O_4}.
\]

A ligação de canais Choi `J_1,...,J_4` consiste na contração linear do processo `W^F` com os quatro Choi nos fatores correspondentes `I_k,O_k`, deixando `P,F` abertos. `apply_comb_to_slots` testa a convenção para W explícitos de tamanho reduzido e compara com composição serial CPTP. **A implementação densa FO/ABAB CT completa ainda não foi instanciada**.

## Família de testes

Para o par de índices `i,j` da base congelada, os slots assumem `J_{η,U_i},J_{λ,V_j},J_{η,U_i},J_{λ,V_j}` e o alvo é `J_switch(A_i,B_j)` em `CT.in⊗CT.out` sem descarte do controle. Um problema exato de viabilidade exigiria a mesma coleção `W^(k)` para todos os pares de teste e a igualdade

\[
L_{i,j}(W^F)=J_{\mathrm{switch}(A_i,B_j)}.
\]

Um SDP de **erro aproximado** exige variáveis auxiliares e restrições da norma diamante (ou alternativa equivalente) além dessas igualdades. Não é representado pelo mero acréscimo das 256 entradas por par. A distinção é obrigatória antes de inferir requisitos de memória.

A candidata `fo_abab_memoryless_strategy` é um ponto admissível da classe FO, mas não modela todos os combs com memória e não pode demonstrar inviabilidade da classe. A diferença de Frobenius para o switch é apenas diagnóstico, não a distância diamante minimax.

## Hierarquia de conclusões

- Teste positivo de recursão de combs pequenos: verifica **somente essas fixtures**.
- Teste negativo para candidata ABAB sem memória: exclui **somente essa candidata**, não ABAB genérico.
- Inviabilidade certificada de ABAB genérico, se eventualmente obtida: não implica inviabilidade de outras cinco ordens, MIX ou QC-CC.
- Viabilidade no subconjunto finito: não implica solução universal sem um certificado de aproximação via `κ` e margens.
- A formulação QC-CC por históricos deve seguir a Proposição 5 de Wechs et al., não a lista de prefixos FO.
