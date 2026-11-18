# Quantum Causality Lab — Sprint 2: relatório de execução

**Versão:** `0.2.0a1`
**Data:** 2026-11-18
**Status:** implementação local e certificados exatos concluídos para seleção de base e limite conservador de κ; revisão cruzada externa pendente.

| Item | Estado | Evidências |
|---|---|---|
| S2-01 — convenção SU(2) e PTM qubit | **IMPLEMENTADO / TESTADO** | `src/qclab/representations.py`, `docs/SPRINT-1-API.md`, `evidence/bloch-scene-fixture.json`, testes SU(2) e qutrit negativo |
| S2-02 — selecionar 35 e hash | **CERTIFICADO LOCAL** | `evidence/basis-35-manifest.json`, `evidence/basis-35-exact-certificate.json` |
| S2-03 — eliminação modular/exata e condicionamento | **CERTIFICADO LOCAL para posto; NUMÉRICO para condicionamento** | `evidence/sprint2-conditioning.json`; minor modular e reconstrução exata |
| S2-04 — limitar κ₀ rigorosamente | **PROVA MATEMÁTICA DOCUMENTADA / VALIDAÇÃO LOCAL** | `docs/SPRINT-2-PROOF.md`, `evidence/kappa0-rigorous-bound.json` |
| S2-05 — reconstrução universal e invariância η | **PROVA REPRESENTACIONAL / TESTES NUMÉRICOS COMPLEMENTARES** | grupos irredutíveis, Schur, testes contínuos de rotação e ruído |
| S2-06 — publicar evidências e relatório | **PREPARADO** | `scripts/run_sprint2.py`, `scripts/verify_sprint2_certificate.py`, `evidence/sprint2-audit.json` |

## Impacto científico

- Construção frozen de base 35×35, com identidade de transformação **exata** de 60 amostras × 100 coordenadas.
- Certificado modular independente em `F_11` e `F_101`, denominadores invertíveis, e teste separado de reconstrução da matriz serializada.
- Limite superior racional para `κ₀ < 63` válido em toda a família ruidosa com `η<1` para essa seleção.
- Diagrama de condicionamento mais favorável que a seleção greedy modular, com testes locais em `η=0, 0.5, 0.9, 0.99`.
- Contraexemplos/guardas da API SU(2), PTM qubit e custo da dilatação conhecida documentados.

## Pontos abertos

1. O limite `κ₀ < 63` é **conservador**, não um cálculo ótimo de `κ₀`. A derivação usa a caracterização irredutível dos spins 0,1,2 e a identidade de frame no `A5`.
2. Validar em revisão cruzada independente a identidade por caracteres do grupo e os limites racionais do certificado.
3. A comparação executada com MATLAB `linkFAST.m` (`S0-P0-09`) permanece pendente antes de Sprint 4.
4. O gate de capacidade `S0-P0-06` permanece bloqueado até a identificação das variáveis e restrições reais do SDP FO/QC-CC.
5. O SDP QC-CC de quatro slots (`S0-P0-05`, `QC-BLOCK-01`) permanece pendente.
6. Nenhum limite inferior, impossibilidade de simulação ou afirmação sobre inexistência do tempo foi obtido.

GitHub Actions não foi utilizado; os testes são locais, com evidências versionadas. As especificações normativas v0.2.1 continuam inalteradas.
