# Submission checklist (deadline: 25 December 2026, via the Google Form)

## Must have (from the internship guidelines)
- [ ] One project only, individual work (no group submission)
- [ ] Project level stated in the PPT: Advanced (Handbook Project 26, extended)
- [ ] PPT with all 12 required sections (title, level, problem, overview, concepts, tools, methodology, code, results, observations, challenges, conclusion)
- [ ] Source code link: GitHub repository or Google Colab notebook, with viewing permission for anyone with the link
- [ ] Screenshots / outputs: circuit diagram, histograms, S curves, noise plots (all in `results/`)
- [ ] Project documentation (`README.md`)
- [ ] External resources acknowledged (handbook, IBM tutorial, papers)
- [ ] AI assistance acknowledged transparently, and you can explain the code and results
- [ ] Project is reproducible: `pip install -r requirements.txt` then `python quantum_chsh_suite.py`
- [ ] Open every shared link in a private/incognito window to confirm it works
- [ ] Fill in the Google Form, check everything, then submit

## Suggested timeline
- Day 1: run the code yourself, read the output, create the GitHub repo and upload the folder
- Day 2: study the theory (CHSH, Tsirelson bound, why Ry(θ) is needed, noise thresholds) until you can explain it without notes
- Day 3: edit the PPT in your own words, check the repo link on slide 15, practise a 5-minute talk
- Day 4: dry run: fresh Colab session, run the script, open every link in incognito
- Day 5: submit, with one spare day before the deadline

## Be ready to answer
1. Why can two coins in a sealed envelope not violate CHSH?
2. Why do we need Ry(θ), and why is π/4 the best angle?
3. Where does S = 2√2 (1 − p) come from?
4. Why does the GHZ / Mermin test fail at the same gate error as CHSH?
5. What does the simulation not prove about real hardware?
