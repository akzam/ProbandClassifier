# Contributing to the Five-Tier Framework

Thank you for your interest in contributing! This is an academic research project, and we welcome contributions that improve reproducibility, documentation, or clinical utility.

## License Reminder

All contributions to this repository are made under the **CC BY-NC 4.0** license. By submitting a pull request, you agree that your contribution is licensed under the same terms.

## How to Contribute

### Reporting Issues

- Use the [GitHub Issues](https://github.com/akzam/ProbandClassifier/issues) tab
- Include a minimal reproducible example for bugs
- For tier-assignment questions, include the input row and expected vs. actual output

### Code Contributions

1. Fork the repository
2. Create a feature branch (`git checkout -b feature/your-feature`)
3. Run the test suite: `python five_tier_framework_simulated_v0.4.py --test`
4. Add tests for any new functionality
5. Ensure all tests pass (29/29)
6. Submit a pull request with a clear description

### Pull Request Checklist

- [ ] Code follows the existing style (PEP 8, type hints where appropriate)
- [ ] All 29 unit tests pass
- [ ] New test cases added for new features
- [ ] Documentation updated (README.md and/or MANUAL.md)
- [ ] No real patient data included (simulated data only)
- [ ] License header included in new files

### Proposing Changes to Tier Logic

Changes to the core five-tier assignment rules require:
- A clear clinical or methodological rationale
- Updated test cases reflecting the change
- Discussion in an issue before opening a PR
- Consideration of backward compatibility

## Code of Conduct

- Be respectful and constructive
- Focus on the science and clinical utility
- Respect patient privacy (no real data, ever)
- Acknowledge the work of others

## Contact

For questions about the framework methodology: leanne.dibbens@adelaide.edu.au  
For technical issues: open a GitHub Issue.
