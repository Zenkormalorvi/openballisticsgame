# OpenBallistics

OpenBallistics is an exterior ballistics library for small arms, written in
Rust. It is at an early stage.

## Features

- Unit-safe quantities (`openballistics::units`): every value carries its
  unit, is stored in SI, and converts exactly to the customary units used in
  shooting (inches, yards, feet per second, grains, MOA, milliradians, inches
  of mercury and others).
- Drag models (`openballistics::drag`): tabulated drag coefficient versus
  Mach curves with validated input, shape-preserving cubic or linear
  interpolation, and no silent extrapolation; a constant drag coefficient
  model; and a trait for custom models.

## Status

No trajectory solving is available yet. This README is updated in the same
change that adds each feature.

## Accuracy notice

Results from this library are approximate simulations. Verify them
independently before any real-world use.

## License

OpenBallistics is licensed under the Mozilla Public License 2.0
(see [LICENSE](LICENSE)). You may use the library in open-source or
closed-source software. If you change the library's own files and distribute
the result, those changed files must be made available under the same license.

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md).
