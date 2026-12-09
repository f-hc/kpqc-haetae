//! HAETAE mode 2 (`K = 2`, `L = 4`).
//!
//! Declared sizes: public key 992 bytes, secret key 1408 bytes, signature
//! 1474 bytes.

crate::define_mode!(crate::api::Mode2, 2, 4, 3, 992, 1408, 1474);
