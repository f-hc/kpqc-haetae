//! HAETAE mode 3 (`K = 3`, `L = 6`).
//!
//! Declared sizes: public key 1472 bytes, secret key 2112 bytes, signature
//! 2349 bytes.

crate::define_mode!(crate::api::Mode3, 3, 6, 5, 1472, 2112, 2349);
