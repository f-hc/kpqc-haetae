//! HAETAE mode 5 (`K = 4`, `L = 7`).
//!
//! Declared sizes: public key 2080 bytes, secret key 2752 bytes, signature
//! 2948 bytes.

crate::define_mode!(crate::api::Mode5, 4, 7, 6, 2080, 2752, 2948);
