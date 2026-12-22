/// Unsigned atomic integer used as a bit register (`AtomicU8`/`U16`/`U32`/`U64`/`Usize`).
trait AtomicUnsigned: Send + Sync + 'static {
    type Int: Copy
        + Eq
        + std::ops::BitAnd<Output = Self::Int>
        + std::ops::BitOr<Output = Self::Int>
        + std::ops::BitXor<Output = Self::Int>
        + std::ops::Not<Output = Self::Int>;

    fn new(val: Self::Int) -> Self;
    fn load(&self, order: Ordering) -> Self::Int;
    fn store(&self, val: Self::Int, order: Ordering);
    fn fetch_or(&self, val: Self::Int, order: Ordering) -> Self::Int;
    fn fetch_and(&self, val: Self::Int, order: Ordering) -> Self::Int;
    fn fetch_xor(&self, val: Self::Int, order: Ordering) -> Self::Int;
    // fn clear(&self, order: Ordering) -> Self::Int;
    // fn toggle_all(&self, order: Ordering) -> Self::Int;
    fn zero() -> Self::Int;
    fn bit_mask(bit: u32) -> Self::Int;
}

macro_rules! impl_atomic_unsigned {
    ($atomic:ty, $int:ty) => {
        impl AtomicUnsigned for $atomic {
            type Int = $int;
            fn new(val: Self::Int) -> Self {
                <$atomic>::new(val)
            }
            fn load(&self, order: Ordering) -> Self::Int {
                <$atomic>::load(self, order)
            }
            fn store(&self, val: Self::Int, order: Ordering) {
                <$atomic>::store(self, val, order)
            }
            fn fetch_or(&self, val: Self::Int, order: Ordering) -> Self::Int {
                <$atomic>::fetch_or(self, val, order)
            }
            fn fetch_and(&self, val: Self::Int, order: Ordering) -> Self::Int {
                <$atomic>::fetch_and(self, val, order)
            }
            fn fetch_xor(&self, val: Self::Int, order: Ordering) -> Self::Int {
                <$atomic>::fetch_xor(self, val, order)
            }
            fn zero() -> Self::Int {
                0
            }
            fn bit_mask(bit: u32) -> Self::Int {
                (1 as $int).wrapping_shl(bit)
            }
        }
    };
}

impl_atomic_unsigned!(AtomicU8, u8);
impl_atomic_unsigned!(AtomicU16, u16);
impl_atomic_unsigned!(AtomicU32, u32);
impl_atomic_unsigned!(AtomicU64, u64);
impl_atomic_unsigned!(AtomicUsize, usize);

/// Shared bit register: `BitReg<AtomicU16>`, `BitReg<AtomicU32>`, ...
struct BitReg<T>(Arc<T>);

impl<T: AtomicUnsigned> BitReg<T> {
    fn new(val: T::Int) -> Self {
        BitReg(Arc::new(T::new(val)))
    }

    fn load(&self) -> T::Int {
        self.0.load(Ordering::Relaxed)
    }

    fn store(&self, val: T::Int) {
        self.0.store(val, Ordering::Relaxed);
    }

    fn set_bit(&self, bit: u32) {
        self.0.fetch_or(T::bit_mask(bit), Ordering::Relaxed);
    }

    fn clear_bit(&self, bit: u32) {
        self.0.fetch_and(!T::bit_mask(bit), Ordering::Relaxed);
    }

    fn toggle_bit(&self, bit: u32) {
        self.0.fetch_xor(T::bit_mask(bit), Ordering::Relaxed);
    }

    fn test_bit(&self, bit: u32) -> bool {
        self.load() & T::bit_mask(bit) != T::zero()
    }

    fn clear(&self) {
        self.0.store(T::zero(), Ordering::Relaxed);
    }

    // fn toggle_all(&self) {
    //     self.0.fetch_xor(T::bit_mask(Self::classsize() - 1), Ordering::Relaxed);
    // }

    fn classsize() -> u32 {
        std::mem::size_of::<T>() as u32 * 8
    }
}

impl<T> Clone for BitReg<T> {
    fn clone(&self) -> Self {
        BitReg(Arc::clone(&self.0))
    }
}
