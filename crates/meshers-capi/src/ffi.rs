//! Checked access to the memory a C caller hands over.
//!
//! Every function here is `unsafe` for the same reason: it trusts that a
//! non-null pointer addresses as many elements as the caller says, for the
//! duration of the call. Null pointers, misaligned pointers and sizes that
//! overflow are refused before any access.
use crate::error::{Failure, Outcome};
use std::mem::size_of;

fn check<T>(pointer: *const T, count: usize, what: &str) -> Outcome {
    if pointer.is_null() {
        return Err(Failure::invalid(format!("{what} is NULL")));
    }
    if !pointer.is_aligned() {
        return Err(Failure::invalid(format!("{what} is misaligned")));
    }
    if count > isize::MAX as usize / size_of::<T>().max(1) {
        return Err(Failure::invalid(format!("{what} is too large")));
    }
    Ok(())
}

/// `count` elements at `pointer`. A count of zero gives an empty slice whatever
/// the pointer is.
pub(crate) unsafe fn slice<'a, T>(pointer: *const T, count: usize, what: &str) -> Outcome<&'a [T]> {
    if count == 0 {
        return Ok(&[]);
    }
    check(pointer, count, what)?;
    // SAFETY: the pointer is non-null and aligned, the byte length fits `isize`,
    // and the caller guarantees `count` readable elements that nothing writes
    // during the call.
    Ok(unsafe { std::slice::from_raw_parts(pointer, count) })
}

/// As [`slice`], or `None` for a null pointer.
pub(crate) unsafe fn optional<'a, T>(
    pointer: *const T,
    count: usize,
    what: &str,
) -> Outcome<Option<&'a [T]>> {
    if pointer.is_null() {
        return Ok(None);
    }
    // SAFETY: the contract of this function is the one of `slice`.
    unsafe { slice(pointer, count, what) }.map(Some)
}

/// `count` groups of `N` numbers stored one after the other.
pub(crate) unsafe fn groups<'a, T, const N: usize>(
    pointer: *const T,
    count: usize,
    what: &str,
) -> Outcome<&'a [[T; N]]> {
    // SAFETY: `[T; N]` has the alignment of `T` and the size of `N` elements, so
    // `count` arrays cover exactly the `N * count` elements the caller provides.
    unsafe { slice(pointer.cast::<[T; N]>(), count, what) }
}

/// The object behind a handle.
pub(crate) unsafe fn handle<'a, T>(pointer: *const T, what: &str) -> Outcome<&'a T> {
    check(pointer, 1, what)?;
    // SAFETY: handles are created by this library with `Box::into_raw`; the
    // caller guarantees this one was not freed and is not being modified.
    Ok(unsafe { &*pointer })
}

/// As [`handle`], or `None` for a null pointer.
pub(crate) unsafe fn optional_handle<'a, T>(
    pointer: *const T,
    what: &str,
) -> Outcome<Option<&'a T>> {
    if pointer.is_null() {
        return Ok(None);
    }
    // SAFETY: the contract of this function is the one of `handle`.
    unsafe { handle(pointer, what) }.map(Some)
}

/// The object behind a handle the call modifies.
pub(crate) unsafe fn handle_mut<'a, T>(pointer: *mut T, what: &str) -> Outcome<&'a mut T> {
    check(pointer.cast_const(), 1, what)?;
    // SAFETY: as in `handle`; the caller guarantees no other thread uses the
    // object during a call that modifies it.
    Ok(unsafe { &mut *pointer })
}

/// The place where a function returns a new object. It is set to NULL at once, so
/// a failed call never leaves a stale pointer there.
pub(crate) unsafe fn out_slot<'a, T>(out: *mut *mut T) -> Outcome<&'a mut *mut T> {
    check(out.cast_const(), 1, "the output pointer")?;
    // SAFETY: non-null and aligned; the caller guarantees it addresses a pointer
    // it owns for the duration of the call.
    let slot = unsafe { &mut *out };
    *slot = std::ptr::null_mut();
    Ok(slot)
}

/// Give a new object to the caller, to be released with the matching free function.
pub(crate) fn give<T>(slot: &mut *mut T, value: T) {
    *slot = Box::into_raw(Box::new(value));
}

/// Release an object created by [`give`]. NULL is ignored.
pub(crate) unsafe fn release<T>(pointer: *mut T) {
    if !pointer.is_null() {
        // SAFETY: the pointer comes from `Box::into_raw` in `give`, and the caller
        // guarantees it is freed once and no longer used.
        drop(unsafe { Box::from_raw(pointer) });
    }
}

/// A `repr(C)` struct whose first field is `uint32_t struct_size`.
///
/// # Safety
/// The implementing type must be `repr(C)`, start with a `u32` and hold only
/// fields for which every bit pattern is a value: integers, floats, raw
/// pointers and optional function pointers.
pub(crate) unsafe trait Versioned: Copy {
    /// The value of a current caller's `struct_size`.
    fn size() -> u32 {
        size_of::<Self>() as u32
    }
}

/// The `struct_size` a caller wrote at the start of its struct.
unsafe fn caller_size<T: Versioned>(pointer: *const T, what: &str) -> Outcome<usize> {
    if pointer.is_null() {
        return Err(Failure::invalid(format!("{what} is NULL")));
    }
    // SAFETY: the struct starts with a `u32` the caller must have set; an
    // unaligned read makes no assumption on the address.
    let size = unsafe { pointer.cast::<u32>().read_unaligned() } as usize;
    if size < size_of::<u32>() {
        return Err(Failure::invalid(format!(
            "{what} has no struct_size; call its init function or set sizeof"
        )));
    }
    Ok(size)
}

/// Read an option struct: the first `struct_size` bytes of the caller's struct
/// over `defaults`, so fields a caller built against an older header does not
/// have keep their default.
pub(crate) unsafe fn read_options<T: Versioned>(
    pointer: *const T,
    defaults: T,
    what: &str,
) -> Outcome<T> {
    // SAFETY: forwarded contract; the pointer is checked there.
    let size = unsafe { caller_size(pointer, what) }?.min(size_of::<T>());
    let mut options = defaults;
    // SAFETY: the caller's struct holds at least `struct_size` bytes, `options`
    // holds `size_of::<T>()`, and every bit pattern is valid for a `Versioned`
    // type. The copy is bytewise, so alignment does not matter.
    unsafe {
        std::ptr::copy_nonoverlapping(pointer.cast::<u8>(), (&raw mut options).cast::<u8>(), size);
    }
    Ok(options)
}

/// Fill a result struct whose `struct_size` the caller set: only the bytes the
/// caller's struct holds are written, and its `struct_size` becomes the number of
/// bytes written, so a caller built against a newer header sees which fields this
/// library filled.
pub(crate) unsafe fn write_sized<T: Versioned>(out: *mut T, mut value: T, what: &str) -> Outcome {
    // SAFETY: forwarded contract; the pointer is checked there.
    let size = unsafe { caller_size(out.cast_const(), what) }?.min(size_of::<T>());
    // SAFETY: a `Versioned` type starts with a `u32`, which this overwrites with
    // the number of bytes written; that many bytes of `value`, at most
    // `size_of::<T>()`, are then copied to a struct the caller guarantees to hold
    // `struct_size` bytes.
    unsafe {
        (&raw mut value).cast::<u32>().write(size as u32);
        std::ptr::copy_nonoverlapping((&raw const value).cast::<u8>(), out.cast::<u8>(), size);
    }
    Ok(())
}

/// Write the defaults of an option struct. NULL is ignored.
pub(crate) unsafe fn init<T: Versioned>(out: *mut T, defaults: T) {
    if !out.is_null() {
        // SAFETY: the caller passes the address of a struct of the current
        // header; an unaligned write makes no assumption on the address.
        unsafe { out.write_unaligned(defaults) };
    }
}

/// A node or cell index as the 32-bit integer of the interface.
pub(crate) fn index(value: usize) -> Outcome<u32> {
    u32::try_from(value)
        .map_err(|_| Failure::failed("the mesh has too many nodes for 32-bit indices"))
}

/// Connectivity as 32-bit indices, checked against the node count.
pub(crate) fn connectivity<const N: usize>(
    cells: &[[usize; N]],
    nodes: usize,
) -> Outcome<Vec<[u32; N]>> {
    index(nodes)?;
    cells
        .iter()
        .map(|cell| {
            if cell.iter().any(|&node| node >= nodes) {
                return Err(Failure::failed(
                    "the mesh refers to a node it does not have",
                ));
            }
            // Every index is below a count that fits 32 bits.
            Ok(cell.map(|node| node as u32))
        })
        .collect()
}
