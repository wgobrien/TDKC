//! Minimal fixed-width little-endian `serde` wire format byte-identical to
//! `bincode` 1.x default encoding, used for `db.mphf` and `db.*.bloom`.

use anyhow::{anyhow, Result};
use serde::de::{self, DeserializeOwned, DeserializeSeed, SeqAccess, VariantAccess, Visitor};
use serde::ser::{
    self, Serialize, SerializeMap, SerializeSeq, SerializeStruct, SerializeStructVariant,
    SerializeTuple, SerializeTupleStruct, SerializeTupleVariant,
};
use std::fmt;
use std::io::{Read, Write};

#[derive(Debug)]
struct WireError(String);

impl fmt::Display for WireError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for WireError {}

impl ser::Error for WireError {
    fn custom<T: fmt::Display>(msg: T) -> Self {
        Self(msg.to_string())
    }
}

impl de::Error for WireError {
    fn custom<T: fmt::Display>(msg: T) -> Self {
        Self(msg.to_string())
    }
}

impl From<std::io::Error> for WireError {
    fn from(err: std::io::Error) -> Self {
        Self(err.to_string())
    }
}

pub(crate) fn serialize<T: Serialize + ?Sized>(value: &T) -> Result<Vec<u8>> {
    let mut out = Vec::new();
    serialize_into(&mut out, value)?;
    Ok(out)
}

pub(crate) fn serialize_into<W: Write, T: Serialize + ?Sized>(writer: W, value: &T) -> Result<()> {
    let mut ser = Serializer { writer };
    value
        .serialize(&mut ser)
        .map_err(|e| anyhow!("wire serialize failed: {e}"))
}

pub(crate) fn deserialize_from<R: Read, T: DeserializeOwned>(reader: R) -> Result<T> {
    let mut de = Deserializer { reader };
    T::deserialize(&mut de).map_err(|e| anyhow!("wire deserialize failed: {e}"))
}

struct Serializer<W> {
    writer: W,
}

impl<W: Write> Serializer<W> {
    fn write_all(&mut self, bytes: &[u8]) -> std::result::Result<(), WireError> {
        self.writer.write_all(bytes).map_err(WireError::from)
    }
}

impl<'a, W: Write> ser::Serializer for &'a mut Serializer<W> {
    type Ok = ();
    type Error = WireError;
    type SerializeSeq = Self;
    type SerializeTuple = Self;
    type SerializeTupleStruct = Self;
    type SerializeTupleVariant = Self;
    type SerializeMap = Self;
    type SerializeStruct = Self;
    type SerializeStructVariant = Self;

    fn serialize_bool(self, v: bool) -> std::result::Result<(), WireError> {
        self.write_all(&[u8::from(v)])
    }
    fn serialize_i8(self, v: i8) -> std::result::Result<(), WireError> {
        self.write_all(&v.to_le_bytes())
    }
    fn serialize_i16(self, v: i16) -> std::result::Result<(), WireError> {
        self.write_all(&v.to_le_bytes())
    }
    fn serialize_i32(self, v: i32) -> std::result::Result<(), WireError> {
        self.write_all(&v.to_le_bytes())
    }
    fn serialize_i64(self, v: i64) -> std::result::Result<(), WireError> {
        self.write_all(&v.to_le_bytes())
    }
    fn serialize_u8(self, v: u8) -> std::result::Result<(), WireError> {
        self.write_all(&[v])
    }
    fn serialize_u16(self, v: u16) -> std::result::Result<(), WireError> {
        self.write_all(&v.to_le_bytes())
    }
    fn serialize_u32(self, v: u32) -> std::result::Result<(), WireError> {
        self.write_all(&v.to_le_bytes())
    }
    fn serialize_u64(self, v: u64) -> std::result::Result<(), WireError> {
        self.write_all(&v.to_le_bytes())
    }
    fn serialize_f32(self, v: f32) -> std::result::Result<(), WireError> {
        self.write_all(&v.to_le_bytes())
    }
    fn serialize_f64(self, v: f64) -> std::result::Result<(), WireError> {
        self.write_all(&v.to_le_bytes())
    }
    fn serialize_char(self, v: char) -> std::result::Result<(), WireError> {
        let mut buf = [0u8; 4];
        self.write_all(v.encode_utf8(&mut buf).as_bytes())
    }
    fn serialize_str(self, v: &str) -> std::result::Result<(), WireError> {
        self.serialize_bytes(v.as_bytes())
    }
    fn serialize_bytes(self, v: &[u8]) -> std::result::Result<(), WireError> {
        self.write_all(&(v.len() as u64).to_le_bytes())?;
        self.write_all(v)
    }
    fn serialize_none(self) -> std::result::Result<(), WireError> {
        self.write_all(&[0u8])
    }
    fn serialize_some<T: ?Sized + Serialize>(self, value: &T) -> std::result::Result<(), WireError> {
        self.write_all(&[1u8])?;
        value.serialize(self)
    }
    fn serialize_unit(self) -> std::result::Result<(), WireError> {
        Ok(())
    }
    fn serialize_unit_struct(self, _name: &'static str) -> std::result::Result<(), WireError> {
        Ok(())
    }
    fn serialize_unit_variant(
        self,
        _name: &'static str,
        variant_index: u32,
        _variant: &'static str,
    ) -> std::result::Result<(), WireError> {
        self.serialize_u32(variant_index)
    }
    fn serialize_newtype_struct<T: ?Sized + Serialize>(
        self,
        _name: &'static str,
        value: &T,
    ) -> std::result::Result<(), WireError> {
        value.serialize(self)
    }
    fn serialize_newtype_variant<T: ?Sized + Serialize>(
        self,
        _name: &'static str,
        variant_index: u32,
        _variant: &'static str,
        value: &T,
    ) -> std::result::Result<(), WireError> {
        self.serialize_u32(variant_index)?;
        value.serialize(self)
    }
    fn serialize_seq(self, len: Option<usize>) -> std::result::Result<Self::SerializeSeq, WireError> {
        let len = len.ok_or_else(|| WireError("sequence length must be known".into()))?;
        self.serialize_u64(len as u64)?;
        Ok(self)
    }
    fn serialize_tuple(self, _len: usize) -> std::result::Result<Self::SerializeTuple, WireError> {
        Ok(self)
    }
    fn serialize_tuple_struct(
        self,
        _name: &'static str,
        _len: usize,
    ) -> std::result::Result<Self::SerializeTupleStruct, WireError> {
        Ok(self)
    }
    fn serialize_tuple_variant(
        self,
        _name: &'static str,
        variant_index: u32,
        _variant: &'static str,
        _len: usize,
    ) -> std::result::Result<Self::SerializeTupleVariant, WireError> {
        self.serialize_u32(variant_index)?;
        Ok(self)
    }
    fn serialize_map(self, len: Option<usize>) -> std::result::Result<Self::SerializeMap, WireError> {
        let len = len.ok_or_else(|| WireError("map length must be known".into()))?;
        self.serialize_u64(len as u64)?;
        Ok(self)
    }
    fn serialize_struct(
        self,
        _name: &'static str,
        _len: usize,
    ) -> std::result::Result<Self::SerializeStruct, WireError> {
        Ok(self)
    }
    fn serialize_struct_variant(
        self,
        _name: &'static str,
        variant_index: u32,
        _variant: &'static str,
        _len: usize,
    ) -> std::result::Result<Self::SerializeStructVariant, WireError> {
        self.serialize_u32(variant_index)?;
        Ok(self)
    }
}

impl<'a, W: Write> SerializeSeq for &'a mut Serializer<W> {
    type Ok = ();
    type Error = WireError;
    fn serialize_element<T: ?Sized + Serialize>(&mut self, value: &T) -> std::result::Result<(), WireError> {
        value.serialize(&mut **self)
    }
    fn end(self) -> std::result::Result<(), WireError> {
        Ok(())
    }
}

impl<'a, W: Write> SerializeTuple for &'a mut Serializer<W> {
    type Ok = ();
    type Error = WireError;
    fn serialize_element<T: ?Sized + Serialize>(&mut self, value: &T) -> std::result::Result<(), WireError> {
        value.serialize(&mut **self)
    }
    fn end(self) -> std::result::Result<(), WireError> {
        Ok(())
    }
}

impl<'a, W: Write> SerializeTupleStruct for &'a mut Serializer<W> {
    type Ok = ();
    type Error = WireError;
    fn serialize_field<T: ?Sized + Serialize>(&mut self, value: &T) -> std::result::Result<(), WireError> {
        value.serialize(&mut **self)
    }
    fn end(self) -> std::result::Result<(), WireError> {
        Ok(())
    }
}

impl<'a, W: Write> SerializeTupleVariant for &'a mut Serializer<W> {
    type Ok = ();
    type Error = WireError;
    fn serialize_field<T: ?Sized + Serialize>(&mut self, value: &T) -> std::result::Result<(), WireError> {
        value.serialize(&mut **self)
    }
    fn end(self) -> std::result::Result<(), WireError> {
        Ok(())
    }
}

impl<'a, W: Write> SerializeMap for &'a mut Serializer<W> {
    type Ok = ();
    type Error = WireError;
    fn serialize_key<T: ?Sized + Serialize>(&mut self, key: &T) -> std::result::Result<(), WireError> {
        key.serialize(&mut **self)
    }
    fn serialize_value<T: ?Sized + Serialize>(&mut self, value: &T) -> std::result::Result<(), WireError> {
        value.serialize(&mut **self)
    }
    fn end(self) -> std::result::Result<(), WireError> {
        Ok(())
    }
}

impl<'a, W: Write> SerializeStruct for &'a mut Serializer<W> {
    type Ok = ();
    type Error = WireError;
    fn serialize_field<T: ?Sized + Serialize>(
        &mut self,
        _key: &'static str,
        value: &T,
    ) -> std::result::Result<(), WireError> {
        value.serialize(&mut **self)
    }
    fn end(self) -> std::result::Result<(), WireError> {
        Ok(())
    }
}

impl<'a, W: Write> SerializeStructVariant for &'a mut Serializer<W> {
    type Ok = ();
    type Error = WireError;
    fn serialize_field<T: ?Sized + Serialize>(
        &mut self,
        _key: &'static str,
        value: &T,
    ) -> std::result::Result<(), WireError> {
        value.serialize(&mut **self)
    }
    fn end(self) -> std::result::Result<(), WireError> {
        Ok(())
    }
}

struct Deserializer<R> {
    reader: R,
}

impl<R: Read> Deserializer<R> {
    fn read_exact<const N: usize>(&mut self) -> std::result::Result<[u8; N], WireError> {
        let mut buf = [0u8; N];
        self.reader.read_exact(&mut buf)?;
        Ok(buf)
    }
    fn read_u64(&mut self) -> std::result::Result<u64, WireError> {
        Ok(u64::from_le_bytes(self.read_exact::<8>()?))
    }
    fn read_len(&mut self) -> std::result::Result<usize, WireError> {
        let len = self.read_u64()?;
        usize::try_from(len).map_err(|_| WireError(format!("length {len} exceeds usize")))
    }
    fn read_vec(&mut self) -> std::result::Result<Vec<u8>, WireError> {
        let len = self.read_len()?;
        let mut buf = vec![0u8; len];
        self.reader.read_exact(&mut buf)?;
        Ok(buf)
    }
}

impl<'de, 'a, R: Read> de::Deserializer<'de> for &'a mut Deserializer<R> {
    type Error = WireError;

    fn deserialize_any<V: Visitor<'de>>(self, _visitor: V) -> std::result::Result<V::Value, WireError> {
        Err(WireError("wire format is not self-describing".into()))
    }
    fn deserialize_bool<V: Visitor<'de>>(self, visitor: V) -> std::result::Result<V::Value, WireError> {
        match self.read_exact::<1>()?[0] {
            0 => visitor.visit_bool(false),
            1 => visitor.visit_bool(true),
            b => Err(WireError(format!("invalid bool byte {b}"))),
        }
    }
    fn deserialize_i8<V: Visitor<'de>>(self, visitor: V) -> std::result::Result<V::Value, WireError> {
        visitor.visit_i8(i8::from_le_bytes(self.read_exact::<1>()?))
    }
    fn deserialize_i16<V: Visitor<'de>>(self, visitor: V) -> std::result::Result<V::Value, WireError> {
        visitor.visit_i16(i16::from_le_bytes(self.read_exact::<2>()?))
    }
    fn deserialize_i32<V: Visitor<'de>>(self, visitor: V) -> std::result::Result<V::Value, WireError> {
        visitor.visit_i32(i32::from_le_bytes(self.read_exact::<4>()?))
    }
    fn deserialize_i64<V: Visitor<'de>>(self, visitor: V) -> std::result::Result<V::Value, WireError> {
        visitor.visit_i64(i64::from_le_bytes(self.read_exact::<8>()?))
    }
    fn deserialize_u8<V: Visitor<'de>>(self, visitor: V) -> std::result::Result<V::Value, WireError> {
        visitor.visit_u8(self.read_exact::<1>()?[0])
    }
    fn deserialize_u16<V: Visitor<'de>>(self, visitor: V) -> std::result::Result<V::Value, WireError> {
        visitor.visit_u16(u16::from_le_bytes(self.read_exact::<2>()?))
    }
    fn deserialize_u32<V: Visitor<'de>>(self, visitor: V) -> std::result::Result<V::Value, WireError> {
        visitor.visit_u32(u32::from_le_bytes(self.read_exact::<4>()?))
    }
    fn deserialize_u64<V: Visitor<'de>>(self, visitor: V) -> std::result::Result<V::Value, WireError> {
        visitor.visit_u64(self.read_u64()?)
    }
    fn deserialize_f32<V: Visitor<'de>>(self, visitor: V) -> std::result::Result<V::Value, WireError> {
        visitor.visit_f32(f32::from_le_bytes(self.read_exact::<4>()?))
    }
    fn deserialize_f64<V: Visitor<'de>>(self, visitor: V) -> std::result::Result<V::Value, WireError> {
        visitor.visit_f64(f64::from_le_bytes(self.read_exact::<8>()?))
    }
    fn deserialize_char<V: Visitor<'de>>(self, _visitor: V) -> std::result::Result<V::Value, WireError> {
        Err(WireError("char deserialization unsupported".into()))
    }
    fn deserialize_str<V: Visitor<'de>>(self, visitor: V) -> std::result::Result<V::Value, WireError> {
        self.deserialize_string(visitor)
    }
    fn deserialize_string<V: Visitor<'de>>(self, visitor: V) -> std::result::Result<V::Value, WireError> {
        let bytes = self.read_vec()?;
        let s = String::from_utf8(bytes).map_err(|e| WireError(e.to_string()))?;
        visitor.visit_string(s)
    }
    fn deserialize_bytes<V: Visitor<'de>>(self, visitor: V) -> std::result::Result<V::Value, WireError> {
        self.deserialize_byte_buf(visitor)
    }
    fn deserialize_byte_buf<V: Visitor<'de>>(self, visitor: V) -> std::result::Result<V::Value, WireError> {
        visitor.visit_byte_buf(self.read_vec()?)
    }
    fn deserialize_option<V: Visitor<'de>>(self, visitor: V) -> std::result::Result<V::Value, WireError> {
        match self.read_exact::<1>()?[0] {
            0 => visitor.visit_none(),
            1 => visitor.visit_some(self),
            b => Err(WireError(format!("invalid option tag {b}"))),
        }
    }
    fn deserialize_unit<V: Visitor<'de>>(self, visitor: V) -> std::result::Result<V::Value, WireError> {
        visitor.visit_unit()
    }
    fn deserialize_unit_struct<V: Visitor<'de>>(
        self,
        _name: &'static str,
        visitor: V,
    ) -> std::result::Result<V::Value, WireError> {
        visitor.visit_unit()
    }
    fn deserialize_newtype_struct<V: Visitor<'de>>(
        self,
        _name: &'static str,
        visitor: V,
    ) -> std::result::Result<V::Value, WireError> {
        visitor.visit_newtype_struct(self)
    }
    fn deserialize_seq<V: Visitor<'de>>(self, visitor: V) -> std::result::Result<V::Value, WireError> {
        let len = self.read_len()?;
        visitor.visit_seq(FixedSeq { de: self, remaining: len })
    }
    fn deserialize_tuple<V: Visitor<'de>>(
        self,
        len: usize,
        visitor: V,
    ) -> std::result::Result<V::Value, WireError> {
        visitor.visit_seq(FixedSeq { de: self, remaining: len })
    }
    fn deserialize_tuple_struct<V: Visitor<'de>>(
        self,
        _name: &'static str,
        len: usize,
        visitor: V,
    ) -> std::result::Result<V::Value, WireError> {
        visitor.visit_seq(FixedSeq { de: self, remaining: len })
    }
    fn deserialize_map<V: Visitor<'de>>(self, visitor: V) -> std::result::Result<V::Value, WireError> {
        let len = self.read_len()?;
        visitor.visit_map(FixedMap { de: self, remaining: len })
    }
    fn deserialize_struct<V: Visitor<'de>>(
        self,
        _name: &'static str,
        fields: &'static [&'static str],
        visitor: V,
    ) -> std::result::Result<V::Value, WireError> {
        visitor.visit_seq(FixedSeq { de: self, remaining: fields.len() })
    }
    fn deserialize_enum<V: Visitor<'de>>(
        self,
        _name: &'static str,
        _variants: &'static [&'static str],
        visitor: V,
    ) -> std::result::Result<V::Value, WireError> {
        visitor.visit_enum(EnumAccess { de: self })
    }
    fn deserialize_identifier<V: Visitor<'de>>(
        self,
        _visitor: V,
    ) -> std::result::Result<V::Value, WireError> {
        Err(WireError("identifier deserialization unsupported".into()))
    }
    fn deserialize_ignored_any<V: Visitor<'de>>(
        self,
        _visitor: V,
    ) -> std::result::Result<V::Value, WireError> {
        Err(WireError("ignored_any unsupported".into()))
    }
}

struct FixedSeq<'a, R> {
    de: &'a mut Deserializer<R>,
    remaining: usize,
}

impl<'de, 'a, R: Read> SeqAccess<'de> for FixedSeq<'a, R> {
    type Error = WireError;
    fn next_element_seed<T: DeserializeSeed<'de>>(
        &mut self,
        seed: T,
    ) -> std::result::Result<Option<T::Value>, WireError> {
        if self.remaining == 0 {
            return Ok(None);
        }
        self.remaining -= 1;
        seed.deserialize(&mut *self.de).map(Some)
    }
    fn size_hint(&self) -> Option<usize> {
        Some(self.remaining)
    }
}

struct FixedMap<'a, R> {
    de: &'a mut Deserializer<R>,
    remaining: usize,
}

impl<'de, 'a, R: Read> de::MapAccess<'de> for FixedMap<'a, R> {
    type Error = WireError;
    fn next_key_seed<K: DeserializeSeed<'de>>(
        &mut self,
        seed: K,
    ) -> std::result::Result<Option<K::Value>, WireError> {
        if self.remaining == 0 {
            return Ok(None);
        }
        self.remaining -= 1;
        seed.deserialize(&mut *self.de).map(Some)
    }
    fn next_value_seed<V: DeserializeSeed<'de>>(
        &mut self,
        seed: V,
    ) -> std::result::Result<V::Value, WireError> {
        seed.deserialize(&mut *self.de)
    }
    fn size_hint(&self) -> Option<usize> {
        Some(self.remaining)
    }
}

struct EnumAccess<'a, R> {
    de: &'a mut Deserializer<R>,
}

impl<'de, 'a, R: Read> de::EnumAccess<'de> for EnumAccess<'a, R> {
    type Error = WireError;
    type Variant = Self;
    fn variant_seed<V: DeserializeSeed<'de>>(
        self,
        seed: V,
    ) -> std::result::Result<(V::Value, Self::Variant), WireError> {
        let idx = u32::from_le_bytes(self.de.read_exact::<4>()?);
        let val = seed.deserialize(de::value::U32Deserializer::<WireError>::new(idx))?;
        Ok((val, self))
    }
}

impl<'de, 'a, R: Read> VariantAccess<'de> for EnumAccess<'a, R> {
    type Error = WireError;
    fn unit_variant(self) -> std::result::Result<(), WireError> {
        Ok(())
    }
    fn newtype_variant_seed<T: DeserializeSeed<'de>>(
        self,
        seed: T,
    ) -> std::result::Result<T::Value, WireError> {
        seed.deserialize(&mut *self.de)
    }
    fn tuple_variant<V: Visitor<'de>>(
        self,
        len: usize,
        visitor: V,
    ) -> std::result::Result<V::Value, WireError> {
        de::Deserializer::deserialize_tuple(&mut *self.de, len, visitor)
    }
    fn struct_variant<V: Visitor<'de>>(
        self,
        fields: &'static [&'static str],
        visitor: V,
    ) -> std::result::Result<V::Value, WireError> {
        de::Deserializer::deserialize_struct(&mut *self.de, "", fields, visitor)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::database::DomainBloomFilter;

    #[test]
    fn roundtrips_boomphf_and_matches_custom_reader() {
        let keys: Vec<u64> = (0..500u64).map(|i| i.wrapping_mul(0x9e3779b97f4a7c15)).collect();
        let mphf = boomphf::Mphf::new(1.7, &keys);
        let bytes = serialize(&mphf).unwrap();
        let decoded: boomphf::Mphf<u64> = deserialize_from(bytes.as_slice()).unwrap();
        let custom = crate::mphf::FastMphf::from_bincode_bytes(&bytes).unwrap();
        for &k in &keys {
            let h1 = mphf.hash(&k);
            assert_eq!(decoded.hash(&k), h1);
            assert_eq!(custom.try_hash(k), Some(h1));
        }
    }

    #[test]
    fn bloom_filter_wire_layout_is_fixed_width_le() {
        let filter = DomainBloomFilter::new(vec![1, 2, 3, 4], 7, 32);
        let bytes = serialize(&filter).unwrap();
        let mut expected = Vec::new();
        expected.extend_from_slice(&4u64.to_le_bytes());
        expected.extend_from_slice(&[1, 2, 3, 4]);
        expected.extend_from_slice(&7u32.to_le_bytes());
        expected.extend_from_slice(&32u64.to_le_bytes());
        assert_eq!(bytes, expected);
    }
}
