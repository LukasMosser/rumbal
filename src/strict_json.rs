//! Reject repeated JSON object members, including names written with escape
//! sequences. Check the original input before any map can lose information.
use serde::{
    de::{Error, MapAccess, SeqAccess, Visitor},
    Deserialize, Deserializer,
};
use serde_json::Value;
use std::{
    collections::{btree_map::Entry, BTreeMap},
    fmt,
    marker::PhantomData,
};

/// Decode a complete input with the target type's ordinary diagnostics.
/// Typed deserialization catches duplicate struct fields and model-specific
/// errors first. A second pass checks open maps and ignored subtrees too,
/// without retaining a second copy of the document.
pub fn from_slice<'de, T: Deserialize<'de>>(input: &'de [u8]) -> serde_json::Result<T> {
    let model = serde_json::from_slice(input)?;
    serde_json::from_slice::<Checked<false>>(input)?;
    Ok(model)
}

struct Distinct<T>(PhantomData<T>);

impl<'de, T: Deserialize<'de>> Visitor<'de> for Distinct<T> {
    type Value = BTreeMap<String, T>;

    fn expecting(&self, fmt: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt.write_str("an object with unique member names")
    }

    fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<Self::Value, A::Error> {
        let mut fields = BTreeMap::new();
        while let Some(name) = map.next_key::<String>()? {
            match fields.entry(name) {
                Entry::Vacant(field) => {
                    field.insert(map.next_value()?);
                }
                Entry::Occupied(field) => {
                    return Err(A::Error::custom(format!(
                        "duplicate JSON member '{}'",
                        field.key()
                    )));
                }
            }
        }
        Ok(fields)
    }
}

/// Serde field decoder for string-keyed maps with typed entries.
pub fn unique_map<'de, D, T>(de: D) -> Result<BTreeMap<String, T>, D::Error>
where
    D: Deserializer<'de>,
    T: Deserialize<'de>,
{
    de.deserialize_map(Distinct(PhantomData))
}

/// Serde field decoder for a raw JSON subtree, e.g. a forward model that
/// will be edited and deserialized into a concrete type later.
pub fn unique_value<'de, D: Deserializer<'de>>(de: D) -> Result<Value, D::Error> {
    Ok(Checked::<true>::deserialize(de)?.0)
}

struct Checked<const KEEP: bool>(Value);
struct Members<const KEEP: bool>;

impl<'de, const KEEP: bool> Deserialize<'de> for Checked<KEEP> {
    fn deserialize<D: Deserializer<'de>>(de: D) -> Result<Self, D::Error> {
        de.deserialize_any(Members::<KEEP>)
    }
}

impl<'de, const KEEP: bool> Visitor<'de> for Members<KEEP> {
    type Value = Checked<KEEP>;

    fn expecting(&self, fmt: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt.write_str("a JSON value")
    }

    fn visit_unit<E: Error>(self) -> Result<Self::Value, E> {
        Ok(Checked(Value::Null))
    }

    fn visit_bool<E: Error>(self, x: bool) -> Result<Self::Value, E> {
        Ok(Checked(Value::Bool(x)))
    }

    fn visit_i64<E: Error>(self, x: i64) -> Result<Self::Value, E> {
        Ok(Checked(x.into()))
    }

    fn visit_u64<E: Error>(self, x: u64) -> Result<Self::Value, E> {
        Ok(Checked(x.into()))
    }

    fn visit_f64<E: Error>(self, x: f64) -> Result<Self::Value, E> {
        if !x.is_finite() {
            return Err(E::custom("nonfinite JSON number"));
        }
        Ok(Checked(x.into()))
    }

    fn visit_str<E: Error>(self, x: &str) -> Result<Self::Value, E> {
        Ok(Checked(if KEEP { x.into() } else { Value::Null }))
    }

    fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> Result<Self::Value, A::Error> {
        let mut values = vec![];
        while let Some(child) = seq.next_element::<Checked<KEEP>>()? {
            if KEEP {
                values.push(child.0);
            }
        }
        Ok(Checked(Value::Array(values)))
    }

    fn visit_map<A: MapAccess<'de>>(self, map: A) -> Result<Self::Value, A::Error> {
        let entries = Distinct::<Checked<KEEP>>(PhantomData).visit_map(map)?;
        if !KEEP {
            return Ok(Checked(Value::Null));
        }
        Ok(Checked(Value::Object(
            entries.into_iter().map(|(k, v)| (k, v.0)).collect(),
        )))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[derive(Debug, Deserialize)]
    struct Input {
        #[serde(deserialize_with = "unique_value")]
        model: Value,
        #[serde(default, deserialize_with = "unique_map")]
        factors: BTreeMap<String, f64>,
    }

    #[test]
    fn repeated_members_are_scoped_by_object_and_compared_after_unescaping() {
        let repeated = br#"{"model":[{"P1":1,"P\u0031":2}]}"#;
        for err in [
            from_slice::<Value>(repeated).unwrap_err(),
            serde_json::from_slice::<Input>(repeated).unwrap_err(),
            serde_json::from_str::<Input>(r#"{"model":null,"factors":{"P1":0,"P1":2}}"#)
                .unwrap_err(),
        ] {
            assert!(err.to_string().contains("duplicate JSON member 'P1'"));
        }
        let bytes = br#"{"model":[{"P1":18446744073709551615},{"P1":-1},3.25,true,null,"x"],"factors":{"P1":1}}"#;
        let parsed = from_slice::<Input>(bytes).unwrap();
        assert_eq!(
            parsed.model,
            serde_json::from_slice::<Value>(bytes).unwrap()["model"]
        );
        assert_eq!(parsed.factors["P1"], 1.0);
    }

    #[test]
    fn typed_input_errors_keep_their_original_location_and_message() {
        let bad = br#"{"model":{},"factors":{"P1":"bad"}}"#;
        let ordinary = serde_json::from_slice::<Input>(bad).unwrap_err();
        let strict = from_slice::<Input>(bad).unwrap_err();
        assert_eq!(ordinary.to_string(), strict.to_string());
    }
}
