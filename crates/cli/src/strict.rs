//! Misspelled keys in job scripts.  Settings and definitions also live in
//! project files, where a key of an older version must not stop the file from
//! loading, so their types ignore what they do not know.  A script is written
//! by hand: here every key has to be one the type reads.

use serde::de::{value::Error, DeserializeOwned, Deserializer, Error as _, Visitor};
use serde_json::Value;
use std::cell::Cell;

/// Takes the list of field names out of a derived `Deserialize`.
struct Probe<'a>(&'a Cell<&'static [&'static str]>);

impl<'de> Deserializer<'de> for Probe<'_> {
    type Error = Error;
    fn deserialize_any<V: Visitor<'de>>(self, _: V) -> Result<V::Value, Error> {
        Err(Error::custom("not a struct"))
    }
    fn deserialize_struct<V: Visitor<'de>>(self, _: &'static str, fields: &'static [&'static str], _: V) -> Result<V::Value, Error> {
        self.0.set(fields);
        Err(Error::custom("only the field names are wanted"))
    }
    serde::forward_to_deserialize_any! {
        bool i8 i16 i32 i64 u8 u16 u32 u64 f32 f64 char str string bytes byte_buf option unit unit_struct
        newtype_struct seq tuple tuple_struct map enum identifier ignored_any
    }
}

fn fields<T: DeserializeOwned>() -> &'static [&'static str] {
    let names = Cell::new(&[][..]);
    let _ = T::deserialize(Probe(&names));
    names.get()
}

fn distance(a: &str, b: &str) -> usize {
    let mut row: Vec<usize> = (0..=b.chars().count()).collect();
    for (i, ca) in a.chars().enumerate() {
        let mut diagonal = row[0];
        row[0] = i + 1;
        for (j, cb) in b.chars().enumerate() {
            let next = (diagonal + usize::from(ca != cb)).min(row[j] + 1).min(row[j + 1] + 1);
            diagonal = std::mem::replace(&mut row[j + 1], next);
        }
    }
    row.pop().unwrap_or(0)
}

/// Report every key of the object `value` that `T` does not read.
pub fn check<T: DeserializeOwned>(value: &Value, place: &str, unknown: &mut Vec<String>) {
    let (Some(object), known) = (value.as_object(), fields::<T>()) else { return };
    for key in object.keys().filter(|key| !known.contains(&key.as_str())) {
        let lower = key.to_lowercase();
        let near = known.iter().map(|k| (distance(&lower, k), k)).min().filter(|(d, _)| *d <= 2);
        unknown.push(format!("unknown key '{key}' in {place}{}", near.map_or(String::new(), |(_, k)| format!(" (did you mean '{k}'?)"))));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use foiley_foil2d::AnalysisSettings;
    use serde_json::json;

    #[test]
    fn misspelled_settings_are_named_and_known_ones_pass() {
        let mut unknown = vec![];
        check::<AnalysisSettings>(&json!({"re": 3e5, "ncrit": 9, "wake_length": 2.0}), "settings", &mut unknown);
        assert!(unknown.is_empty(), "{unknown:?}");
        check::<AnalysisSettings>(&json!({"Re": 3e5, "ncritt": 9, "colour": 1}), "settings", &mut unknown);
        assert_eq!(unknown.len(), 3);
        assert!(unknown.iter().any(|u| u.contains("'Re'") && u.contains("'re'")));
        assert!(unknown.iter().any(|u| u.contains("'ncritt'") && u.contains("'ncrit'")));
        assert!(unknown.iter().any(|u| u.contains("'colour'") && !u.contains("mean")));
        assert_eq!(distance("velocty", "velocity"), 1);
    }
}
